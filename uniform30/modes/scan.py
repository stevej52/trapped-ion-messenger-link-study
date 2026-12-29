"""Axial sensitivity and participation diagnostics. Reconstruct the SI BFGS seed without invoking SciPy."""
from modes import *
def one(name,base,plane,summary,details,geometry):
    x,c,a,W=base[:4]; n=len(x)
    m=0 if n<28 else 14
    h=m+1
    split=1
    if n==28:split=2
    if name=='hold_soft' or name in ('two_active','seed15'):split=2
    force=(ions(x,plane)[0]-(x-c)*.38**2)*mass*(2*np.pi*1.e6)**2*1.e-6
    if name.startswith('stiff'):force[-1]=mass*(2*np.pi*1.e6)**2*1.e-6*(ions(x,plane)[0][-1]-(x[-1]-c[-1]))
    summary.append(dict(name=name,plane=int(plane),n=n,physical_gap_um=x[h]-x[m],core_span_um=x[h+12]-x[h],edge_bond_um=x[h+1]-x[h],
        messenger_position_um=x[m] if n==28 else 375.+x[m],messenger_center_um=c[m] if n==28 else 375.+c[m],
        max_force_N=max(abs(force)),f0_Hz=a[0]*1.e6,f1_Hz=a[1]*1.e6,f2_Hz=a[2]*1.e6,
        split_index=split,span_Hz=(a[split]-a[0])*1.e6,p0=W[m,0]*W[h,0],p1=W[m,1]*W[h,1],p2=W[m,2]*W[h,2]))
    for j in range(n):
        details.append(dict(name=name,plane=int(plane),n=n,j=j,frequency_Hz=a[j]*1.e6,u_msg=W[m,j],u_helper=W[h,j],
               product=W[m,j]*W[h,j],eta_msg=.08*W[m,j]/np.sqrt(a[j]),eta_helper=.08*W[h,j]/np.sqrt(a[j])))
        geometry.append(dict(name=name,plane=int(plane),j=j,x_um=x[j],center_um=c[j],residual_N=force[j]))
def scan():
    summary=[];details=[];geometry=[]
    for plane in (False,True):
        tests={'single':case(24,plane=plane),'full':full(plane),'fixed_well_336':case(plane=plane,fixed=-39),
            'two_active':case(24,24,plane),'hold_soft':case(24,60,plane),'stiff_hold':case(24,60,plane,fh=1.)}
        # A prescribed messenger position x = 336 is different from setting the local minimum to 336.
        a,b=10.,24.
        for _ in range(40):
            g=.5*(a+b)
            result=case(g,plane=plane)
            if result[0][0]<-39:b=g
            else:a=g
        tests['fixed_ion_336']=result
        if not plane:
            tests['seed14']=start(False); tests['seed15']=start(True)
        for tag,data in tests.items():one(tag,data,plane,summary,details,geometry)
    write('axial.csv',summary)
    write('participation.csv',details)
    write('geometry.csv',geometry)
    det=[]; park=[]; off=[]
    for plane in (False, True):
        A=case(plane=plane)
        f0=A[2]
        for fh in (1.,.38):
            for hold in np.arange(40.,141.):
                x,c,F,W=case(24.,hold,plane,fh=fh)
                # 1 MHz park coincides with other high modes. Track the low single-arrival doublet only.
                j=1 if fh==1 else 2
                park.append(dict(plane=int(plane),park_MHz=fh,gap_park_um=hold,low_shift_Hz=(F[0]-f0[0])*1e6,high_shift_Hz=(F[j]-f0[1])*1e6,
                   park_extra_mode_Hz=F[1]*1e6 if j==2 else '',helper_messenger_p0=W[0,0]*W[1,0],helper_messenger_p1=W[0,j]*W[1,j]))
        for g in [20.,23.,23.5,23.9,24.,24.1,24.5,25.,28.,30.,40.,60.]:
            x,c,F,W=case(g,plane=plane)
            off.append(dict(plane=int(plane),d_um=g,gap_error_um=g-24.,split_kHz=(F[1]-F[0])*1e3,
                      delta_upper_Hz=(F[1]-f0[1])*1e6,extra_phase_over_80us_rad=(F[1]-f0[1])*2*np.pi*80))
        for freq in np.arange(.25,.431,.00025):
            x,c,F,W=case(24.,plane=plane,fm=freq)
            det.append(dict(plane=int(plane),fmsg_kHz=freq*1.e3,lower_kHz=1.e3*F[0],upper_kHz=1.e3*F[1],split_kHz=(F[1]-F[0])*1e3,
             helper_messenger_p0=W[0,0]*W[1,0],helper_messenger_p1=W[0,1]*W[1,1],messenger_p0=W[0,0]**2,messenger_p1=W[0,1]**2,
             position_um=375.+x[0],center_um=375.+c[0]))
    retune=[]
    for p in (False,True):
        fref=case(24.,plane=p,fm=.33675)[2]
        for g in [23.9,24.,24.1]:
            for f in [.33675*.99,.33675,.33675*1.01]:
                for hold in [None,60.,72.,84.,90.,100.]:
                    x,c,F,W=case(g,hold,p,fm=f,fh=1.)
                    retune.append(dict(plane=int(p),gap_um=g,park_um=hold,messenger_kHz=f*1.e3,lower_kHz=F[0]*1.e3,upper_kHz=F[1]*1.e3,
                        delta_lower_Hz=(F[0]-fref[0])*1.e6,delta_upper_Hz=(F[1]-fref[1])*1.e6,
                        p0=W[0,0]*W[1,0],p1=W[0,1]*W[1,1],n=len(x)))
    write('retune.csv',retune)
    write('hold.csv',park); write('detuning.csv',det);write('gap_sensitivity.csv',off)
    for p in (0,1):
        print('min splitting',min([row for row in det if row['plane']==p],key=lambda r:r['split_kHz']))
        print('min hold gap for 180 Hz',min(row['gap_park_um'] for row in park if row['plane']==p and row['park_MHz']==1 and max(abs(row['low_shift_Hz']),abs(row['high_shift_Hz']))<180))
        print('fixed ion',next(row for row in summary if row['plane']==p and row['name']=='fixed_ion_336'))
        print('gap shift',next(row for row in off if row['plane']==p and row['d_um']==24.1))
if __name__=='__main__':scan()

