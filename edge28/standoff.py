"""Allow the outer DC wings independent of the central strips, mirror across both axes. Screen harmonicity and phase lag."""
from loaded import *
def run():
    t=np.linspace(0,200,2001)
    q=t/200
    s=35+(300-35)*(10*q**3-15*q**4+6*q**5)
    rows=[]
    for k in (3,):
        cc=layout(k)
        pads=[[p] for p in cc]+[[(i,j,a,b) for a,b in (bands[0],bands[2])] for i,j,y,z in cc]
        def f(X):return drives(X,pads)[...,5:]
        J=M(s,pads)[...,5:]
        A=np.concatenate([np.broadcast_to(M(375.,pads)[...,5:],J.shape),J],axis=1)
        b=np.array([0.,0.,req,0.,0.,req])
        xx=np.linspace(-15,15,121)
        core=f(375+xx)
        # min ||v||^2 + ||D v - target||^2 / regularizer^2 , subject to A v = b
        x=np.array([-15.,-10,-5,5,10,15])
        B=f(375+x).reshape(-1,len(pads))
        target=np.stack([-req*x,np.zeros(len(x))],axis=1).ravel()
        for reg in [5.]:
            L=np.linalg.cholesky(B.T@B+reg**2*np.eye(len(pads)))
            P=np.linalg.inv(L).T
            v0=P@(P.T@(B.T@target))
            v=v0+np.einsum('ijk,ik->ij',P@np.linalg.pinv(A@P),b-A@v0)
            assert abs(A@v[...,None]-b[:,None]).max()<2.e-6
            u=v+5.01*np.gradient(v,t,axis=0,edge_order=2)
            r=core@v.T
            r[:,0,:]+=req*xx[:,None]
            file='standoff_wave.csv'
            np.savetxt(O/file,np.column_stack((t,s,v,u)),fmt='%.12g',delimiter=',',header=','.join(['time_us','target_um']+[a+str(i+1) for a in ('V','cmd') for i in range(len(pads))]),comments='')
            save('stand_groups.csv',[dict(channel=i+1,positive_half=str(p)) for i,p in enumerate(pads)])
            e=np.exp(-.1/5.01)
            # simulate exact continuous single-pole response to linearly interpolated u
            forward=[v[0]]
            for i in range(1,len(v)):
                m=(u[i]-u[i-1])/.1
                forward.append(e*forward[-1]+(1-e)*u[i-1]+(.1-5.01*(1-e))*m)
            forward=np.array(forward)
            dv=np.gradient(v,t,axis=0)
            pwr=167000*(30e-12*1.e6)**2*(dv*dv).sum(axis=1)
            np.savetxt(O/'standoff_forward.csv',np.column_stack((t,s,forward,u)),fmt='%.12g',delimiter=',',header=','.join(['time_us','target_um']+[a+str(i+1) for a in ('V','cmd') for i in range(len(pads))]),comments='')
            checks=evaluate('standoff_forward.csv','stand_off')
            fine=evaluate('standoff_forward.csv','stand_off',.025)
            for d,g in zip(checks,fine):
                assert d['pass_axial']==g['pass_axial']==1
                for c in ('max_core_shift_um','lowest_MHz','messenger_to_nearest_um'):assert abs(d[c]-g[c])<.0001
            save('loaded_28_standoff.csv',fine)
            summary=dict(s_start_um=min(s),s_end_um=max(s),peak_pad_V=abs(v).max(),peak_cmd_V=abs(u).max(),
              peak_pad_discrepancy_uV=1.e6*abs(v-forward).max(),peak_resistor_uW=1.e6*pwr.max(),integrated_resistor_nJ=1000*np.trapezoid(pwr,t),
              min_MHz=min(d['lowest_MHz'] for d in fine),max_core_shift_nm=1000*max(d['max_core_shift_um'] for d in fine),
              max_Ez_external_Vm=max(d['max_Ez_external_Vm'] for d in fine),min_gap_um=min(d['messenger_to_nearest_um'] for d in fine),
              peak_msg_offset_um=max(abs(d['messenger_shift_um']) for d in fine))
            print(summary)
            save('standoff.csv',[summary])
if __name__=='__main__':run()

