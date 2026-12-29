from near import *
def run():
    m,extra=trial(20)
    prm=[];out=[]
    for k in range(1,14):
        sub=for_pair(m,k)
        p,_=plan(sub,80,32,step=2.,lo=140.,hi=650.)
        p,z=plan(sub,80,32,step=.1,lo=p['mu']-4.,hi=p['mu']+4.)
        dat=calc(m,p,k)
        name='ion'+str(k)
        prm.append(dict(**record(name,p),helper=k,drive_ratio=p['ratio']))
        w=scale_m(m,k,p['ratio'])
        rate=e**2*2.e-14*(50/30)**4/(4*mass*HBAR*2*pi*m[1]*1000)
        J=paths(w,p,3200)
        rec=dict(id=name,pos_um=m[0][14+k],separation_um=m[0][14+k]-m[0][14],**dat)
        for off in [.002,.005,.01]:
            vals=[]
            for sig in [-1.,1.]:
                u=dict(p,omega=p['omega']*(1+sig*off))
                vals.append(channel(w,u,J*(1+sig*off)**2,[14,14+k],rate)[0])
            rec['worst_omega_'+str(off)]=max(vals)
        for shift in [0.1,0.5]:
            vals=[]
            for sig in [-1.,1.]:
                m2=w[0],w[1]+sig*shift,w[2],None
                vals.append(channel(m2,p,paths(m2,p),[14,14+k],rate)[0])
            rec['worst_shift_'+str(shift)]=max(vals)
        out.append(rec)
        print(k,*[round(rec[z],7) for z in ('one_white','one_pink','worst_omega_0.005','worst_shift_0.1')],flush=True)
        save('all_positions.csv',out);save('position_pulses.csv',prm)
if __name__=='__main__':run()
