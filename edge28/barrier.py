"""Stress test of the independent mirror-paired DC segments beyond trap centers."""
from corridor import *
def run():
    t=np.linspace(0,200,2001)
    q=t/200
    s=35+(340-35)*(10*q**3-15*q**4+6*q**5)
    out=[]
    for k in (2,3,4):
        pads=layout(k)
        # Hold the single-ion axial curvature at 1 MHz at both targets. Add samples across the stationary chain.
        J=mm(s,pads)
        def F(x):return drives(np.asarray(x),[[p] for p in pads],)[...,5:]
        xx=np.linspace(-15,15,121)
        core=F(375+xx)
        for extra in ('centers','axial_ends','ends_xz','mid_and_ends_xz'):
            C=np.concatenate([np.broadcast_to(mm(375.,pads),J.shape),J],axis=1)
            tgt=np.array([0.,0.,req,0.,0.,req])
            if extra!='centers':
                d=np.array([-15.,15.] if 'mid' not in extra else [-15,-7.5,7.5,15.])
                R=F(375+d)
                r=np.stack([-req*d,np.zeros(len(d))],axis=1)
                if extra=='axial_ends':R=R[:,:1,:];r=r[:,:1]
                C=np.concatenate([C,np.broadcast_to(R.reshape(-1,len(pads)),(len(t),r.size,len(pads)))],axis=1)
                tgt=np.r_[tgt,r.ravel()]
            v=np.linalg.pinv(C,rcond=1e-13)@tgt
            dev=abs(C@v[...,None]-tgt[:,None]).max()
            assert dev<1e-4
            dv=np.gradient(v,t,axis=0,edge_order=2)
            u=v+5.01*dv
            residual=core@v.T
            residual[:,0,:]+=req*xx[:,None]
            rmax=abs(residual[:,0,:]).max(axis=0)
            zmax=abs(residual[:,1,:]).max(axis=0)
            # Numerical barrier joining s and 375, line at y=0 z=50, 181 samples.
            index=np.unique(np.r_[np.arange(0,len(s),20),np.argmax(rmax),np.argmax(zmax)])
            x=np.linspace(s[index],375.,181).T
            E=np.einsum('ijk,ik->ij',F(x)[:,:,0,:],v[index])
            pot=-np.cumsum(.5*(E[:,1:]+E[:,:-1])*np.diff(x,axis=1),axis=1)*1e-3  # mV
            barrier=(pot.max(axis=1)-np.maximum(pot[:,-1],0.))
            rec=dict(k=k,screen=extra,groups=len(pads),peak_V=abs(v).max(),peak_command_V=abs(u).max(),peak_Ex_residual_V_m=rmax.max(),peak_Ez_V_m=zmax.max(),min_interwell_mV=barrier.min(),barrier_min_s=s[index[barrier.argmin()]])
            print(*[round(float(y),5) if i>2 else y for i,y in enumerate(rec.values())])
            out.append(rec)
            if k==2 and extra=='ends_xz':
                np.savetxt(O/'constrained_wave.csv',np.column_stack((t,s,v,u)),fmt='%.10g',delimiter=',',header=','.join(['time_us','target_um']+[a+str(i+1) for a in ('V','cmd') for i in range(len(pads))]),comments='')
    save('barrier.csv',out)
if __name__=='__main__':run()
