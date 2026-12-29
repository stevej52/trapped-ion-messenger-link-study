"""Allow the outer DC wings independent of the central strips, mirror across both axes. Screen harmonicity and phase lag."""
from corridor import *
def run():
    t=np.linspace(0,200,2001)
    q=t/200
    s=35+(340-35)*(10*q**3-15*q**4+6*q**5)
    rows=[]
    for k in (2,3,4):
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
        for reg in [100.,20.,10.,5.,2.,1.,.5,.1]:
            L=np.linalg.cholesky(B.T@B+reg**2*np.eye(len(pads)))
            P=np.linalg.inv(L).T
            v0=P@(P.T@(B.T@target))
            v=v0+np.einsum('ijk,ik->ij',P@np.linalg.pinv(A@P),b-A@v0)
            assert abs(A@v[...,None]-b[:,None]).max()<2.e-6
            u=v+5.01*np.gradient(v,t,axis=0,edge_order=2)
            r=core@v.T
            r[:,0,:]+=req*xx[:,None]
            for end in (300,320,330,340):
                sel=s<=end
                rows.append(dict(k=k,mirrored_groups=len(pads),reg=reg,s_through_um=end,peak_V=abs(v[sel]).max(),peak_command_V=abs(u[sel]).max(),
                 peak_Ex_residual_V_m=abs(r[:,0,sel]).max(),peak_Ez_V_m=abs(r[:,1,sel]).max()))
            if k==2 and reg==1:
                np.savetxt(O/'wide_wave.csv',np.column_stack((t,s,v,u)),fmt='%.10g',delimiter=',',header=','.join(['time_us','target_um']+[a+str(i+1) for a in ('V','cmd') for i in range(len(pads))]),comments='')
            if reg in [20.,5.,1.,.1]:
                print(k,reg,np.round([[*rec.values()][3:] for rec in rows[-4:]],2).tolist())
    save('wide_screen.csv',rows)
if __name__=='__main__':run()
