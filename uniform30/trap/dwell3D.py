"""Driven linear RF/DC stability test at the fitted 28-ion dwell. Fixed ideal plane, linear response only."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from static import *
from rf import q1
def linear(x,v,h=.001):
    z=30.
    a,b,c=curves(x,h)
    ezp=fe(x,z+h)
    ezm=fe(x,z-h)
    d=-(ezp[1]-ezm[1])@v/(2*h)
    cross=-(ezp[0]-ezm[0])@v/(2*h)
    alt=-(fe(x+h)[1]-fe(x-h)[1])@v/(2*h)
    np.testing.assert_allclose(cross,alt,atol=1.e-5)
    N=len(x);J=np.zeros((3*N,3*N))
    force=np.zeros(3*N)
    I=np.eye(3)
    def hess(r):
        l=np.linalg.norm(r)
        return K*(3*np.outer(r,r)/l**5-I/l**3)
    R=np.diag([-1.,-1.,1.])
    for i in range(N):
        p=slice(3*i,3*i+3)
        ax=c[i]@v
        J[p,p]=np.array([[ax,0.,cross[i]],[0.,-ax-d[i],0.],[cross[i],0.,d[i]-K/(2*z**3)]])
        force[p]=[a[i]@v,0.,b[i]@v-K/(4*z**2)]
        for j in range(i):
            q=slice(3*j,3*j+3)
            r=np.array([x[i]-x[j],0.,0.])
            sr=np.array([x[i]-x[j],0.,2*z])
            u=hess(r);w=hess(sr)
            J[p,p]+=u-w;J[q,q]+=u-R@w@R
            J[p,q]+=-u-w@R;J[q,p]+=-u-R@w
            force[p]+=K*(r/np.linalg.norm(r)**3-sr/np.linalg.norm(sr)**3)
            force[q]-=K*(r/np.linalg.norm(r)**3+R@sr/np.linalg.norm(sr)**3)
    assert max(abs(force[::3]))<1.e-6
    np.testing.assert_allclose(J,J.T,atol=1.e-8)
    return J,force
def test(J,force,V,N):
    # theta=Omega*t/2. Integrate through pi using symplectic velocity Verlet.
    n=len(force)
    A=J*(4/38**2/k1);F=force*(4/38**2/k1)
    B=np.tile([0.,2*q1*V,-2*q1*V],n//3) # y and z RF curvature phases
    h=np.pi/N
    co=np.cos(2*np.pi*np.arange(N+1)/N)
    def step(X,Y,g):
        Z=-(A@X+(B*g)[:,None]*X)
        Z[:,-1]+=F
        return Z
    X=np.zeros((n,2*n+1));Y=np.zeros_like(X)
    X[:,:n]=np.eye(n);Y[:,n:2*n]=np.eye(n)
    Y+=.5*h*step(X,Y,co[0])
    for i in range(1,N+1):
        X+=h*Y
        Y+=(h if i<N else .5*h)*step(X,Y,co[i])
    P=np.vstack((X,Y))
    M=P[:,:2*n]
    L=np.linalg.eigvals(M)
    radius=max(abs(L));ok=radius<1.000001
    rec=dict(V_peak=V,steps=N,rad_max=radius,stable=int(ok),lowest_axial_MHz='',lowest_radial_MHz='',highest_radial_MHz='',peak_z_offset_nm='',largest_z_half_range_nm='',max_abs_x_offset_nm='')
    if ok:
        # Resolve mixed eigenmodes into dominant x vs transverse participation.
        S,U=np.linalg.eig(M)
        ids=np.where(np.angle(S)>0)[0];assert len(ids)==n
        axial=[];radial=[]
        for j in ids:
            w=abs(U[:n,j])**2
            f=np.angle(S[j])*38/(2*pi)
            (axial if w[::3].sum()>.5*w.sum() else radial).append(f)
        sol=np.linalg.solve(np.eye(2*n)-M,P[:,-1])
        X=sol[:n,None].copy();Y=sol[n:,None].copy()
        trace=[X.flatten()]
        Y+=.5*h*step(X,Y,co[0])
        for i in range(1,N+1):
            X+=h*Y
            Y+=(h if i<N else .5*h)*step(X,Y,co[i])
            trace.append(X.flatten())
        traj=np.stack(trace)*1.e3
        assert abs(traj[-1]-traj[0]).max()<1.e-5
        rec.update(lowest_axial_MHz=min(axial),lowest_radial_MHz=min(radial),highest_radial_MHz=max(radial),peak_z_offset_nm=abs(traj[:,2::3]).max(),largest_z_half_range_nm=np.ptp(traj[:,2::3],axis=0).max()/2,max_abs_x_offset_nm=abs(traj[:,::3]).max())
    return rec
def run():
    a=np.load(D/'best.npz')
    J,force=linear(a['x_um'],a['drives_V'])
    np.testing.assert_allclose(J[::3,::3]/k1,a['H_MHz2'],atol=1.e-6)
    print('net vertical bias field V/m',max(abs(force[2::3])))
    rows=[]
    for V in (15.3834858,16.,24.,48.):
        for n in (256,512,1024):
            r=test(J,force,V,n)
            rows.append(r)
            if n==1024:print(r)
        assert abs(rows[-1]['rad_max']-rows[-2]['rad_max'])<1.e-3
        if rows[-1]['stable']:assert abs(rows[-1]['lowest_radial_MHz']-rows[-2]['lowest_radial_MHz'])<1.e-3
    save('dwell3D.csv',rows)
if __name__=='__main__':run()

