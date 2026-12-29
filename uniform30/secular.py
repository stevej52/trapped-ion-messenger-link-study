"""Sensitivity only. Substitute axial Floquet frequencies without projecting radial drive or refitting eigenvectors."""
from near import *
from static import k1
from rf import q1
def freq(J,force,V,N):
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

        return np.sort(axial)*1000
    raise ValueError('unbounded')
def run():
    m,_=trial(20.)
    b=build(20.)
    J,force=linear(b['x_um'],b['drives_V'])
    ax=freq(J,force,16.,512)
    assert len(ax)==28
    np.testing.assert_allclose(ax,freq(J,force,16.,1024),atol=.05)
    m3=(m[0],ax,m[2],None)
    print('lowest modes kHz',m[1][:6],ax[:6])
    with (R/'position_pulses.csv').open() as f: r=next(csv.DictReader(f))
    p=dict(T=80,N=32,real=True,mu=float(r['beat_kHz']),omega=float(r['peak_kHz']),weights=np.fromstring(r['weights'],sep=' '),sign=float(r['sign']),ratio=float(r['drive_ratio']))
    sub=for_pair(m3,1)
    first,_=plan(sub,80,32,step=2.,lo=140.,hi=650.)
    tuned,_=plan(sub,80,32,step=.1,lo=first['mu']-4.,hi=first['mu']+4.)
    cases=[]
    for label,x,u in [('axial',m,p),('shift',m3,p),('refit',m3,tuned)]:
        d=calc(x,u,1)
        print(label,d)
        cases.append(dict(case=label,mu=u['mu'],**d))
    save('retune.csv',cases)
    save('retune_pulse.csv',[dict(**record('refit',tuned),ratio=tuned['ratio'])])
    save('secular.csv',[dict(mode=i,axial_kHz=j,mixed_kHz=h) for i,(j,h) in enumerate(zip(m[1],ax))])
if __name__=='__main__':run()

