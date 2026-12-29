"""Independent force balance for labeled harmonic sites, plus the supplied zero-step BFGS case."""
from pathlib import Path
import csv,numpy as np
from math import pi
D=Path(__file__).resolve().parent
R=D/'results'
R.mkdir(exist_ok=True)
e=1.602176634e-19; mass=39.962590866*1.66053906660e-27; eps=8.8541878128e-12
K=e**2/(4*pi*eps*mass)*1e18*1e-12 # um^3/us^2
def save(file,rows):
    with (R/file).open("w",newline="") as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def force(x,c,f,z=30):
    n=len(c)
    g=(2*pi*np.broadcast_to(f,n)*.001)**2
    d=x[:,None]-x
    r=abs(d)
    ii=np.diag_indices(n)
    r[ii]=1.
    A=r**-3
    B=2*A
    if z:
        h=4*z*z
        A-=(r*r+h)**-1.5
        B+=(h-2*r*r)*(r*r+h)**-2.5
    B[ii]=0
    return g*(c-x)+K*(d*A).sum(axis=1),np.diag(g+K*B.sum(axis=1))-K*B
def solve(x,c,f,z):
    x=x.copy()
    for _ in range(80):
        a,H=force(x,c,f,z)
        if max(abs(a))<1e-9:break
        dx=np.linalg.solve(H,a)
        while min(np.diff(x+dx))<=0:dx*=.5
        x+=dx
    assert max(abs(a))<1e-8
    return x,H
def spectrum(H):
    l,V=np.linalg.eigh(H)
    assert min(l)>0
    return np.sqrt(l)*1000/(2*pi),V
def endpoint(gap=24,z=30,f=380,fm=None,other=None,fother=380,center=None,full=False):
    fm=f if fm is None else fm
    core=solve(np.linspace(-28.,28.,13),np.zeros(13),f,z)[0]
    c=np.r_[core[0]-gap,np.zeros(13)]
    if center is not None:c[0]=-center
    x=np.r_[c[0],core]
    freq=np.r_[fm,np.full(13,f)]
    if other:
        assert not full
        c=np.r_[c,core[-1]+other];x=np.r_[x,c[-1]];freq=np.r_[freq,fother]
    if full:
        c=np.r_[c,-750.-c];x=np.r_[x,-750.-x];freq=np.r_[freq,freq]
    # Keep local order for right half first. Newton damping uses sorted coordinates.
    j=np.argsort(x)
    for _ in range(32):
        xx,H=solve(x[j],c[j],freq[j],z)
        x[j]=xx
        miss1=(x[1]-x[0]-gap) if center is None else 0.
        miss2=(x[14]-x[13]-other) if other else 0.
        if max(abs(miss1),abs(miss2))<1e-9:break
        c[0]+=miss1
        if other:c[14]-=miss2
        if full:c[14]=-750.-c[0]
    assert max(abs(miss1),abs(miss2))<1.e-8
    a,H=force(x,c,freq,z)
    assert max(abs(a))<1.e-7
    ff,V=spectrum(H)
    return x,ff,V,c
def literal():
    # Energy in J with scipy's forward step for BFGS. Both stages already satisfy the requested tolerance.
    x=np.linspace(-22.,22.,13)
    h=mass*(2*pi*380000)**2
    def gmax(x,c):
        def E(q):
            dx=(q[:,None]-q)[np.tril_indices(len(q),-1)]
            return .5*h*np.sum((q-c*1e-6)**2)+np.sum(e**2/(4*pi*eps)/dx)
        q=x*1e-6
        hh=np.sqrt(np.finfo(float).eps)
        return max(abs(E(q+row*hh)-E(q))/hh for row in np.eye(len(q)))
    x0=x[0]-24
    c0=x0+K*np.sum((x-x0)**-2)/(2*pi*.380)**2
    y=np.r_[x0,x];c=np.r_[c0,np.zeros(13)]
    g=[gmax(x,np.zeros(13)),gmax(y,c)]
    assert g[0]<1.e-13 and g[1]<1.e-14
    A,H=force(y,c,380,0)
    print('Initial gradient maxima N',g,'max acceleration residual',abs(A).max())
    ff,V=spectrum(H)
    return y,ff,V,c
def models():
    return dict(initial=literal(),free=endpoint(z=0),screened=endpoint(),fixed=endpoint(center=39),
                staged=endpoint(other=60),stiff=endpoint(other=60,fother=1000),both=endpoint(other=24),
                full=endpoint(full=True))
if __name__=='__main__':
    out=[]
    for name,(x,f,V,c) in models().items():
        print(name,'positions',x[:2]+375,'trap',c[0]+375,'gap',x[1]-x[0],'modes',f[:4], 'products',(V[0]*V[1])[:4])
        for j in range(len(x)):out.append(dict(model=name,index=j,position_from_core_um=x[j],trap_from_core_um=c[j],mode_kHz=f[j],messenger=V[0,j],helper=V[1,j],product=V[0,j]*V[1,j]))
    save('reference.csv',out)

