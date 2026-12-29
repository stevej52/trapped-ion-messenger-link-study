"""Uniform 30um 28-Ca-ion axial screening, ideal electrostatic half space; x,z in micrometers."""
import numpy as np, csv
from pathlib import Path
from math import pi
D=Path(__file__).resolve().parent
E=1.602176634e-19
M=39.962590866*1.66053906660e-27
K=E/(4*pi*8.8541878128e-12)*1e12
k1=M*(2*pi*1.e6)**2/E/1.e6 # V/m/um per 1 MHz squared
def save(name,rows):
    with (D/name).open('w',newline='') as f:
        wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
def field(rects,x,z,y=0):
    # Gradient of solid angle over 2 pi on an infinite Dirichlet half-space.
    x,y,z=np.broadcast_arrays(x,y,z)
    out=np.zeros((*x.shape,3))
    for a,b,c,d in rects:
        for X,Y,j in [(a-x,c-y,1),(a-x,d-y,-1),(b-x,c-y,-1),(b-x,d-y,1)]:
            P=X**2+z**2;Q=Y**2+z**2
            k=j*1.e6/(2*pi*np.sqrt(X**2+Y**2+z**2))
            out[...,0]+=k*Y*z/P
            out[...,1]+=k*X*z/Q
            out[...,2]+=k*X*Y*(1/P+1/Q)
    return out
def norm(u):return np.linalg.norm(u,axis=-1)
def quadrature(rects,x,z,y=0):
    # Integrate the field kernel independently of the closed form.
    q,w=np.polynomial.legendre.leggauss(70)
    U=np.zeros(3)
    for a,b,c,d in rects:
        X=x-((b+a)/2+(b-a)/2*q[None,:])
        Y=y-((d+c)/2+(d-c)/2*q[:,None])
        d2=X**2+Y**2+z**2
        k=(b-a)*(d-c)/4*w[:,None]*w[None,:]*1.e6/(2*pi)*d2**(-2.5)
        U+=np.array([(3*X*z*k).sum(),(3*Y*z*k).sum(),((3*z*z-d2)*k).sum()])
    return U


bound=np.array([16,48,118,188,258,276,294,312,330,365,400,435.])
bound=np.r_[-bound[::-1],bound]
rects=[(left+1.5,right-1.5) for left,right in zip(bound[:-1],bound[1:])]
def geometry(include_guard=False):
    a=[[(l,r,-12.,12.)] for l,r in rects]
    b=[[(l,r,-105.,-63.),(l,r,63.,105.)] for l,r in rects]
    c=[[(x-110.,x+110.,-126.,-108.),(x-110.,x+110.,108.,126.)] for x in [-375.,0.,375.]]
    return a+b+(c if include_guard else [])
full=geometry()
def mirrored(guard=False):
    g=geometry(guard)
    R=[]
    for i,n in [(0,11),(23,11)]+([(46,1)] if guard else []):
        R.append(g[i+n])
        R.extend(g[i+n+j]+g[i+n-j] for j in range(1,n+1))
    return R
def fe(x,z=30.,guard=False):
    # Vectorized calculation over rectangles.
    R=mirrored(guard)
    rs=np.array([q for g in R for q in g])
    a,b,c,d=rs.T
    X=np.atleast_1d(x)[...,None]
    y=0.
    Z=z
    fx=np.zeros(X.shape[:-1]+(len(rs),));fz=np.zeros_like(fx)
    for i,j,s in [(a-X,c,1),(a-X,d,-1),(b-X,c,-1),(b-X,d,1)]:
        P=i**2+Z**2; Q=j**2+Z**2
        k=s*1e6/(2*pi*np.sqrt(i*i+j*j+Z*Z))
        fx+=k*j*Z/P
        fz+=k*i*j*(1/P+1/Q)
    t=np.cumsum([0]+[len(g) for g in R[:-1]])
    return np.add.reduceat(fx,t,axis=-1),np.add.reduceat(fz,t,axis=-1)
def curves(x,h=.001,guard=False):
    x=np.atleast_1d(x)
    a,b=fe(x,guard=guard)
    c=(fe(x-h,guard=guard)[0]-fe(x+h,guard=guard)[0])/(2*h)
    return a,b,c
def repulse(x,images=True):
    r=x[:,None]-x
    d=np.abs(r)
    np.fill_diagonal(d,np.inf)
    force=K*(r*(1/d**3-images*(d*d+3600)**-1.5)).sum(axis=1)
    np.fill_diagonal(d,1.)
    J=K*(2/d**3+images*(3600-2*d*d)*(d*d+3600)**-2.5)
    np.fill_diagonal(J,0)
    np.fill_diagonal(J,-J.sum(axis=1))
    return force,-J
def axial(x0,F,images=True):
    x=x0.copy()
    for _ in range(70):
        a,J=repulse(x,images)
        f,c=F(x)
        J+=np.diag(c);r=a+f
        if np.max(abs(r))<1e-7:break
        d=np.linalg.solve(J,r)
        d/=max(1.,np.max(abs(d))/3.,np.max(-2*np.diff(d)/np.diff(x)))
        x+=d
    return x,J,max(abs(r))
def harmonic(cent,freq,images=True):
    x=cent.copy()
    c=k1*freq**2*np.ones(len(cent))
    for u in np.unique(cent):
        n=sum(x==u)
        x[x==u]+=(np.arange(n)-(n-1)/2)*2.55/freq**(2/3)
    x,J,r=axial(x,lambda x:(-c*(x-cent),c),images)
    assert r<1.e-6
    return x,J
def dual(A,b):
    # Lower bound for any voltage vector fitting A v=b. The dual vector scales via A transpose.
    norms=np.linalg.norm(A,axis=1)
    X=A/norms[:,None]
    P=np.linalg.pinv(X,rcond=1.e-11)
    w=P@(b/norms)
    y=P.T@w/norms
    return w,(b@y)/np.sum(abs(A.T@y)),np.linalg.cond(X)
def loaded(v,s,f,guard=False):
    cent=np.r_[s,np.full(13,375.)]
    x0,_=harmonic(np.r_[-cent[::-1],cent],f)
    def F(x):
        a,b,c=curves(x,guard=guard);return a@v,c@v
    x,J,r=axial(x0,F)
    lam=np.linalg.eigvalsh(J)/k1
    low=np.sqrt(np.maximum(lam[::2],0))*1.e3
    stable=r<1.e-6 and lam[0]>0 and min(np.diff(x))>0
    return dict(axial_pass=int(stable),force_resid_Vm=r,lowest_lambda_MHz2=lam[0],
       gap_um=x[15]-x[14] if stable else '',messenger_x_um=x[14] if stable else '',
       edge_x_um=x[15] if stable else '',half_span_um=(x[-1]-x[15])/2 if stable else '',
       max_core_shift_from_harmonic_um=max(abs(x[15:]-x0[15:])) if stable else '',
       max_vertical_Vm=max(abs(fe(x,guard=guard)[1]@v)) if stable else '',
       f1_kHz=low[0] if stable else '',f2_kHz=low[1] if stable else '',f3_kHz=low[2] if stable else '')
def target(s,f,extra=(),ztrim=False,guard=False):
    a,b,c=curves([s,375.],guard=guard)
    A=np.vstack((a,b,c));B=np.array([0.,0.,0.,0.,k1*f**2,k1*f**2])
    if len(extra):
        r,t=fe(375+np.array(extra),guard=guard)
        A=np.vstack((A,r));B=np.r_[B,-np.array(extra)*k1*f**2]
        if ztrim:A=np.vstack((A,t));B=np.r_[B,0.*np.array(extra)]
    return A,B
def run():
    for i in (0,1,10,12,23,25):
        p=mirrored(True)[i]
        a,b=fe(336.,guard=True)
        np.testing.assert_allclose([a[0,i],b[0,i]],quadrature(p,336.,30.)[[0,2]],atol=1.e-8)
    for im in (True,False):
        for f in (1.,.38):
            iso,_=harmonic(np.full(13,375.),f,im)
            c=np.r_[336.,np.full(13,375.)]
            x,J=harmonic(np.r_[-c[::-1],c],f,im)
            print('ideal',im,f,'half',375-iso[0],'gap',x[15]-x[14],'m',x[14],'H1',x[15])
    rows=[]
    for f in (1.,.38):
        for s in (300.,315.,320.,325.,330.,336.):
            for guard in [False,True]:
                ss=[(),(-15.,15.),(-20.,20.),(-25.,25.),(-25.,-15.,15.,25.)]
                for extra in ss:
                    for ztrim in ([False,True] if len(extra) else [False]):
                        A,B=target(s,f,extra,ztrim,guard)
                        v,lb,cond=dual(A,B)
                        rows.append(dict(s=s,f_MHz=f,extra=str(extra),vertical_ends=ztrim,free_guards=guard,peak_V=max(abs(v)),peak_lower_bound_V=lb,condition=cond,resid=max(abs(A@v-B)),**(loaded(v,s,f,guard) if max(abs(v))<5 else {})))
                        if s==336 and not guard: print(f,s,extra,ztrim,np.round([max(abs(v)),lb,cond],4),rows[-1].get('gap_um',''),rows[-1].get('max_vertical_Vm',''))
    save('targets.csv',rows)
if __name__=='__main__':run()

