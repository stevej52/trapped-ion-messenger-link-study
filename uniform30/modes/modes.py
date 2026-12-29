"""Controlled separated-well oscillator tests. Axial positions in micrometres, frequencies in MHz."""
from pathlib import Path
import numpy as np
import csv,math
O=Path(__file__).resolve().parent
e=1.602176634e-19
eps=8.8541878128e-12
mass=39.962590866*1.66053906660e-27
hbar=1.054571817e-34
K=e*e/(4*np.pi*eps*mass*(2*np.pi*1e6)**2)*1.e18
def write(name,rows):
    with (O/name).open('w',newline='') as h:
        w=csv.DictWriter(h,list(rows[0]));w.writeheader();w.writerows(rows)
def ions(x,plane=False):
    d=x[:,None]-x[None,:]
    r=np.abs(d); np.fill_diagonal(r,1.)
    f=K/r**3
    k=2*f
    if plane:
        square=r*r+60.**2
        f-=K*square**-1.5
        k+=K*(60.**2-2*r*r)*square**-2.5
    np.fill_diagonal(k,0.)
    return (d*f).sum(axis=1),np.diag(k.sum(axis=1))-k
def solve(x,centers,freq,plane=False,pin=()):
    """Newton equilibrium. Entries (left,right,desired_gap,free_center) keep physical gaps fixed."""
    x=np.array(x,float)
    c=np.array(centers,float)
    f=np.zeros(len(x))+freq
    n=len(x)
    for it in range(80):
        field,k=ions(x,plane)
        grad=(x-c)*f*f-field
        H=k+np.diag(f*f)
        J=np.zeros((n+len(pin),n+len(pin)))
        J[:n,:n]=H
        R=np.zeros(len(J)); R[:n]=grad
        for j,(a,b,g,y) in enumerate(pin,n):
            J[j,b]=1;J[j,a]=-1; J[y,j]=-f[y]**2
            R[j]=x[b]-x[a]-g
        if np.max(abs(R))<1e-11:break
        d=np.linalg.solve(J,-R)
        while np.min(np.diff(x+d[:n]))<.1:d=d/2
        x+=d[:n]
        for j,(_,_,_,y) in enumerate(pin,n):c[y]+=d[j]
    assert np.max(abs(R))<1.e-10
    a,W=np.linalg.eigh(H); assert min(a)>0
    if np.ptp(f)==0:np.testing.assert_allclose(a[0],f[0]**2,atol=1e-12)
    return x,c,np.sqrt(a),W
def core(f=.38,plane=False):
    return solve(np.linspace(-15,15,13)*f**(-2/3),np.zeros(13),f,plane)
def case(gap=24.,hold=None,plane=False,f=.38,fm=.38,fh=.38,fixed=None,free=True):
    x=core(f,plane)[0]
    z=np.r_[x[0]-gap,x]
    c=np.r_[x[0]-gap,np.zeros(13)]
    F=np.r_[fm,np.full(13,f)]
    pin=[(0,1,gap,0)] if free else []
    if fixed!=None:c[0]=fixed;pin=[]
    if hold!=None:
        z=np.r_[z,x[-1]+hold];c=np.r_[c,x[-1]+hold];F=np.r_[F,fh]
        if free:pin.append((13,14,hold,14))
    return solve(z,c,F,plane,pin)
def full(plane=False,f=.38,gap=24):
    x=core(f,plane)[0]+375.
    z=np.r_[x[0]-gap,x]
    z=np.r_[-z[::-1],z]
    c=np.r_[x[0]-gap,np.full(13,375.)]
    c=np.r_[-c[::-1],c]
    return solve(z,c,f,plane,[(12,13,gap,13),(14,15,gap,14)])
def start(both=False):
    x=np.linspace(-22,22,13)
    z=np.r_[-46.,x]
    c=np.r_[-46.+K/.38**2*np.sum(1/(x+46.)**2),np.zeros(13)]
    if both:z=np.r_[z,46.];c=np.r_[c,-c[0]]
    F,k=ions(z)
    residual=abs((z-c)*.38**2-F).max()*mass*(2*np.pi*1.e6)**2*1.e-6
    a,W=np.linalg.eigh(k+np.eye(len(z))*.38**2)
    return z,c,np.sqrt(a),W,residual
if __name__=='__main__':
    for p in [False,True]:
        print('core',p,core(.38,p)[0],core(1,p)[0][0])
        for f in [case(24,plane=p),case(24,24,p),case(24,60,p),case(24,60,p,fh=1),case(24,plane=p,fixed=-39),full(p)]:
            x,c,a,W=f
            print('n',len(x),'gaps',np.diff(x)[:2],'target x,center',x[0],c[0],'freqs MHz',a[:5], 'product',W[0,:4]*W[1,:4])
    print('BFGS',start()[-1],start()[2][:3])

