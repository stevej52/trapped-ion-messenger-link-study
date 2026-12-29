"""One stationary well. First-order driven axial modes and independent DC endpoint check."""
from pathlib import Path
import numpy as np, csv
folder=Path(__file__).resolve().parent
m=39.9626*1.66053906660e-27
W=2*np.pi*1e6
L=(1.602176634e-19**2/(4*np.pi*8.8541878128e-12*m*W**2))**(1/3)*1e6 # um
h2=(100/L)**2
N=13
T=200. # us
def potential_derivative(r):
    return -1/r**2+r/(r*r+h2)**1.5
def curvature(r):
    return 2/r**3+(h2-2*r**2)/(r*r+h2)**2.5
def solve(positions=()):
    x=.62*(np.arange(N)-6)
    for _ in range(60):
        d=x[:,None]-x[None,:]
        r=abs(d);np.fill_diagonal(r,1.)
        g=x+(np.sign(d)*potential_derivative(r)).sum(1)
        K=curvature(r)
        H=np.diag(1+K.sum(1))-K
        for p in positions:
            r=abs(x-p)
            g+=np.sign(x-p)*potential_derivative(r)
            H+=np.diag(curvature(r))
        if max(abs(g))<1e-12:break
        dx=np.linalg.solve(H,g)
        while min(np.diff(x-dx))<=0:dx*=.5
        x-=dx
    assert max(abs(g))<1e-11
    eig,V=np.linalg.eigh(H)
    assert min(eig)>0
    return x,eig,V
x,lam,V=solve()
freq=np.sqrt(lam) # MHz
omega=2*np.pi*freq
zpf=np.sqrt(1.054571817e-34/(2*m*W*freq))*1e6 # microns
mirror=-np.sign((V[::-1]*V).sum(axis=0))
np.testing.assert_allclose(-V[::-1],V*mirror,atol=1.e-12)
assert abs(freq[0]-1)<1.e-12 and mirror[0]==-1 and mirror[1]==1
def quadrature(order):
    y,w=np.polynomial.legendre.leggauss(order)
    t=((np.arange(400)[:,None]+.5+y/2)*.5).ravel()
    M=np.exp(1j*(T-t[:,None])*omega)*np.tile(w*.25,400)[:,None]
    return t,M
def arrival(gap,profile,q):
    t,M=q
    u=t/T
    if profile=='quintic':
        s=u**3*(10-15*u+6*u*u)
        ds=30*u*u*(1-u)**2/T
    elif profile=='cubic':
        s=u*u*(3-2*u)
        ds=6*u*(1-u)/T
    else: raise ValueError
    start=375/L
    end=x[-1]+gap/L
    r=(start+(end-start)*s[:,None])-x
    df=(end-start)*ds[:,None]*curvature(r)
    a=(M*(df@V)).sum(axis=0)/lam*L
    dc=(potential_derivative(end-x)-potential_derivative(start-x))@V/lam*L
    np.testing.assert_allclose((np.real(M[:,0]*np.exp(-1j*(T-t)*omega[0])) @ df)@V/lam*L,dc,atol=1.e-13)
    return a,dc
def save(name,values):
    with (folder/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(values[0]),lineterminator='\n')
        w.writeheader();w.writerows(values)
def main():
    q=quadrature(24);ref=quadrature(36)
    rows=[];modes=[]
    print('chain half length um',x[-1]*L, 'mode MHz',freq)
    for profile in ['quintic','cubic']:
        for gap in [10,15,20,30,50,100]:
            a,dc=arrival(gap,profile,q)
            b,_=arrival(gap,profile,ref)
            np.testing.assert_allclose(a,b,atol=1.e-13,rtol=1.e-7)
            after=a*np.exp(1j*omega*(T+35))-a.conj()*np.exp(1j*omega*T)
            for count,lag in [(1,0),(2,0),(2,.025),(2,.1),(2,.25),(2,.5)]:
                def static(p):return solve([p,-p] if count==2 else [p])
                xi,li,_=static(375/L)
                xf,lf,_=static(x[-1]+gap/L)
                fixed=dc if count==1 else dc*(1+mirror)
                linear=V@fixed
                shift=(xf-xi)*L
                fac=1 if count==1 else 1+mirror*np.exp(-1j*omega*lag)
                n=abs(fac*a/(2*zpf))**2
                nout=abs(fac*after/(2*zpf))**2
                df=(np.sqrt(lf)-np.sqrt(li))*1e6
                base=dict(profile=profile,gap_um=gap,messengers=count,lag_us=lag)
                row=dict(**base,static_endpoint_max_shift_nm=max(abs(shift))*1e3,
                    linear_endpoint_max_shift_nm=max(abs(linear))*1e3,
                    static_max_abs_mode_shift_Hz=max(abs(df)),static_COM_like_shift_Hz=df[0],
                    COM_uncalibrated_35us_loop_residual_fraction=abs(np.sinc(1-df[0]*35e-6)),arrival_sum_n=n.sum(),arrival_COM_n=n[0],arrival_second_n=n[1],
                    after_return_sum_n=nout.sum())
                if count==2 and lag==0:assert n[0]==0
                rows.append(row)
                for i in range(N):
                    modes.append(dict(**base,mode=i+1,unperturbed_MHz=freq[i],
                        fixed_charge_detuning_Hz=df[i],arrival_n=n[i],after_return_n=nout[i]))
                if gap==20 and not lag: print(profile,count,'arrival n',n.sum(),'COM drift Hz',df[0],'uncalibrated loop residual fraction',row['COM_uncalibrated_35us_loop_residual_fraction'])
    save('summary.csv',rows);save('modes.csv',modes)
if __name__=='__main__':main()

