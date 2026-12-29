"""Infinite rail RF null and exact scalar Mathieu test by transfer matrices. SI unless noted."""
from math import pi,sqrt
import numpy as np
import csv
from pathlib import Path
D=Path(__file__).resolve().parent
e=1.602176634e-19
m=39.962590866 * 1.66053906660e-27
F=38e6
a,b=15e-6,60e-6
h=sqrt(a*b)
H=abs(4*h/pi*(b/(h*h+b*b)**2-a/(h*h+a*a)**2))
q1=2*e*H/m/(2*pi*F)**2
def trace(v,dc=0.,N=4096):
    # theta=Omega_RF*t/2, X''+[a - 2q cos(2theta)]X=0.
    # Exact step matrix for piecewise constant midpoint samples.
    v,dc=np.broadcast_arrays(np.atleast_1d(v),np.atleast_1d(dc))
    q=q1*v
    dt=pi/N
    A=np.ones_like(v,dtype=float); B=A*0; C=A*0; Dd=A.copy()
    for ct in np.cos((np.arange(N)+.5)*2*dt):
        k=dc-2*q*ct
        t=k*dt**2
        u=1-t/2+t*t/24-t*t*t/720
        w=dt*(1-t/6+t*t/120-t*t*t/5040)
        A,B,C,Dd=u*A+w*C,u*B+w*Dd,-k*w*A+u*C,-k*w*B+u*Dd
    assert np.max(abs(A*Dd-B*C-1))<1.e-7
    return (A+Dd)/2
def run():
    target=np.array([np.cos(2*pi*6.2/38),-1.])
    lo=np.array([0.,0.]);hi=np.array([38.,38.])
    for _ in range(35):
        mid=(lo+hi)/2
        keep=trace(mid,N=1024)>target
        lo=np.where(keep,mid,lo);hi=np.where(keep,hi,mid)
    tuned,edge=(lo+hi)/2
    v=np.array([tuned,16.05,24,32,48.])
    amps=np.repeat(v,5)
    dc=np.tile([0.,-.01,.01,-.1,.1],len(v))
    ht=trace(amps,dc,N=8192)
    assert np.max(abs(ht-trace(amps,dc,N=4096)))<2.e-6
    print('k/V',H,'; q per V',q1,'; 6.2 MHz for a=0 at V',tuned,'; stability edge V',edge)
    rows=[]
    for V,adc,r in zip(amps,dc,ht):
        stable=abs(r)<1
        f=np.arccos(r)*F/2/pi/1.e6 if stable else ''
        growth=1 if stable else abs(r)+np.sqrt(r*r-1)
        rows.append(dict(rf_Vpeak=V,a_m=adc,q_m=q1*V,half_trace=r,stable=int(stable),secular_MHz=f,largest_multiplier=growth))
        if adc==0: print(rows[-1])
    with (D/'rf.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
if __name__=='__main__':run()

