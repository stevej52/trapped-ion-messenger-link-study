"""Electrostatic check. Python 3 and NumPy. Run from any directory.
Voltages on top metal. All unlisted surfaces, gaps and RF rails are taken as
ground for the DC model. This is an ideal plane, not a foundry field solve."""
from pathlib import Path
import numpy as np
from math import pi,sqrt
D=Path(__file__).resolve().parent
lines=[]
def log(*args):
    s=' '.join(map(str,args));print(s);lines.append(s)
bands=[(-150,-108.26),(-20,20),(108.26,150)]
def rectangles(a,b):return [(a,b,c,d) for c,d in bands]
A=rectangles(-68,-2)+rectangles(136,147)
B=rectangles(2,68)+rectangles(-147,-136)
G=rectangles(-132,-72)+rectangles(72,132)+[(-132,132,-180,-154),(-132,132,154,180)]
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

e0=abs((field(A,0,50)-field(B,0,50))[0])
if __name__=='__main__':
    for rect in A,B,G:
        for x,z in [(0,50),(2.804,50),(375,50),(355,52),(730,52),(155,50)]:
            np.testing.assert_allclose(field(rect,x,z),quadrature(rect,x,z),atol=1e-9,rtol=1e-10)
    print('Quadrature OK')

