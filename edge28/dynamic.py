"""Full classical, axial 28-ion round trip. No optical gate forces or cooling. Units um, us, V/m."""
from loaded import *
def prepare(dx=.025):
    w=np.loadtxt(O/'standoff_wave.csv',delimiter=',',skiprows=1)
    nc=(w.shape[1]-2)//2
    v=w[:,2:2+nc]
    total=np.concatenate((v,np.tile(v[-1],(350,1)),v[-2::-1],np.tile(v[0],(250,1))))
    drive=total+5.01*np.gradient(total,.1,axis=0,edge_order=2)
    cc=layout(3)
    pads=[[p] for p in cc]+[[(i,j,a,b) for a,b in (bands[0],bands[2])] for i,j,y,z in cc]
    grid=np.arange(0,430,dx)
    lut=drives(grid,pads)[:,0,5:]
    c=chain()
    plus=np.r_[35.,375+c]
    x=np.r_[-plus[::-1],plus]
    return total,drive,lut,x
def simulate(step,tau,data,dx=.025):
    v,u,lut,x=data
    x=x.copy()
    n=round(.1/step)
    dt=.1/n
    beta=(2*np.pi)**2/req
    def field1(y,b,derivative=False):
        a=abs(y)/dx
        j=a.astype(int)
        t=a-j
        m,l,h,r=(lut[j-1]@b,lut[j]@b,lut[j+1]@b,lut[j+2]@b)
        c1=(h-m)/2;c2=m-2.5*l+2*h-.5*r;c3=.5*(r-m)+1.5*(l-h)
        if derivative:return -(c1+t*(2*c2+3*t*c3))/dx
        return np.sign(y)*(l+t*(c1+t*(c2+t*c3)))
    def equilibrium(y,b):
        y=y.copy()
        for _ in range(12):
            F,H=coulomb(y)
            H+=np.diag(field1(y,b,True))
            d=F+field1(y,b)
            if abs(d).max()<1.e-8:break
            y+=np.linalg.solve(H,d)
        assert abs(d).max()<1.e-7
        lam,W=np.linalg.eigh(H*beta)
        assert lam.min()>0
        return y,np.sqrt(lam),W
    x=equilibrium(x,v[0])[0]
    vel=np.zeros(28)
    acc=np.zeros(28)
    diag=np.diag_indices(28)
    ts=dt*np.arange(1,n+1)
    decay=np.exp(-ts[:,None]/tau)
    rprev=v[0]
    checks=[]
    largest=0.
    for j in range(len(u)-1):
        slope=(u[j+1]-u[j])/.1
        y=u[j]+(ts[:,None]-tau)*slope+(rprev-u[j]+tau*slope)*decay
        rprev=y[-1]
        for b in y:
            vel+=acc*(.5*dt)
            x+=dt*vel
            D=x[:,None]-x
            q=D*D
            q[diag]=np.inf
            f=(D*(q**-1.5-(q+1.e4)**-1.5)).sum(axis=1)*K
            acc=beta*(field1(x,b)+f)
            vel+=acc*(.5*dt)
        largest=max(largest,max(abs(x[15:]-data[-1][15:])))
        if j+1 in (2000,2350,4350,4600):
            eq,om,W=equilibrium(x,rprev)
            residual=W.T@(x-eq)
            speed=W.T@vel # 1 um/us = 1 m/s
            quanta=.5*(39.9626*1.66053906660e-27)*(speed**2+(om*residual)**2)/(1.054571817e-34*1e6*om)
            z=dict(dt_ns=1000*dt,tau_us=tau,t_us=round((j+1)*.1),sum_n=quanta.sum(),max_mode_n=quanta.max(),max_axial_core_departure_nm=largest*1e3,peak_residual_nm=max(abs(x-eq))*1e3,
                max_pad_err_uV=max(abs(rprev-v[j+1]))*1e6)
            print(round(dt,6),tau,z['t_us'],round(float(z['sum_n']),7),round(float(z['max_axial_core_departure_nm']),3),flush=True)
            checks.append(z)
    return checks
def run():
    data=prepare()
    rows=[]
    for tau,dt in [(5.01,.004),(5.01,.002),(5.01,.001),(5.0601,.002),(4.9599,.002)]:
        rows.extend(simulate(dt,tau,data))
        save('dynamic.csv',rows)
if __name__=='__main__':run()

