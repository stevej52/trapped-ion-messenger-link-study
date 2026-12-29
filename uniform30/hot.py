"""Quadratic MS pulse design charging continuous motional diffusion inside each bin."""
from paired import *
def heatmat(m,mu,T,N):
    f=m[1]
    a,b=eta(m)
    rate=e**2*2.e-14*(50/30)**4/(4*mass*HBAR*2*pi*f*1000)
    h=T*1.e-3/N
    d,inside=matrices(f,mu,T,N,True)
    # Normalized within-bin coordinate z. R_i(z) is the remaining displacement of that bin.
    # Its integral and square norm are all that is needed to assemble the quadratic form.
    u=2*pi*(mu[:,None]-f)*h
    v=2*pi*(-mu[:,None]-f)*h
    t0=np.arange(N)-N/2
    phase1=np.exp(1j*u[...,None]*t0)
    phase2=np.exp(1j*v[...,None]*t0)
    def remainder(q):
        v=q[...,None]
        return -1j*h*(1-z)*np.exp(1j*v*z)*phase_integral(v*(1-z))
    z,w=np.polynomial.legendre.leggauss(88)
    z=(z+1)/2;w=w/2
    r1=remainder(u);r2=remainder(v)
    average=(r1@w)[...,None]*phase1+(r2@w)[...,None]*phase2
    square=((abs(r1)**2+abs(r2)**2)@w)[...,None]+2*np.real(((r1.conj()*r2)@w)[...,None]*phase1.conj()*phase2)
    j=np.arange(N)
    moment=d*j+average
    diag=abs(d)**2*j+square
    A=(d.conj().transpose(0,2,1)@((2*a*b)[None,:,None]*d)).imag
    A=.5*(np.triu(A,1)+np.triu(A,1).transpose(0,2,1))
    A[:,j,j]+=((2*a*b)[None,:,None]*inside).sum(axis=1)
    B=[]
    for coeff in (a*a,b*b):
        R=2*rate*coeff*h*.001
        H=np.triu((moment.conj().transpose(0,2,1)@(R[None,:,None]*d)).real,1)
        H+=H.transpose(0,2,1).copy()
        H[:,j,j]+=(diag*R[None,:,None]).sum(axis=1)
        B.append(H+(d.conj().transpose(0,2,1)@((2*coeff)[None,:,None]*d)).real)
    return A,*B
def plan(m,T,N,step=.25,lo=340.,hi=470.,allow_balance=True):
    grid=np.arange(lo,hi+step/2,step)
    best=1.e10;solution=None
    # Optimize the drive ratio within each trial. This variant keeps the same temporal envelope on both ions.
    for mu in np.array_split(grid,(len(grid)+63)//64):
        A,B1,B2=heatmat(m,mu,T,N)
        for ratio in ([.2,.25,.33,.4,.5,.6,.7,.8,1.,1.3,1.7,2.,3.] if allow_balance else [1.]):
            B=B1*ratio+B2/ratio
            for sign in [1,-1]:
                W=np.vstack([np.eye(N//2),sign*np.eye(N//2)[::-1]])
                Aq=W.T@A@W
                Bq=W.T@B@W
                L=np.linalg.inv(np.linalg.cholesky(Bq))
                val,V=np.linalg.eigh(L@Aq@L.transpose(0,2,1))
                for i in [0,-1]:
                    wg=(V[:,:,i][:,None,:]@L)[:,0,:]
                    wg/=np.max(abs(wg),axis=1,keepdims=True)
                    phase=((wg[:,None,:]@Aq)[:,0,:]*wg).sum(axis=1)
                    scale=(pi/4)/np.maximum(abs(phase),1.e-30)
                    peaks=np.sqrt(scale)/(2*pi)
                    cost=scale*((wg[:,None,:]@Bq)[:,0,:]*wg).sum(axis=1)
                    cost[peaks*max(ratio,1/ratio)**.5>450]=np.inf
                    k=np.argmin(cost)
                    if cost[k]<best:
                        best=cost[k]
                        solution=dict(T=T,N=N,real=True,mu=mu[k],weights=W@wg[k],omega=peaks[k],sign=np.sign(phase[k]),robust=0.,ratio=ratio)
    return solution,best
def scale_m(m,k,r):
    v=m[2].copy()
    v[[14,13]]*=np.sqrt(r)
    v[[14+k,13-k]]/=np.sqrt(r)
    return m[:2]+(v,None)
def calc(m,p,k):
    r=p['ratio']
    m1=scale_m(m,k,r)
    u=for_pair(m1,k)
    rho=assess(u,p)
    rate=e**2*2.e-14*(50/30)**4/(4*mass*HBAR*2*pi*m[1]*1000)
    J=paths(m,p,3200)
    a,b=eta(u)
    check=rho['proxy']+np.sum(2*rate*(a*a+b*b)*J)
    est=eval_both(m1,p,k)
    lower,upper=0.,1.
    for _ in range(34):
        z=(lower+upper)/2
        if channel(m1,p,J,[14,14+k],z*rate)[0]>.0004:upper=z
        else:lower=z
    return dict(omega_m=p['omega']*np.sqrt(r),omega_h=p['omega']/np.sqrt(r),cost_check=check,**est,white_fraction=lower)
def run():
    m=load()
    tab=[];prm=[]
    for k,N,T,b in [(1,8,80,False),(1,8,80,True),(1,16,80,True),(1,32,80,True),(1,16,60,True),(1,16,100,True),(1,16,140,True)]+[(i,16,80,True) for i in [2,4,7,10,13]]:
        sub=for_pair(m,k)
        p,target=plan(sub,T,N,step=.5,allow_balance=b)
        dat=calc(m,p,k)
        assert abs(dat['cost_check']/target-1)<1.e-4
        name='heat'+str(len(tab))
        prm.append(dict(**record(name,p),helper=k,drive_ratio=p['ratio']))
        tab.append(dict(id=name,k=k,T=T,N=N,min_cost=target,**dat))
        print(name,k,T,N,p['mu'],*[round(dat[z],7) for z in ('omega_m','omega_h','one_ideal','one_white','one_pink','white_fraction')],flush=True)
        save('heating.csv',tab);save('heat_pulses.csv',prm)
if __name__=='__main__':run()
