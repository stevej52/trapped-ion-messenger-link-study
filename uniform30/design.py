"""Solve for mirror-symmetric real pulse weights. The reported errors are ideal spin-force model diagnostics."""
from pulses import *
def phase_integral(q):
    return np.exp(.5j*q)*np.sinc(q/(2*pi))
def matrices(f,mu,T,N,real=True):
    # angular units rad/ms, time origin at pulse center.
    # Return final complex displacement coefficients and the phase area within each bin.
    v=np.atleast_1d(mu)[:,None]
    h=T*.001/N
    U=[2*pi*(v-f)*h]
    if real:U+=[-2*pi*(v+f)*h]
    t=np.arange(N)-N*.5
    exp=lambda q:np.exp(1j*q[...,None]*t)
    delta=sum(-1j*h*phase_integral(u)[...,None]*exp(u) for u in U)
    inside=0
    for i,u in enumerate(U):
        for j,b in enumerate(U):
            if i==j:
                a=np.where(abs(u)<.001,u/6-u**3/120+u**5/5040,(u-np.sin(u))/np.where(u==0,1,u**2))
                inside=inside+a[...,None]*h*h
            else:
                term=(phase_integral(b)-phase_integral(b-u))/(1j*np.where(abs(u)<1e-6,1,u))
                if np.min(abs(u))<1.e-6:
                    k=abs(u)<1e-6
                    q=b[k]-u[k]/2
                    term[k]=(phase_integral(q+1.e-5)-phase_integral(q-1.e-5))/2.e-5/1j
                inside=inside+h*h*(exp(b-u)*term[...,None]).imag
    return delta,inside
def quad(m,mu,T,N,real=True):
    d,I=matrices(m[1],mu,T,N,real)
    a,b=eta(m)
    A=(d.conj().transpose(0,2,1)@((2*a*b)[None,:,None]*d)).imag
    A=.5*(np.triu(A,1)+np.triu(A,1).transpose(0,2,1))
    ii=np.arange(N)
    A[:,ii,ii]+=((2*a*b)[None,:,None]*I).sum(axis=1)
    B=(d.conj().transpose(0,2,1)@((2*(a*a+b*b))[None,:,None]*d)).real
    return A,B
def optimize(m,T=80,N=8,real=True,span=25.,step=.05,robust=0.,lo=None,hi=None):
    mid=np.mean(m[1][:2]) if len(m[1])<28 else np.mean(m[1][[0,2]])
    if lo is None:lo,hi=mid-span,mid+span
    grid=np.arange(lo,hi+.001,step)
    z=np.eye(N//2)
    best=None
    for mug in np.array_split(grid,max(1,len(grid)//150)):
        A,B=quad(m,mug,T,N,real)
        if robust:
            for shift in [robust,-robust]:
                C,E=quad((m[0],m[1]+shift,m[2],m[3]),mug,T,N,real)
                B+=E
            B/=3
        for sign in [1,-1]:
            W=np.vstack((z,sign*z[::-1]))
            Aq=W.T@A@W
            Bq=W.T@B@W
            # maximize |quadratic phase| for a fixed residual, plus tiny peak regularization
            eye=np.eye(N//2)
            for reg in ([1.e-9,1.e-5] if N>=16 else [1.e-11]):
                L=np.linalg.inv(np.linalg.cholesky(Bq+reg*np.max(abs(Aq),axis=(1,2))[:,None,None]*eye))
                ev,V=np.linalg.eigh(L@Aq@L.transpose(0,2,1))
                for pick in (0,-1):
                    wg=(V[:,:,pick][:,None,:]@L)[:,0,:]
                    wg/=np.max(abs(wg),axis=1,keepdims=True)
                    phase=((wg[:,None,:]@Aq)[:,0,:]*wg).sum(axis=1)
                    scale=(pi/4)/np.maximum(abs(phase),1.e-30)
                    peaks=np.sqrt(scale)/(2*pi)
                    val=scale*((wg[:,None,:]@Bq)[:,0,:]*wg).sum(axis=1)
                    val[peaks>450]=np.inf
                    k=np.argmin(val)
                    if np.isfinite(val[k]) and (best is None or val[k]<best[0]):
                        best=val[k],dict(T=T,N=N,real=real,mu=float(mug[k]),weights=W@wg[k],omega=peaks[k],sign=np.sign(phase[k]),robust=robust)
    assert best
    return best[1]
def assess(m,p,shift=0.,gain=1.,real=None,cal=False,thermal=.5):
    # Exact thermal dephasing in this commuting spin-dependent-force model.
    f=m[1]+shift
    if real is None:real=p['real']
    d,i=matrices(f,p['mu'],p['T'],p['N'],real)
    w=p['weights'];a,b=eta((None,f,m[2],None))
    path=d[0]*w
    area=(i[0]*w**2).sum(axis=1)+(np.conj(np.cumsum(path,axis=1))*path).imag.sum(axis=1)
    phase=np.dot(2*a*b,area)
    omega=2*pi*p['omega']*gain
    if cal:omega=np.sqrt(pi/4/abs(phase))
    theta=phase*omega**2
    alpha=path.sum(axis=1)*omega
    cost=(2*thermal+1)*np.sum((a*a+b*b)*abs(alpha)**2)
    spins=np.array([[-1,-1],[-1,1],[1,-1],[1,1]])
    terms=spins@np.stack((a,b))*alpha
    D=np.sum(abs(terms[:,None]-terms[None,:])**2,axis=2)
    corr=np.prod(spins,axis=1)
    diff=(theta-p['sign']*pi/4)*(corr[:,None]-corr[None,:])
    trace=np.mean(np.exp(-(.5+thermal)*D)*np.cos(diff))
    return dict(proxy=cost,avg_error=.8*(1-trace),theta=theta,peak_kHz=omega/(2*pi),max_alpha=max(abs(terms).ravel()))
def record(name,p):
    return dict(id=name,T_us=p['T'],bins=p['N'],two_sidebands=p['real'],beat_kHz=p['mu'],peak_kHz=p['omega'],sign=p['sign'],robust_kHz=p['robust'],weights=' '.join('%.15g'%t for t in p['weights']))
def as_helper(m,k):
    v=m[2].copy()
    v[[1,k]]=v[[k,1]]
    return m[:2]+(v,m[3])
def check():
    m=endpoint()
    p=optimize(m,real=False)
    sc,pk,ph,_=exact(m,p['mu'],p['weights'])
    r=assess(m,p)
    np.testing.assert_allclose([sc[0],pk[0],ph[0]],[r['proxy'],r['peak_kHz'],r['theta']],rtol=2.e-7)
    # Independent direct midpoint integration for two-tone complex paths and signed area.
    p=optimize(m,real=True)
    count=65536
    t=(np.arange(count)+.5-count/2)*.08/count
    w=np.repeat(p['weights'],count//p['N'])
    dl=-1j*(.08/count)*np.exp(-2j*pi*m[1][:,None]*t)*(2*np.cos(2*pi*p['mu']*t)*w)
    a,b=eta(m)
    phase=np.dot(2*a*b,(dl*np.cumsum(dl,axis=1).conj()).imag.sum(axis=1))*(2*pi*p['omega'])**2
    np.testing.assert_allclose(phase,p['sign']*pi/4,atol=2.e-7)
    print('quadrature phase',phase,assess(m,p))
def run():
    check()
    source=models()
    params=[];evals=[]
    for model,bins,real,T,rob in [('free',8,False,80,0),('screened',8,False,80,0),('screened',8,True,80,0),('screened',16,True,80,.1),('screened',32,True,80,.15),('stiff',16,True,80,.1),('screened',16,True,100,.1),('full',16,True,80,.10)]:
        m=source[model]
        p=optimize(m,T,bins,real,robust=rob)
        name=model+'_'+str(len(params))
        params.append(record(name,p))
        print(name,round(p['mu'],3),round(p['omega'],2),*[round(assess(m,p,shift=q)['avg_error'],8) for q in (0.,.05,.1,.2,.5)],assess(m,p)['proxy'])
        for k,v in source.items():
            if k=='initial':continue
            for sh,gain in [(0.,1.),(-.1,1.),(.1,1.),(-.2,1.),(.2,1.),(-.5,1.),(.5,1.),(0.,1.01),(0.,.99),(0.,1.005),(0.,.995)]:
                for r in ([False,True] if p['real']==False else [True]):
                    evals.append(dict(id=name,test=k,shift_kHz=sh,gain=gain,real=r,**assess(v,p,sh,gain,r)))
    save('designed.csv',params);save('stress.csv',evals)
if __name__=='__main__':run()
