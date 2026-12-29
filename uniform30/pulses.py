"""Run the unmodified attachment OpenCL kernel. Reconstruct symmetry omitted by the submitted kernel."""
from osc import *
from contextlib import ExitStack
def eta(m):
    x,f,v,c=m
    return .08*np.sqrt(1000/f)*v[:2]
def draws(start,n):
    seed=np.arange(start+1,start+n+1,dtype='u4')*np.uint32(747796405)+np.uint32(2891336453)
    def rng():
        seed[:]^=seed<<13
        seed[:]^=seed>>17
        seed[:]^=seed<<5
        return (seed&0xffffff).astype('f4')/np.float32(16777216)
    rng()
    off=rng()*50-25
    w=np.array([rng()*2-1 for i in range(4)]).T
    w/=np.maximum(np.max(np.abs(w),axis=-1,keepdims=True),1.e-4)
    sign=np.where(rng()<.5,1.,-1.)
    return off,np.column_stack([w,w[:,::-1]*sign[:,None]]),sign
def exact(m,mu,w,duration=80.,amplitude=None):
    # Direct double precision using sinc and non-singular areas. ms and radians.
    x,f,v,c=m
    a,b=eta(m)
    w=np.atleast_2d(w)
    d=2*pi*(np.atleast_1d(mu)[:,None]-f)
    h=duration*.001/w.shape[1]
    u=d*h
    tiny=abs(u)<.001
    q=np.where(tiny,1.,u)
    area=h*h*np.where(tiny,u/6-u**3/120+u**5/5040,(q-np.sin(q))/q**2)
    val=-1j*h*np.sinc(u/(2*pi))*np.exp(.5j*u)
    rot=np.exp(1j*u)
    pos=np.zeros_like(val)
    ar=np.zeros_like(u)
    for wi in w.T:
        dt=val*wi[:,None]
        ar+=wi[:,None]**2*area+(np.conj(pos)*dt).imag
        pos+=dt
        val=val*rot
    coeff=2*(ar*(a*b)).sum(axis=1)
    peak=np.sqrt((pi/4)/np.maximum(abs(coeff),1.e-30)) if amplitude is None else np.broadcast_to(amplitude,len(coeff))*2*pi
    score=(abs(pos)**2*(2*(a*a+b*b))).sum(axis=1)*peak**2
    return score,peak/(2*pi),coeff*peak**2,pos*peak[:,None]
def run():
    from gpu_cl import Job,devices
    code=(D/'submitted.py').read_text(encoding='utf-8').split('OPENCL_14MODE_GATE_KERNEL = r"""')[1].split('"""')[0]
    N=131072;B=8192
    u32=lambda value:int(np.float32(value).view('u4'))
    best=[];logs=[]
    with ExitStack() as st:
        jobs=[st.enter_context(Job(dev,code,'search_14mode_pulses')) for dev in devices()]
        assert len(jobs)==2
        for label,m in models().items():
            x,f,V,c=m
            if len(f)!=14:continue
            mid=float(np.float32(f[:2]).mean())
            jbs=[]
            for j in jobs:
                bufs=[j.buffer(np.array(z,'f4')) for z in (f,*eta(m),np.zeros(B),np.zeros(B),np.zeros((B,5)))]
                jbs.append((j,bufs))
            out=np.zeros((N,10));out[:,0]=np.arange(N)
            for start in range(0,N,2*B):
                for i,(j,b) in enumerate(jbs):j.run(B,start+i*B,B,u32(80),u32(mid),*b)
                for i,(j,b) in enumerate(jbs):
                    a=start+i*B
                    data=out[a:a+B]
                    for k in [1,2]:
                        data[:,k]=j.read(b[k+2],np.empty(B,'f4'))
                    par=j.read(b[5],np.empty((B,5),'f4'))
                    off,w,sg=draws(a,B)
                    mu=mid+off
                    mask=data[:,2]<99998
                    assert np.max(abs(par[mask,0]-mu[mask]))<.0001
                    assert np.max(abs(par[mask,1:]-w[mask,:4]))<1.e-6
                    sc,om,theta,_=exact(m,mu.astype('f8'),w)
                    data[:,3]=mu;data[:,4]=sg
                    data[:,5]=sc;data[:,6]=om;data[:,7]=theta
                    data[:,8]=np.minimum(1.,sc+.5*(om>450))
                    data[:,9]=i
            for i,(j,b) in enumerate(jbs):
                d=out[out[:,9]==i]
                logs.append(dict(model=label,gpu=j.device.name,trial_count=len(d),gpu_best=d[:,1].min(),cpu_best=d[:,8].min(),
                    cpu_pass=np.sum(d[:,8]<.0004),gpu_pass=np.sum(d[:,1]<.0004),top_id=int(d[np.argmin(d[:,1]),0])))
                for bf in b:j.release_buffer(bf)
            for method,col in [('gpu',1),('cpu',8)]:
                r=out[np.argmin(out[:,col])]
                t=int(r[0]);w=draws(t,1)[1][0]
                best.append(dict(model=label,winner=method,id=t,gpu_cost=r[1],cpu_cost=r[8],gpu_peak=r[2],cpu_peak=r[6],mu=r[3],sign=r[4],envelope=' '.join('%.10g'%u for u in w),theta=r[7]))
            print(best[-1])
    save('gpu.csv',logs)
    save('random.csv',best)
if __name__=='__main__':run()
