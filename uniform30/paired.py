"""Test two simultaneous force gates at the corrected, loaded static endpoint."""
from design import *
import itertools
HBAR=1.054571817e-34
def load():
    s=np.load(D/'trap'/'best.npz')
    x=s['x_um']
    m=(x,s['f_hz']/1000,s['U'],None)
    return m
def for_pair(m,k):
    v=m[2].copy()
    v[[0,1]]=m[2][[14,14+k]]
    return m[:2]+(v,None)
def paths(m,p,count=1600):
    # Midpoint integration of the time-resolved response to independent displacement kicks.
    f=m[1];N=p['N'];h=p['T']*.001/N
    j=np.arange(count)
    t=(j+.5)*h*N/count
    seg=np.floor(t/h).astype(int)
    past=seg*h
    d,_=matrices(f,p['mu'],p['T'],N,True)
    ends=np.cumsum(d[0]*p['weights'],axis=-1)
    prev=np.column_stack([np.zeros(len(f)),ends[:,:-1]])[:,seg]
    cur=0
    for det in [2*pi*(p['mu']-f[:,None]),-2*pi*(p['mu']+f[:,None])]:
        cur=cur-1j*(t-past)*phase_integral(det*(t-past))*np.exp(1j*det*(past-h*N*.5))
    pos=(prev+cur*p['weights'][seg])*2*pi*p['omega']
    return ((abs(ends[:,[-1]]*2*pi*p['omega']-pos)**2).mean(axis=1)*p['T']*1.e-6)
def channel(m,p,k,ids,rate,thermal=.5):
    f=m[1]
    a=.08*np.sqrt(1000/f)*m[2][ids]
    d,i=matrices(f,p['mu'],p['T'],p['N'],True)
    w=p['weights']*2*pi*p['omega']
    path=d[0]*w
    area=(i[0]*w**2).sum(axis=1)+(np.conj(np.cumsum(path,axis=1))*path).imag.sum(axis=1)
    theta=2*(a*area)@a.T
    target=np.zeros_like(theta)
    for j in range(0,len(ids),2):target[j,j+1]=p['sign']*pi/4
    diff=np.triu(theta,1)-target
    spins=np.array(list(itertools.product([-1,1],repeat=len(ids))))
    phase=((spins@diff)*spins).sum(axis=1)
    q=spins@a
    delta=(q[:,None]-q[None,:])**2
    D=delta@((.5+thermal)*abs(path.sum(axis=1))**2+k*rate)
    v=np.mean(np.exp(-D)*np.cos(phase[:,None]-phase[None,:]))
    n=len(spins)
    return n/(n+1)*(1-v),np.max(abs(diff))
def eval_both(m,p,k=1):
    freq=m[1]
    heat=e**2*2.e-14*(50/30)**4/(4*mass*HBAR*2*pi*1e6)*1000/freq
    J=paths(m,p)
    np.testing.assert_allclose(J,paths(m,p,3200),rtol=.002,atol=1e-6)
    data={}
    for lab,scale in [('ideal',0.),('white',1.),('pink',1000/freq)]:
        data['one_'+lab]=channel(m,p,J,[14,14+k],heat*scale)[0]
        data['both_'+lab],data['angle_max_rad']=channel(m,p,J,[14,14+k,13,13-k],heat*scale)
    return data
def run():
    m=load()
    rows=[];parameters=[]
    for T,n,rob,helpers in [(80,8,0,[1]),(80,16,.1,[1]),(80,16,0,[1]),(80,8,.1,range(1,14)),(80,16,.25,[1]),(100,16,.1,[1]),(60,16,.1,[1])]:
        for k in helpers:
            sub=for_pair(m,k)
            p=optimize(sub,T,n,True,step=.1,robust=rob)
            name='loaded'+str(len(rows))
            parameters.append(record(name,p))
            inf=assess(sub,p)
            est=eval_both(m,p,k)
            d=dict(id=name,helper=k,T=T,segments=n,robust=rob,peak=p['omega'],beat=p['mu'],proxy=inf['proxy'],**est)
            assert abs(inf['avg_error']-est['one_ideal'])<2.e-12
            for delta in [.05,.1,.2,.5]:
                d['worst_shift_'+str(delta)]=max(assess(sub,p,shift=sgn*delta)['avg_error'] for sgn in [-1,1])
            d['worst_1pct_intended_amplitude']=max(assess(sub,p,gain=g)['avg_error'] for g in [.99,1.01])
            rows.append(d)
            print(name,k,*['%.5g'%d[t] for t in ['peak','beat','one_ideal','one_white','one_pink','both_ideal','worst_shift_0.1']],flush=True)
    save('loaded_pulses.csv',parameters);save('loaded_results.csv',rows)
if __name__=='__main__':run()
