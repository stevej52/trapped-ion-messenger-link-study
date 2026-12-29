from approach import *
def resample(v,T,percent=.85,limit=2.9):
    # Smooth the time density needed to allow either direction through the same RC stage.
    req=np.max(5.01*abs(np.gradient(v,axis=0))/(limit-abs(v)),axis=1)
    k=np.arange(-40,41)
    kernel=np.exp(-.5*(k/10)**2)
    req=np.convolve(np.pad(req,40,mode='edge'),kernel/kernel.sum(),mode='valid')
    dur=percent*req+(T-percent*np.trapezoid(req))/250
    assert min(dur)>0
    t=np.r_[0.,np.cumsum(.5*(dur[:-1]+dur[1:]))]
    # piecewise cubic Hermite interpolation
    j=np.linspace(0,T,251)
    u=np.interp(j,t,np.arange(251))
    ix=np.minimum(u.astype(int),249)
    h=(j-t[ix])[:,None]
    dt=(t[ix+1]-t[ix])[:,None]
    slope=np.gradient(v,t,axis=0,edge_order=2)
    slope[0]=0.;slope[-1]=0.
    k1=slope[ix];k2=slope[ix+1];delta=(v[ix+1]-v[ix])/dt
    return v[ix]+h*(k1+(h/dt)*(3*delta-2*k1-k2+(h/dt)*(k1+k2-2*delta)))
def run():
    rows=[]
    for gap in [20,19]:
        v=np.load(R/('path%d.npz'%gap))['V']
        for T in [25,30,35,40,45,50,55,60]:
            opts=[]
            for t in np.arange(.1,2,.05):
                try:q=resample(v,T,t)
                except AssertionError:continue
                u=5.01*np.gradient(q,T/250,axis=0,edge_order=2)
                if max(abs(q[0]-v[0]))>1.e-8 or max(abs(q[-1]-v[-1]))>1.e-8:continue
                opts.append((max(abs(q+u).max(),abs(q-u).max()),t))
            peak,t=min(opts)
            rows.append(dict(gap=gap,T=T,scale=t,peak=peak))
            print(gap,T,t,peak)
    save('retimed.csv',rows)
if __name__=='__main__':run()
