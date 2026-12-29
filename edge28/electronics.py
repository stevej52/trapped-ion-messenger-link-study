from transport import *
from math import exp,erfc,sqrt,log
def rc(t,a,b):
    return 1-(a*np.exp(-np.maximum(0,t)/a)-b*np.exp(-np.maximum(0,t)/b))/(a-b)
def run():
    rt=150*.5e-12*1.e6
    rp=167000*30.e-12*1.e6
    amp=1.e6/(2*pi*350000)
    def strobe(mu,sigma):
        return .5*(erfc((32-mu)/(2*sigma))+erfc((32+mu)/(2*sigma)))
    steps=[]
    for lag in [rt,.08]:
        for size in [50,75,100,200,500,1000,5000,10000]:
            tlo,thi=0.,10.
            for _ in range(65):
                tx=(tlo+thi)/2
                if size*rc(tx,lag,amp)<32:tlo=tx
                else:thi=tx
            for sigma in [4.5,sqrt(4.5**2+1.380649e-23*4.2/(.5e-12)*1.e12)]:
                x=strobe(0,sigma)
                p=strobe(size*rc(1.4,lag,amp),sigma)
                p5=strobe(size*rc(4.4,lag,amp),sigma)
                steps.append(dict(diff_step_uV=size,tap_us=lag,one_terminal_noise_uV=sigma,noiseless_cross_us=thi,latched_us=thi+.6,
                   detect_diff_strobe_2us=p,detect_diff_strobe_5us=p5,false_either=2*x-x*x,old_tap_5us=size*(1-exp(-5/rp))))
    print(steps[:2])
    save('sense.csv',steps)
    planes=[]
    peaks=[]
    # Normalize fields to the full source differential reference, per volt of common input.
    for offset in (375.,750.):
        X,Z=np.meshgrid(np.linspace(offset-20,offset+20,161),np.linspace(48,52,33))
        C=field(A,X,Z)+field(B,X,Z)
        gd=field(G,X,Z)
        def pct(v):return np.max(norm(v))*100/e0
        for freq in (1.e3,1.e4,1.e5,1.e6):
            p=1/(1+2j*pi*freq*rp*1.e-6)
            a=1/(1+2j*pi*freq*amp*1.e-6)
            lag=np.exp(-2j*pi*freq*1.e-6)
            old=lag/(1+1j*freq/30000)
            match=C*p-.64*gd*p*a
            arr=dict(distance_um=offset,freq_Hz=freq,passive_percent=pct(C),legacy_percent=pct(C-.64*gd*old),
                     matched_percent=pct(match),matched_extra_1us_percent=pct(C*p-.64*gd*p*a*lag),
                     guard_30k_percent=pct(C*p-.64*gd*a/(1+1j*freq/30000)),
                     matched_direct_percent=pct(p*(C-.64*gd)))
            planes.append(arr)
            if freq==1000:print(arr)
        t=np.arange(0,40.0001,.005)
        for lag in [0,1,-1]:
            y=1-np.exp(-t/rp)
            u=rc(t-lag,rp,amp) if lag!=-1 else y
            # Quadratic in time coefficients. Thin time chunks to limit allocations.
            cc=(C*C).sum(-1).ravel()
            cg=(C*gd).sum(-1).ravel()
            gg=(gd*gd).sum(-1).ravel()
            co=np.array([y*y,-1.28*y*u,.64**2*u*u]).T
            M=np.stack([cc,cg,gg])
            vs=np.sqrt(np.maximum(np.concatenate([(q@M).max(axis=1) for q in np.array_split(co,50)]),0))*100/e0
            peaks.append(dict(distance_um=offset,guard_delay_us=('direct' if lag<0 else lag),peak_percent=max(vs),at_us=t[vs.argmax()],at_5us_percent=vs[1000]))
    print(peaks[:3])
    save('frequency.csv',planes)
    save('transient.csv',peaks)
if __name__=='__main__':run()

