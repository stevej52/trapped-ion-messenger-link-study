"""Gapless strip radial RF and single-ion heating diagnostics."""
from modes import *
a=15e-6; b=60e-6; h=math.sqrt(a*b)
MHz=38.;Om=2*np.pi*MHz*1.e6
curv=4*h/np.pi*(b/(h*h+b*b)**2-a/(h*h+a*a)**2)
qv=2*e*abs(curv)/(mass*Om*Om)
def halftrace(freq,V,n=4096):
    """Mathieu tau=Omega*t/2, diagonalized symmetric 13-ion core. Exact propagation of frozen coefficient."""
    A=-2*(np.atleast_1d(freq)/MHz)**2
    Q=qv*V
    step=np.pi/n
    a0,b0,c0,d0=np.ones_like(A),np.zeros_like(A),np.zeros_like(A),np.ones_like(A)
    for coef in 2*Q*np.cos(2*step*(np.arange(n)+.5)):
        k=A-coef
        u=k*step**2
        co=1-u/2+u*u/24-u*u*u/720
        si=step*(1-u/6+u*u/120-u*u*u/5040)
        a0,b0,c0,d0=co*a0+si*c0,co*b0+si*d0,co*c0-k*si*a0,co*d0-k*si*b0
    assert np.max(abs(a0*d0-b0*c0-1))<2.e-9
    return .5*(a0+d0)
def secular(t):return MHz/(2*np.pi)*np.arccos(np.clip(t,-1.,1.))
def tune(f,radial):
    lo,hi=0.,28.
    for _ in range(36):
        mid=.5*(lo+hi)
        if secular(halftrace(f,mid,n=768))[0]<radial:lo=mid
        else:hi=mid
    return .5*(lo+hi)
def critical(maxF):
    # First lower RF boundary for equal-curvature transverse confinement.
    lo,hi=0.,20.
    for _ in range(30):
        mid=.5*(lo+hi)
        if halftrace(maxF,mid,n=384)[0]>1:lo=mid
        else:hi=mid
    return hi
def audit():
    print('axial filter factors',np.exp(2*np.pi*np.array([50,30])/24.))
    print('radial gradient per V',curv,'abs Mathieu q per V',qv)
    store=tune(1.,6.2)
    RF=[]
    summary=[]
    for f in [1.,.38]:
      for name,src in [('core',core(f)),('single24',case(24,f=f,fm=f)),('double24',case(24,24,f=f,fm=f,fh=f)),('park60',case(24,60,f=f,fm=f,fh=f)),('full',full(f=f))]:
        F=src[2]
        Vmin=critical(max(F))
        print('loaded support / axial f / weakest radial threshold / critical voltage',name,f,np.sqrt((max(F)**2-f*f)/2),Vmin)
        for V in [48.,store,.99*store,1.01*store]:
            T=halftrace(F,V,n=4096)
            np.testing.assert_allclose(T,halftrace(F,V,n=2048),atol=7.e-6,rtol=1.e-5)
            stable=abs(T)<1
            growth=np.exp(np.arccosh(np.maximum(1.,abs(T))))
            if V==store:print('  V q stable min/COM MHz',V,qv*V,stable.sum(),min(secular(T)) if stable.all() else 'unstable',secular(T[0]))
            summary.append(dict(cluster=name,count=len(F),axial_ref_MHz=f,rf_peak_V=V,min_rf_peak_V=Vmin,stable=int(stable.sum()),
                max_axial_MHz=max(F),COM_rad_MHz=secular(T[0]) if stable[0] else '',weakest_rad_MHz=min(secular(T)) if stable.all() else ''))
            for j,fq in enumerate(F):
                RF.append(dict(cluster=name,storage_or_dwell_MHz=f,Vpeak=V,curvature_V_per_m2=V*curv,abs_q=qv*V,
                       axial_mode=j,axial_MHz=fq,a=-2*(fq/MHz)**2,halftrace=T[j],stable=int(stable[j]),Floquet_growth_per_RF_period=growth[j],
                       radial_MHz=secular(T[j]) if stable[j] else ''))
    write('rf.csv',RF)
    write('rf_summary.csv',summary)
    heat=e**2*2e-14/(4*mass*hbar*2*np.pi*1e6)
    results=[]
    print('quanta per s at 1 MHz and 50/30 um',heat,heat*(50/30)**4)
    for alpha in [0,1,2]:
        for low_us in [880.,17*80.,18*80.,18*(80+50)]:
            n=heat*(50/30)**4*1.e-6*(22000-low_us+low_us/.38**(1+alpha))
            results.append(dict(noise_power_exponent=alpha,dwell_us=low_us,isolated_quanta=n))
            print(alpha,low_us,n)
    write('heating.csv',results)
if __name__=='__main__':audit()
