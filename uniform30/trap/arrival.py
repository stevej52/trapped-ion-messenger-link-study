"""Classical axial transport through final softened segment. No qubit or laser terms."""
from static import *
def evaluate(T,n=50,dx=.025):
    V=np.load(D/'static_path.npz')['V']
    dt=T/250/n
    tau=5.01
    # Use exact piecewise-linear 0.1 us command ramps for nominal T=25.
    command=V+tau*np.gradient(V,T/250,axis=0,edge_order=2)
    command[0]=V[0];command[-1]=V[-1]
    t=np.arange(n+1)[1:,None]*dt
    decay=np.exp(-t/tau)
    c=np.r_[300.,np.full(13,375.)]
    def equilibrium(x,v):
        def F(x):
            a,b,c=curves(x)
            return a@v,c@v
        X,J,r=axial(x,F)
        assert r<1e-5
        return X,J
    x0=harmonic(np.r_[-c[::-1],c],1.)[0]
    x,J=equilibrium(x0,V[0])
    s=np.arange(230.,440.,dx)
    table=fe(s)[0]
    vel=np.zeros(28)
    acc=np.zeros(28)
    diag=np.diag_indices(28)
    curr=V[0]
    beta=4*pi*pi/k1
    m=39.962590866*1.66053906660e-27
    for i in range(250):
        slope=(command[i+1]-command[i])/(T/250)
        prescribed=command[i]+(t-tau)*slope+(curr-command[i]+tau*slope)*decay
        curr=prescribed[-1]
        for v in prescribed:
            vel+=.5*dt*acc
            x+=dt*vel
            q=(x[14:]-230.)/dx
            j=q.astype(int);b=q-j
            a,r,y,z=(table[j-1]@v,table[j]@v,table[j+1]@v,table[j+2]@v)
            u=(y-a)/2;w=a-2.5*r+2*y-z/2;h=(z-a)/2+1.5*(r-y)
            E=r+b*(u+b*(w+h*b))
            d=x[:,None]-x
            p=d*d
            p[diag]=np.inf
            F=K*(d*(p**-1.5-(p+3600)**-1.5)).sum(axis=1)
            F[14:]+=E;F[:14]-=E[::-1]
            acc=F*beta
            vel+=.5*dt*acc
    records=[]
    for ref,v in [('instant',curr),('settled',V[-1])]:
        eq,J=equilibrium(x,v)
        lam,W=np.linalg.eigh(J*beta)
        wh=np.sqrt(lam)
        q=W.T@(x-eq)
        wn=W.T@vel
        nbar=.5*m*(wn**2+lam*q**2)/(wh*1.e6*1.054571817e-34)
        records.append(dict(T_us=T,dt_ns=dt*1000,dx_um=dx,reference=ref,max_rc_residual_uV=max(abs(curr-V[-1]))*1.e6,actual_gap_um=x[15]-x[14],target_gap_um=eq[15]-eq[14],n_total=sum(nbar),n_per_end=sum(nbar)/2,n_low_pair_ends_total=sum(nbar[:2]),n_next_pair_ends_total=sum(nbar[2:4]),max_position_nm=max(abs(x-eq))*1.e3))
    return records
def run():
    rows=[]
    for T,n in [(25,50),(25,100),(40,80),(60,120),(80,160)]:
        rr=evaluate(T,n)
        print(rr,flush=True)
        rows+=rr
        save('arrival.csv',rows)
if __name__=='__main__':run()
