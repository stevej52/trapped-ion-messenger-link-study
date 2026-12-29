from near import *
from best import harmonic,curves,axial,k1,optimize,goal
from static import fe,repulse,K
def calc(gap,n=250):
    t=np.linspace(0.,25.,n+1)
    r=t/25.;y=10*r**3-15*r**4+6*r**5
    fs=1.-.62*y
    centers=300.+(goal(.38,gap)[1]-300.)*y
    V=[];vals=[]
    for time,f,s in zip(t,fs,centers):
        u=np.r_[s,np.full(13,375.)]
        c=np.r_[-u[::-1],u]
        x=harmonic(c,f)[0]
        v,res,z=optimize(x[14:],f,False,.3,1.,[0,1])
        def F(x):
            a,b,c=curves(x)
            return a@v,c@v
        X,J,R=axial(x,F)
        lam=np.linalg.eigvalsh(J/k1)
        assert R<1.e-6 and min(lam)>0
        V.append(v)
        vals.append(dict(t_us=time,f_target=f,s=s,x_m=X[14],x_h1=X[15],gap=X[15]-X[14],lowest_MHz=np.sqrt(min(lam)),max_voltage=max(abs(v)),max_Ez=max(abs(fe(X)[1]@v))))
    return np.array(V),vals
def evaluate(V,T,n=50,dx=.025):
    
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
    for g in [20.,19.]:
        v,r=calc(g)
        print('g',g,'gap',r[-1]['gap'],'max V',abs(v).max())
        np.savez(R/('path%d.npz'%g),V=v)
        for T in (25,40,50,60,80):
            up=v+5.01*np.gradient(v,T/250,axis=0,edge_order=2)
            dn=v-5.01*np.gradient(v,T/250,axis=0,edge_order=2)
            d=dict(gap=g,T=T,peak_pad=abs(v).max(),approach=abs(up).max(),leave=abs(dn).max(),max_Ez=max(x['max_Ez'] for x in r),min_f=min(x['lowest_MHz'] for x in r))
            print(d,flush=True);rows.append(d)
        save('path_limit.csv',rows)
if __name__=='__main__':run()

