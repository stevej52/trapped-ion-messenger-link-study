from retime import *
from static import K
def evaluate(V,T,n=50,dx=.025):
    
    dt=T/(len(V)-1)/n
    tau=5.01
    # Use exact piecewise-linear 0.1 us command ramps for nominal T=25.
    command=V+tau*np.gradient(V,T/(len(V)-1),axis=0,edge_order=2)
    command[0]=V[0];command[-1]=V[-1];command[250]=V[250];command[750]=V[750]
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
    for i in range(len(V)-1):
        slope=(command[i+1]-command[i])/(T/(len(V)-1))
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
    v=np.load(R/'path20.npz')['V']
    q=resample(v,40,.5)
    u=q+5.01*np.gradient(q,.16,axis=0,edge_order=2)
    w=q-5.01*np.gradient(q,.16,axis=0,edge_order=2)
    u[[0,-1]]=q[[0,-1]];w[[0,-1]]=q[[0,-1]]
    np.savez(R/'final_path.npz',pad=q,in_cmd=u,out_cmd=w[::-1])
    rf=[]
    c=np.r_[300.,np.full(13,375.)]
    x=harmonic(np.r_[-c[::-1],c],1.)[0]
    for i,vec in enumerate(q):
        def F(z):
            a,b,j=curves(z)
            return a@vec,j@vec
        x,J,err=axial(x,F)
        assert np.linalg.eigvalsh(J)[0]>0 and err<1.e-6
        if i%25==0:
            g=test(*linear(x,vec),16.,256)
            rf.append(dict(t_us=i*.16,gap=x[15]-x[14],**g))
    save('final_rf.csv',rf)
    print('rf',min(d['stable'] for d in rf),min(d['lowest_radial_MHz'] for d in rf),rf[-1],flush=True)
    both=np.vstack((q,np.tile(q[-1],(500,1)),q[-2::-1]))
    rr=[]
    for n in [40,80,160]:
        out=evaluate(both,160,n)
        print('roundtrip',n,out[0]['n_total'],out[1]['n_total'],flush=True)
        rr+=out
        save('final_roundtrip.csv',rr)
if __name__=='__main__':run()

