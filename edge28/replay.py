"""Reproduce the submitted scenarios using a second, vectorized random stream implementation.
No physical interpretation is added to the supplied probabilities."""
from pathlib import Path
import csv,itertools
import numpy as np
import submitted as ref
D=Path(__file__).resolve().parent
O=D/'results'
O.mkdir(exist_ok=True)
def write(file,rows):
    with (O/file).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
N=262144
case=("Rev2",20,.012,.15,1,1,.001)
def tables():
    H,H13,uses,mx,loads=ref.build_balanced_52link_basis()
    np.savetxt(O/"H13.csv",H13,fmt="%d",delimiter=",")
    T=np.zeros((6,64),dtype='u4')
    sm=np.full(4096,4294967295,dtype='u4')
    for j in range(6):
        for i in range(1,64):
            y=sum(int(np.bitwise_xor.reduce(r[6*j:6*j+6][[(i>>b)&1==1 for b in range(6)]]))<<k for k,r in enumerate(H))
            assert sm[y]==4294967295
            T[j,i]=y
            sm[y]=j*256+i
    return T,sm
T,sm=tables()
def cpu(case):
    name,ms,bg,burst,guard,tri,read=case
    state=(np.arange(1,N+1,dtype='u4')*np.uint32(2654435761)+np.uint32(1013904223))
    allidx=np.arange(N)
    def step(idx):
        x=state[idx]
        x^=x<<13
        x^=x>>17
        x^=x<<5
        state[idx]=x
        return x
    def yes(idx,p):
        return (step(idx)&0xffffff).astype('f4') < np.float32(p*16777216)
    step(allidx)
    errs=np.zeros((N,6),'u4')
    pins=np.zeros(N,'u4')
    soft=np.zeros(N,'u4')
    for j in range(6):
        f=yes(allidx,bg)
        ii=allidx[f]
        errs[ii,j]=1+step(ii)%63
        take=yes(ii,.68 if tri else .10)
        pins[ii[take]]|=1<<j
        left=ii[~take]
        soft[left[yes(left,.75)]]|=1<<j
        jj=allidx[~f]
        soft[jj[yes(jj,.015)]]|=1<<j
    ii=allidx[yes(allidx,burst)]
    loc=step(ii)%6
    if guard:
        f=yes(ii,.08)
        ii,loc=ii[f],loc[f]
    errs[ii,loc]=1+step(ii)%63
    if guard and tri:pins[ii]|=1<<loc
    if not guard:
        sel=yes(ii,.45)
        jj=ii[sel]
        errs[jj,(loc[sel]+1)%6]=1+step(jj)%63
    true=np.zeros(N,'u4')
    support=np.zeros(N,'u4')
    for j in range(6):
        true^=T[j,errs[:,j]]
        support|=(errs[:,j]>0).astype('u4')<<j
    bad=np.zeros(N,'u4')
    for k in range(13):bad|=yes(allidx,read).astype('u4')<<k
    word=true^(bad&4095)
    parity_bad=np.bitwise_count(bad)%2==1
    out=np.ones(N,'u1')
    cnt=np.bitwise_count(pins)
    double=(cnt==2)&~parity_bad
    outside=(support & ~pins)!=0
    out[double]=np.where((~outside[double])&(bad[double]==0),0,2)
    zero=(cnt==0)&(word==0)&~parity_bad
    out[zero]=np.where(support[zero]==0,0,2)
    v=sm[word]
    site=(v>>8)%6
    bit=1<<site
    allow=~parity_bad&(v!=4294967295)&(((cnt==1)&(pins==bit))|((cnt==0)&((soft&~bit)==0)))
    ok=(support==bit)&(errs[allidx,site]==(v&255))
    out[allow]=np.where(ok[allow],0,2)
    return out,double,errs,pins,soft,bad,word,dict(pair_attempts=int(double.sum()),pair_outside_support=int((double&outside).sum()),
         wrong_pair_branch=int(((out==2)&double).sum()),odd_readouts=int(parity_bad.sum()),
         soft_on_zero_released=int((zero&(soft>0)).sum()))

def run(gpu=True):
    from contextlib import ExitStack
    a,pair,e,p,s,b,w,detail=cpu(case)
    v=a.copy()
    v[pair]=1
    print(detail)
    stats=[]
    def add(mode,x):
        good,held,wrong=map(int,np.bincount(x,minlength=3)) if x.ndim==1 else map(int,x[0])
        n=good+held+wrong
        stats.append(dict(mode=mode,trials=n,correct=good,held=held,wrong=wrong,correct_per_hour=180000*good/n,
           held_per_hour=180000*held/n,wrong_per_million=1e6*wrong/n,ppm_of_releases=1e6*wrong/(n-held)))
        print(stats[-1])
    for m,x in zip(('auto','hold'),[a,v]):add(m,x)
    write('metadata.csv',[detail])
    write('wrong.csv',[dict(trial=i,true_errors=' '.join(map(str,e[i])),pins=p[i],soft=s[i],flip_mask=b[i],obs12=w[i],auto=a[i],hold=v[i]) for i in np.where(a==2)[0]])
    if gpu:
        from gpu_cl import Job,devices
        B=2**19
        G=2**26
        agg=np.zeros((2,3),'i8')
        traces=[]
        with ExitStack() as ctx:
            jobs=[]
            for dev in devices():
                j=ctx.enter_context(Job(dev,ref.OPENCL_REV2_KERNEL,'sim_rev2_decoder'))
                jobs.append((j,j.buffer(T),j.buffer(sm),j.buffer(np.zeros(B,'u1'))))
            assert len(jobs)==2
            for k,expected in enumerate([a,v]):
                by_card=np.zeros((2,3),'i8')
                for start in range(0,G,2*B):
                    for d,(j,t,u,o) in enumerate(jobs):
                        j.run(B,start+d*B,B,1-k,t,u,o)
                    for d,(j,t,u,o) in enumerate(jobs):
                        data=j.read(o,np.empty(B,'u1'))
                        if start==0 and d==0:np.testing.assert_array_equal(data[:N],expected)
                        by_card[d]+=np.bincount(data,minlength=3)
                # Also verify all original trials on each device, independently
                for d,(j,t,u,o) in enumerate(jobs):
                    j.run(N,0,N,1-k,t,u,o)
                    repro=j.read(o,np.empty(N,'u1'))
                    np.testing.assert_array_equal(repro,expected)
                    traces.append(dict(card=j.device.name,policy=['auto','hold'][k],checked_vs_CPU=N,mismatches=0,extension_including_original=G//2,correct=by_card[d,0],held=by_card[d,1],wrong=by_card[d,2]))
                agg[k]=by_card.sum(axis=0)
                assert agg[k].sum()==G
                add(['auto','hold'][k],agg[k:k+1])
        write('devices.csv',traces)
        print(traces)
    write('replay.csv',stats)
if __name__=='__main__':
    import sys
    run('--cpu' not in sys.argv)

