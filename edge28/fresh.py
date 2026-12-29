"""Fresh independent stream plus 2-bit correlated faults. Same distributions, no hardware claims."""
from algebra import *
def run():
    A=bits(ref.build_balanced_52link_basis()[1])
    B=list(r1words())
    m=np.array([[synd(i<<(6*j),B[:12]) for i in range(64)] for j in range(6)],dtype='u4')
    sm2=np.full(4096,4294967295,'u4')
    for w in range(6):sm2[m[w,1:]]=256*w+np.arange(1,64)
    n=2**17
    rng=np.random.default_rng(418216)
    J=np.arange(n)
    counts={}
    for trial in range(128):
        mask=rng.random((6,n))<.012
        E=mask*rng.integers(1,64,(6,n),dtype='u4')
        pins=mask&(rng.random((6,n))<.68)
        soft=np.where(mask,~pins&(rng.random((6,n))<.75),rng.random((6,n))<.015)
        S=np.where(rng.random(n)<.15*.08)[0]
        w=rng.integers(0,6,len(S))
        E[w,S]=rng.integers(1,64,len(S))
        pins[w,S]=True
        pr=pins.sum(axis=0)
        sp=(E!=0).sum(axis=0)
        noisy=np.zeros(n,'u4')
        for q in range(13):noisy|=(rng.random(n)<.001).astype('u4')<<q
        # Extra two flips with probability 1e-4 per pass, key positions 0,1 in 0-based convention.
        faulty=noisy^((rng.random(n)<.0001).astype('u4')*3)
        for name,L,U in [('rev2',T,sm),('r1',m,sm2)]:
            syn=np.bitwise_xor.reduce(L[np.arange(6)[:,None],E],axis=0)
            for noise,bad in [('independent',noisy),('plus_fixed_01',faulty)]:
                y=syn^(bad&4095)
                item=U[y]
                k=(item>>8)%6
                valid=(np.bitwise_count(bad)%2==0)
                single=(item!=4294967295)&(((pr==1)&pins[k,J])|((pr==0)&(soft.sum(axis=0)==soft[k,J])))
                zero=(y==0)&(pr==0)
                pass0=(zero|single)&valid
                good=(zero&(sp==0))|(single&(sp==1)&(E[k,J]==(item&255)))
                flag=(pr==0)&(np.bitwise_count(y)<=2)&single
                for mode,v in [('hold',pass0),('targeted',pass0&~flag)]:
                    key=name,noise,mode
                    counts.setdefault(key,np.zeros(3,'i8'))
                    counts[key]+=[np.sum(v&good),np.sum(~v),np.sum(v&~good)]
    rows=[]
    for (a,b,c),z in counts.items():
        rows.append(dict(basis=a,noise=b,action=c,trials=z.sum(),correct=z[0],held=z[1],wrong=z[2],ppm=1e6*z[2]/z.sum()))
        print(a,b,c,z,1e6*z[2]/z.sum())
    write('fresh.csv',rows)
if __name__=='__main__':run()

