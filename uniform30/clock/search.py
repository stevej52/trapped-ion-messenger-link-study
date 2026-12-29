"""Search for an R1 schedule in which independently repeated links fit spare edge slots."""
from frames import *
from functools import lru_cache
allrows=set(range(1,14))
edges=range(6)
assert set(paths)==allrows
@lru_cache(None)
def find(a,suffix):
    # Returns the best ordering for this candidate set of rows on this suffix.
    waves=len(a)-1
    space=tuple(waves-sum(e in paths[i][:-1] for i in a) for e in edges)
    if min(space)<0:return None
    best=None
    for aa in permutations(a):
        mask=suffix
        slots=list(space)
        repeats=[];veto=[]
        for i in aa[::-1]:
            for e,syndrome,raw in cost[i]:
                obs=syndrome&mask
                if obs==0:
                    slots[e]-=1
                    repeats.append((i,e))
                elif obs in single and obs.bit_count()>2 and (single[obs]^raw) not in basis:
                    veto.append(obs)
            if min(slots)<0:break
            mask|=num(i)
        else:
            ans=(len(set(veto)),len(repeats),aa,tuple(repeats),tuple(sorted(set(veto))))
            if best is None or ans<best:best=ans
    return best
cost={}
for i in allrows:
    p=paths[i]
    ls=[]
    for k,e in enumerate(p[:-1],1):
        v=P[i]&sum(63<<(6*w) for w in p[k:])
        ls.append((e,sy(v),v))
    cost[i]=ls
def mask(a):return sum(num(i) for i in a)
def run():
    got=None
    for c in combinations(sorted(allrows),5):
        z=find(c,0)
        if z is None:continue
        for b in combinations(sorted(allrows-set(c)),4):
            a=tuple(sorted(allrows-set(c)-set(b)))
            y=find(b,mask(c))
            if y is None:continue
            x=find(a,mask(c+b))
            if x is None:continue
            score=(x[0]+y[0]+z[0],x[1]+y[1]+z[1],x,y,z)
            if got is None or score<got:
                got=score; print(got,flush=True)
                if got[0]==0 and got[1]==4:return got
    return got
if __name__=='__main__':print('best',run())

