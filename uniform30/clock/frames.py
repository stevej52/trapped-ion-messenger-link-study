"""Signed R1 ideal-cat fault propagation. Python 3.10+, stdlib."""
from pathlib import Path
from collections import Counter
from itertools import combinations,product,permutations
from functools import reduce
from operator import xor
from math import comb
import csv
D=Path(__file__).resolve().parent
def read(f):
    with (D/f).open(encoding='utf-8-sig') as h:return list(csv.DictReader(h))
def write(f,rows):
    with (D/f).open('w',newline='') as h:
        w=csv.DictWriter(h,list(rows[0]));w.writeheader();w.writerows(rows)
plan=((1,2,5,9),(3,6,7,11),(4,8,10,12,13))
order=sum(plan,())
def num(i):return 1<<(i-1)
# Inner logical operators from prior distance.json. 3 X followed by 3 Z.
bars=['XXIIIZIZ','XIXZIIZI','XIIZXZII','IZIZIZIZ','IIZZIIZZ','IIIIZZZZ']
def anti(a,b):return sum(x!='I' and y!='I' and x!=y for x,y in zip(a,b))%2
def label(P):return sum(anti(P,bars[(j+3)%6])<<j for j in range(6))
assert [label(b) for b in bars]==[1<<i for i in range(6)]
def swap(a):return ((a&int('000111'*6,2))<<3)|((a&int('111000'*6,2))>>3)
signs={int(row['check']):row['sign'] for row in read('checks.csv')}
paths={int(row['check']):list(map(int,row['path'].split('-'))) for row in read('checks.csv')}
strings={int(row['check']):[row['well'+str(w)] for w in range(6)] for row in read('checks.csv')}
P={i:sum(label(v)<<(6*j) for j,v in enumerate(S)) for i,S in strings.items()}
basis={0}
for p in P.values():basis|={x^p for x in basis}
assert len(basis)==4096 and reduce(xor,P.values())==0
def sy(e):return sum(num(i)*((swap(P[i])&e).bit_count()%2) for i in P)
assert not any(sy(r) for r in P.values())
single={sy(j<<(6*w)):j<<(6*w) for w in range(6) for j in range(1,64)}
assert len(single)==378 and 0 not in single
outcomes=['held','clean','residual_syndrome','logical']
def result(obs,e):
    if obs and (obs.bit_count()==2 or obs not in single):return 0
    z=e^single.get(obs,0)
    if z in basis:return 1
    if sy(z):return 2
    return 3
def faults(seq):
    # Each wrong Bell endpoint toggles an inferred edge ZZ outcome, so helpers
    # beyond that cut have their X frame reversed. Equivalent up to full row.
    table=[]
    mask=8191
    for i in seq:
        mask^=num(i)
        path=paths[i]
        for j,w in enumerate(path[:-1],1):
            e=P[i]&sum(63<<(6*x) for x in path[j:])
            s=sy(e)
            assert s&num(i)==0
            for side in ('a','b'):
                table.append((f'M{i}_e{w}{side}',s&mask,e))
        for w in path:table.append((f'H{i}_w{w}',num(i),0))
    return table
def count(seq,label,out):
    fs=faults(seq)
    assert len(fs)==169
    details=[]
    totals={}
    for k in (0,1,2):
        counts=[0]*4
        for subset in combinations(fs,k):
            obs=reduce(xor,(f[1] for f in subset),0)
            e=reduce(xor,(f[2] for f in subset),0)
            decision=result(obs,e)
            counts[decision]+=1
            if k==1:
                details.append(dict(fault=subset[0][0],record=obs,ideal_final_syndrome=sy(e),outcome=outcomes[decision]))
                if subset[0][0].startswith('H'):assert decision==0
        assert sum(counts)==comb(169,k)
        totals[k]=counts
        out.append(dict(sequence=label,physical_read_flips=k,**dict(zip(outcomes,counts))))
    write('single_fault_'+label+'.csv',details)
    exp=[]
    for p in (4e-5,7e-5,0.0000769941740067,1e-4):
        x=[1e6*sum(totals[k][j]*p**k*(1-p)**(169-k) for k in totals) for j in range(4)]
        exp.append(dict(sequence=label,p_ion=p,**dict(zip((a+'_ppm' for a in outcomes),x)),three_plus_unclassified_ppm=1e6-sum(x)))
    return exp
def optimize():
    # Each batch can change contact order, without changing the link schedule.
    # Score the number of unflagged residuals strictly for one flipped read.
    best=[]
    rows=[]
    for k,batch in enumerate(plan):
        ranking=[]
        for perm in permutations(batch):
            seq=sum(plan[:k],())+perm+sum(plan[k+1:],())
            fs=faults(seq)
            scores=[result(s,e) for tag,s,e in fs if int(tag[1:].split('_')[0]) in batch]
            ranking.append((sum(v in [2,3] for v in scores),scores.count(3),scores.count(0),perm))
        n,l,h,choice=min(ranking)
        rows.append(dict(batch=k+1,order=' '.join(map(str,choice)),min_damaged=n,logical=l,held=h,orders_tested=len(ranking)))
        best.extend(choice)
    write('order_search.csv',rows)
    return tuple(best)
def verify_instrument():
    # Each five-bit helper branch contains the two complementary strings.
    # Exhaust all 256 readouts and each of the eight single-bit changes.
    for j in range(256):
        def frame(k):
            x=0
            for i in range(4):x|=(((x>>i)^(k>>(2*i))^(k>>(2*i+1)))&1)<<(i+1)
            return x
        x=frame(j)
        for b in range(8):
            residual=x^frame(j^(1<<b))
            assert residual==32-(1<<(1+b//2))
            assert min(residual.bit_count(),5-residual.bit_count()) in (1,2)
if __name__=='__main__':
    verify_instrument()
    best=optimize()
    print('Original',order,'candidate',best)
    rows=[]
    pp=count(order,'original',rows)+count(best,'candidate',rows)
    write('exact_patterns.csv',rows);write('probabilities.csv',pp)
    print(*rows,sep='\n');print(pp[1],pp[5])

