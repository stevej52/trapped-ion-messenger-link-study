"""Independent checks over both sets of outer rows, with syndrome columns X then Z per site."""
from replay import *
from collections import Counter
from functools import reduce
from operator import xor
import json
def sx(seq):return reduce(xor,seq,0)
def span(rows):
    s={0}
    for v in rows:s|={x^v for x in s}
    return s
def sym(v,w):return sum((((v>>(6*i))&7)&((w>>(6*i+3))&7)).bit_count()+(((w>>(6*i))&7)&((v>>(6*i+3))&7)).bit_count() for i in range(6))%2
def anti(x,y):return sum(i!=j and i!='I' and j!='I' for i,j in zip(x,y))%2
def p(s):return sum((('IXZY'.index(x)&1)+256*('IZXY'.index(x)&1))<<j for j,x in enumerate(s))
spec=json.loads((D/'distance.json').read_text(encoding='utf-8-sig'))
bars=spec['Xbars']+spec['Zbars']
inner=span(map(p,spec['stabilizers']))
def weight(k):
    base=sx(p(v) for i,v in enumerate(bars) if k>>i&1)
    return min(((v|v>>8)&255).bit_count() for v in [base^w for w in inner])
wt=list(map(weight,range(64)))
assert Counter(wt)=={0:1,3:28,4:35}
def at(v,j):return (v>>(6*j))&63
def sites(v):return [j for j in range(6) if at(v,j)]
def ion_weight(v):return sum(wt[at(v,j)] for j in range(6))
def r1words():
    with (D/'checks.csv').open(encoding='utf-8-sig') as h:
        for r in csv.DictReader(h):
            yield sum(anti(b,r['well'+str(j)])<<(j*6+i) for j in range(6) for i,b in enumerate(bars))
def swap(t):return sum((((at(t,i)&7)<<3)+(at(t,i)>>3))<<(6*i) for i in range(6))
def synd(t,rows):return sum(((t&v).bit_count()%2)<<i for i,v in enumerate(rows))
def assess(tag,H):
    rows=[swap(t) for t in H]
    assert sx(H)==0 and all(not sym(x,y) for x in rows for y in rows)
    S=span(rows)
    assert len(S)==4096 and min(len(sites(t)) for t in S if t)==5
    # Each site pair restriction bijects the 12 syndrome bits.
    si=[[synd(k<<(6*w),H[:12]) for k in range(64)] for w in range(6)]
    one={s[j]:i for i,s in enumerate(si) for j in range(1,64)}
    assert 0 not in one and len(one)==378
    valid=set(one)|{0}
    trigger=[s for s in valid if any((s^(1<<b)) in valid for b in range(12))]
    lookup={}
    edges=list(itertools.combinations(range(6),2))
    for i,j in edges:
        tab={si[i][a]^si[j][b]:(a<<(6*i))|(b<<(6*j)) for a,b in itertools.product(range(64),repeat=2)}
        assert len(tab)==4096
        lookup[(i,j)]=tab
    # Lower bound 3 sites, >=3 ions each. Enumerate all weight-three undetected errors.
    triple=Counter()
    for i,j,k in itertools.combinations(range(6),3):
        for a in range(1,64):
            e=lookup[i,j][si[k][a]]^(a<<(6*k))
            assert len(sites(e))==3 and e not in S and synd(e,H)==0
            triple[ion_weight(e)]+=1
    assert min(triple)==9 and sum(triple.values())==1260
    hist=Counter()
    fired=wrong=twos=ali=0
    # Syndrome of residual after applying a correction is zero by lookup construction.
    for loc,tab in lookup.items():
        for s,e in tab.items():
            assert synd(e,H)==s+((s.bit_count()&1)<<12)
            y=synd(e,H)
            for b in range(13):
                bad=y^(1<<b)
                assert bad.bit_count()%2==1
                fired+=1
            if len(sites(e))<2:continue
            twos+=1
            ali+=s in one
            for other,L in lookup.items():
                if other==loc:continue
                residue=e^L[s]
                assert residue not in S
                hist[len(sites(residue))]+=1
                wrong+=1
    assert wrong==833490 and ali==3780 and twos==59535 and fired==798720
    box=dict(arm=tag,rank=12,code_distance=min(triple),weight_nine_reps=triple[9],
        singles=len(one),two_sites=twos,aliases=ali,wrong_3=hist[3],wrong_4=hist[4],flips=fired,
        parity_requests=len(trigger),zero_needs_parity=0 in trigger,
        single_bit_alias_from_zero=sum((1<<i) in one for i in range(12)),
        five_sites=sum(len(sites(v))==5 for v in rows),six_sites=sum(len(sites(v))==6 for v in rows),
        ion_appearances=sum(map(ion_weight,rows)),tree_edges=sum(len(sites(v))-1 for v in rows))
    print(box)
    return box,rows,S
def routes(tag,rows):
    result=[]
    for j,row in enumerate(rows):
        s=sites(row)
        x=next((k for k in range(6) if k not in s),-1)
        result.append(dict(arm=tag,index=j+1,wells=len(s),skipped=x,min_ion_weight=ion_weight(row),min_links=len(s)-1))
    return result
def ringflow(rows):
    # Minimax over connected trees per check on a 6-cycle, possibly via an unused vertex.
    choices=[]
    for t in rows:
        s=sites(t)
        paths=[]
        if len(s)==5:
            k=next(i for i in range(6) if i not in s)
            paths.append(tuple(int(i not in (k,(k-1)%6)) for i in range(6)))
        paths.extend(tuple(int(j!=i) for i in range(6)) for j in range(6))
        choices.append(paths)
    # Every extra traversal replaces one 4-edge path by a 5-edge path.
    # Given fixed 4-edge paths, distribute omitted edges of the remaining paths.
    best={}
    for perm in itertools.product(*[[0,1] if len(w)==7 else [1] for w in choices]):
        fixed=[choices[i][0] for i,v in enumerate(perm) if not v]
        loads=[sum(w[i] for w in fixed)+sum(perm) for i in range(6)]
        for _ in range(sum(perm)):loads[loads.index(max(loads))]-=1
        total=sum(loads)
        if total not in best or max(loads)<max(best[total]):best[total]=loads
    return best

def bits(h):
    return [sum(int(v)<<j for j,v in enumerate(r)) for r in h]
def aliases(H):
    ss={synd(k<<(6*j),H) for j in range(6) for k in range(1,64)}
    return sorted(y for y in ss if y.bit_count()==2)
if __name__=='__main__':
    for H in [list(r1words()),bits(ref.build_balanced_52link_basis()[1])]:
        print(len(aliases(H)),aliases(H))
        print(Counter(ion_weight(swap(t)) for t in span(H) if len(sites(t))==5))
        print([ion_weight(swap(t)) for t in H])

