"""Construct and verify 10-wave 56-Bell-pair variant and cross-check the failure physically."""
from frames import *
batches=((13,4,12,8),(10,3,7,11),(1,5,2,6,9))
canonical=sum(batches,())
def assign(rows,waves,repeated=(9,)):
    tasks=[[r for r in rows if e in paths[r][:-1]] for e in range(6)]
    for duplicate in repeated:
        if duplicate in rows:
            for e in paths[duplicate][:-1]: tasks[e].append(duplicate)
    def go(done):
        if len(done)==6:return done if all(not x or x!=y for x,y in zip(done[0],done[-1])) else None
        ids=tasks[len(done)]
        assert len(ids)<=waves
        for opt in sorted(set(permutations(ids+[0]*(waves-len(ids))))):
            if done and any(x and x==y for x,y in zip(done[-1],opt)):continue
            ans=go(done+[opt])
            if ans:return ans
        return None
    return list(zip(*go([])))
def build(extra=False):
    repeated=(9,13) if extra else (9,)
    root="extended" if extra else "protected"
    out=[]; wave=0
    used=Counter()
    contacts=[];reads=[];ws=[]
    for b,rows in enumerate(batches,1):
        assigned={}
        for w in range(6):
            ids=[r for r in rows if w in paths[r]]
            assert len(ids)<=5
            assigned[w]={r:k for k,r in enumerate(ids,1)}
        for pattern in assign(rows,len(rows)-1+int(extra and b==1),repeated):
            wave+=1
            ws.append(dict(batch=b,wave=wave,**{f'e{e}{(e+1)%6}':r for e,r in enumerate(pattern)}))
            busy=set()
            for e,i in enumerate(pattern):
                if not i:continue
                used[i,e]+=1
                f=(e+1)%6
                l,r=assigned[e][i],assigned[f][i]
                assert (e,l) not in busy and (f,r) not in busy
                busy.update(((e,l),(f,r)))
                out.append(dict(batch=b,wave=wave,edge=e,check=i,left_well=e,left_helper=l,right_well=f,right_helper=r,
                          occurrence=used[i,e]))
        for i in rows:
            for w in paths[i]:
                h=assigned[w][i]
                for k,(j,p) in enumerate([(j,p) for j,p in enumerate(strings[i][w]) if p!='I'],1):
                    assert k<=4
                    contacts.append(dict(batch=b,check=i,layer=k,well=w,helper=h,data_ion=j,pauli=p))
                reads.append(dict(batch=b,check=i,well=w,helper=h,sign=signs[i]))
    assert used==Counter({(i,e):1+(i in repeated) for i in paths for e in paths[i][:-1]})
    assert wave==10+extra and len(contacts)==208 and len(reads)==65 and len(out)==56+extra*4
    write(root+'_links.csv',out);write(root+'_contacts.csv',contacts)
    write(root+'_helper_reads.csv',reads);write(root+'_waves.csv',ws)
    print('verified',root,len(ws),'waves')
def verify_record():
    # Direct Pauli computation on 48 physical data positions, no use of propagated 36-bit labels.
    # A wrong endpoint on row 1 edge 34 has helper X-frame error on wells 4 and 5.
    row={i:''.join(strings[i]) for i in order}
    err='I'*32+row[1][32:]
    bits=[anti(row[i],err) for i in order]
    outcome=[bits[k]^int(signs[i]=='-') for k,i in enumerate(order)]
    record=sum(bit<<(i-1) for i,bit in zip(order,bits))
    assert record==226 and record.bit_count()==4
    # Signed rows are measured plus on an ideal codeword. Unnormalized X outcomes include the sign.
    # Correct on W1 by logical X2 X3 Z1 Z2. Pauli multiplication suppresses global phase.
    def mul(a,b):return ''.join('IXZY'['IXZY'.index(x)^'IXZY'.index(y)] for x,y in zip(a,b))
    corr='I'*8+reduce(mul,[bars[j] for j in (1,2,3,4)])+'I'*32
    after=mul(err,corr)
    assert all(not anti(row[i],after) for i in row)
    inner=['XXXXXXXX','ZZZZZZZZ','IXIXYZYZ','IXZYIXZY','IYXZXZIY']
    assert all(not anti(after[8*w:8*w+8],p) for p in inner for w in range(6))
    # All nonzero outer stabilizers have support >=5 wells in the inner logical quotient.
    assert min(sum(bool((z>>(6*w))&63) for w in range(6)) for z in basis if z)==5
    # Independent proof: exhibit an explicit physical Pauli commuting with every stabilizer
    # and anticommuting with the residual, by enumerating the single-well logical labels.
    candidates=[]
    for w in range(6):
        for k in range(1,64):
            p='I'*(8*w)+reduce(mul,[bars[j] for j in range(6) if k>>j &1])+'I'*(40-8*w)
            obs=sum(anti(row[i],p)<<(i-1) for i in row)
            candidates.append((obs,p))
    one=dict(candidates);assert len(one)==378 and one[record]==corr
    witness=next(mul(mul(a,b),one[x^y]) for (x,a),(y,b) in combinations(candidates,2)
                 if x^y in one and anti(after,mul(mul(a,b),one[x^y])))
    assert all(not anti(row[i],witness) for i in row)
    assert all(not anti(witness[8*w:8*w+8],p) for p in inner for w in range(6))
    write('logical_case.csv',[dict(order=' '.join(map(str,order)),record_raw_xparity=''.join(map(str,outcome)),
        sign_corrected_time_order=''.join(map(str,bits)),record_LSB_first_by_ID=''.join(str(record>>k&1) for k in range(13)),
        syndrome=record,physical_error=err,misapplied=corr,residual=after,anticommuting_logical=witness)])
    print('case',record,bits,outcome,witness)
def audit(extra=False):
    root="extended" if extra else "protected"
    n=177+8*extra
    fs=faults(canonical)
    links=[]
    for tag,s,e in fs:
        if tag.startswith('M9_') or (extra and tag.startswith('M13_')):
            flag=1<<(int(tag.split('_e')[1][0])+6*int(tag.startswith('M13_')))
            links.extend([(tag,s,e,flag),('repeat_'+tag,0,0,flag)])
        else: links.append((tag,s,e,0))
    assert len(links)==n
    out=[]
    for k in range(3):
        bins=[0]*4
        detail=[]
        for subset in combinations(links,k):
            record=reduce(xor,(f[1] for f in subset),0)
            e=reduce(xor,(f[2] for f in subset),0)
            flag=reduce(xor,(f[3] for f in subset),0)
            y=0 if flag else result(record,e)
            bins[y]+=1
            if k==1:detail.append(dict(read=subset[0][0],record=record,flag=flag,outcome=outcomes[y]))
        if k==1:
            assert bins[2:]==[0,0]
            write(root+'_single.csv',detail)
        out.append(dict(faults=k,**dict(zip(outcomes,bins))))
        assert sum(bins)==comb(n,k)
    write(root+'_counts.csv',out)
    probabilities=[]
    for p in (4e-5,7e-5,.0000769941740067,1e-4):
        vals={name:1e6*sum(r[name]*p**k*(1-p)**(n-k) for k,r in enumerate(out)) for name in outcomes}
        probabilities.append(dict(p=p,**{k+'_ppm':v for k,v in vals.items()},unknown_3plus_ppm=1e6-sum(vals.values())))
    write(root+'_prob.csv',probabilities)
    print(out,probabilities[1])
if __name__=='__main__':
    build();verify_record();audit();build(True);audit(True)

