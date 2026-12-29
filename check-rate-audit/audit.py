"""Re-evaluate the old 13-bit signed R1 hypothetical channel, not the 185-read circuit.
Python 3.12 with NumPy 2.3+. Run with -B. Add --gpu for Windows OpenCL.
"""
from pathlib import Path
import numpy as np, csv, sys, json
from contextlib import ExitStack
D=Path(__file__).resolve().parent
A=D/'inputs'
def read(path):
    with path.open(encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def save(name,records):
    with (D/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(records)
bar=json.loads((A/'distance.json').read_text(encoding='utf-8-sig'))
bars=bar['Xbars']+bar['Zbars']
rows=read(A/'checks.csv')
def anticommutes(a,b):return sum(i!=j and i!='I' and j!='I' for i,j in zip(a,b))%2
L=np.zeros((6,64),dtype='uint32')
single=np.full(4096,4294967295,'uint32')
for k in range(6):
    for v in range(1,64):
        obs=sum((sum(anticommutes(b,r['well'+str(k)]) for i,b in enumerate(bars) if (v>>i)&1)%2)<<j for j,r in enumerate(rows))
        assert obs.bit_count()%2==0
        L[k,v]=obs&4095
        assert single[obs&4095]==4294967295 and obs&4095
        single[obs&4095]=256*k+v
assert len(rows)==13 and np.sum(single<4294967295)==378
edge=float(next(r for r in read(A/'parity_channel.csv') if r['test']=='illustration')['raw_parity_error'])
p4any=1-(1-edge)**4
p4xor=(1-(1-2*edge)**4)/2
def gpu():
    sys.path.insert(0,str(A))
    import submitted as ref
    from gpu_cl import devices, Job
    devs=devices()
    assert len(devs)==2
    source=ref.OPENCL_REV2_KERNEL
    assert source.count('0.001f')==2 and source.count('out_code[gid] = ok ? 0 : 2;')==1
    source=source.replace('out_code[gid] = ok ? 0 : 2;', 'out_code[gid] = (n_pins==0 && popcount(obs_syn12)+obs_p13==2u) ? 1 : (ok ? 0 : 2);')
    summaries=[]
    N=1<<26
    B=1<<19
    for prob in [.001,.02,p4any]:
        code=source.replace('0.001f',f'{prob:.12f}f')
        with ExitStack() as ctx:
            jobs=[]
            for dev in devs:
                job=ctx.enter_context(Job(dev,code,'sim_rev2_decoder'))
                jobs.append((job,job.buffer(L),job.buffer(single),job.buffer(np.empty(B,'u1'))))
            counts=np.zeros((2,3),dtype='int64')
            for off in range(0,N,2*B):
                for d,(job,l,s,o) in enumerate(jobs):job.run(B,off+d*B,B,0,l,s,o)
                for d,(job,l,s,o) in enumerate(jobs):
                    counts[d]+=np.bincount(job.read(o,np.empty(B,'u1')),minlength=3)
            for name,(g,h,w) in zip([dev.name for dev in devs]+['combined'],list(counts)+[counts.sum(axis=0)]):
                n=g+h+w
                summaries.append(dict(per_check=prob,device=name,attempts=n,correct=g,held=h,wrong=w,correct_pct=g*100/n,held_pct=100*h/n,wrong_ppm=1e6*w/n,wrong_per_million_releases=1e6*w/(g+w)))
                print(summaries[-1])
            assert n==N
            if prob==.001:assert (g,h,w)==(65887117,1221671,76)
    save('gpu_replay.csv',summaries)

# Full probability sum under the ideal independent distribution specified by
# the archived random-draw generator. This has no sampling error. The finite
# XorShift stream is a separate experiment. Acceptance depends on the 12
# syndrome bits and the redundant thirteenth parity bit.
def coefficients():
    x=np.arange(4096)
    weights=np.bitwise_count(x)
    weights=weights+(weights%2)   # the unique parity-preserving 13th flip
    g=.012      # background probability per well
    t=.68       # trusted pin given a fault
    b=.15*.08   # one penetrating burst, overwrites and pins its target
    a=1-g
    no_pin=(a,g*(1-t))
    quiet=(a*(1-.015),g*(1-t)*(1-.75))
    def combine(indices,mass):
        clean,err=mass
        v=np.zeros(4096)
        v[0]=1
        for j in indices:
            # Nonzero errors have uniform labels 1..63
            v=clean*v+(err/63)*v[x[:,None]^L[j,1:]].sum(axis=1)
        assert abs(v.sum()-(clean+err)**len(indices))<1e-12
        return v
    def shifted_sum(dist,indices):
        return dist[x[:,None]^indices].sum(axis=1)
    # Zero observed syndrome is released only with no pin. Soft warnings do
    # not veto that branch. Only a truly fault-free release scores correct.
    z=(1-b)*combine(range(6),no_pin)
    correct=(1-b)*a**6
    z[0]-=correct
    unpinned=np.zeros(4096)
    pinned=np.zeros(4096)
    for k in range(6):
        others=[i for i in range(6) if i!=k]
        S=L[k,1:]
        # With one pin at the inferred well other warnings are ignored.
        pk=((1-b)*g*t+b/6)/63
        d=pk*shifted_sum(combine(others,no_pin),S)
        pinned+=shifted_sum(d,S)
        good=pk*63*a**5
        correct+=good
        pinned[0]-=good
        # Without any pins, discard weight-two observations and require
        # no soft warnings outside the inferred well.
        E=S[weights[S]>2]
        q=combine(others,quiet)
        distrib=(1-b)*(no_pin[0]*q+no_pin[1]/63*shifted_sum(q,S))
        unpinned+=shifted_sum(distrib,E)
        good=(1-b)*len(E)*no_pin[1]/63*quiet[0]**5
        correct+=good
        unpinned[0]-=good
    assert min(z.min(),pinned.min(),unpinned.min())>=-1e-13
    # Each entry is the probability of a wrong release GIVEN a specified
    # pattern of read flips. Odd-weight masks always hold.
    err=z+pinned+unpinned
    assert np.max(err)<1 and err[0]+correct<=1
    coef=np.bincount(weights,weights=err,minlength=14)
    return correct,coef
def stats(p,correct,coef):
    components=[v*p**w*(1-p)**(13-w) for w,v in enumerate(coef)]
    wrong=sum(components)
    good=correct*(1-p)**13
    return dict(per_check=p,correct_pct=100*good,held_pct=100*(1-good-wrong),
        wrong_ppm=1e6*wrong,wrong_per_million_releases=1e6*wrong/(good+wrong),
        ppm_zero_flips=1e6*components[0],ppm_two_flips=1e6*components[2],
        ppm_four_flips=1e6*components[4],ppm_six_or_more=1e6*sum(components[6:]))
if __name__=='__main__':
    c,f=coefficients()
    print('Raw per-edge parity',edge,'four any',p4any,'four XOR',p4xor)
    points=sorted([0,.0001,.001,.002,.005,.01,.015,p4xor,p4any,.02,.021,.025,.03])
    out=[stats(p,c,f) for p in points]
    save('cpu_expectation.csv',out)
    for r in out:
        if r['per_check'] in (.001,.02,p4any):print(r)
    if '--gpu' in sys.argv:gpu()
    if (D/'gpu_replay.csv').exists():
        for r in read(D/'gpu_replay.csv'):
            if r['device']!='combined':continue
            expect=stats(float(r['per_check']),c,f)
            for label,factor in [('correct_pct',100),('held_pct',100),('wrong_ppm',1e6)]:
                rate=expect[label]/factor
                # Diagnostic tolerance only. The archived generator is deterministic.
                assert abs(rate-float(r[label])/factor)<6*(rate*(1-rate)/int(r['attempts']))**.5
        print('Archived GPU totals are consistent with the independent CPU probability sum.')

