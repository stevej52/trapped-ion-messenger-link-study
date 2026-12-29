"""Diagnostic variants. Preserve all original draws and decisions, add counters after admission."""
from algebra import *
from contextlib import ExitStack
from gpu_cl import Job, devices
# 0 correct, 1 held, 2 wrong. Additional bits for sensitivity.
source=ref.OPENCL_REV2_KERNEL.replace("out_code[gid] = ok ? 0 : 2;", """
    uint flagged = n_pins==0 && popcount(obs_syn12)+obs_p13==2u;
    // The independently repeated bit is the lowest-index set bit in obs_syn12.
    uint which = obs_syn12 & (0u-obs_syn12);
    uint true_one = (syn12 & which)!=0;
    out_code[gid] = (ok?0u:2u) | (flagged<<2) | (true_one<<3) | (is_clean<<4)
                    | (popcount(flip_mask12)+flip13==2u?32u:0u);
""")
def make(H):
    LUT=np.array([[synd(i<<(6*j),H[:12]) for i in range(64)] for j in range(6)],dtype='u4')
    one=np.full(4096,4294967295,'u4')
    for j in range(6):one[LUT[j,1:]]=256*j+np.arange(1,64)
    assert np.sum(one!=4294967295)==378 and sx(H)==0
    return LUT,one
def result(name,c):
    n=c.sum()
    m=np.arange(256)
    ok=(m&3)==0
    wrong=(m&3)==2
    flagged=(m&4)>0
    expect_one=(m&8)>0
    clean2=(m&48)==48
    result=[]
    for tag,keep in [('as_proposed',np.ones(256)),('stop_low_weight',~flagged),
                     ('one_bit_fresh',np.where(flagged,np.where(expect_one,0.999,0.001),1.0))]:
        good=(c*ok*keep).sum()
        bad=(c*wrong*keep).sum()
        repeat=int(c[flagged].sum()) if tag=='one_bit_fresh' else 0
        result.append(dict(basis=name,action=tag,n=n,correct=good,held=n-good-bad,wrong=bad,
            wrong_clean_2_flips=(c*wrong*clean2*keep).sum(),wrong_per_million=1e6*bad/n,
            low_weight_flagged=c[flagged].sum(),low_weight_wrong=c[flagged&wrong].sum(),additional_20ms_slots=repeat,
            correct_per_hour=180000*good/(n+repeat),wrong_per_hour=180000*bad/(n+repeat)))
    return result
def run():
    refH=bits(ref.build_balanced_52link_basis()[1])
    R=list(r1words())
    info=[]
    rows=[]
    sides=[]
    route=[]
    for name,h in [('submitted',refH),('R1_signed',R)]:
        t,u=make(h)
        if name=='submitted':
            assert np.all(T==t) and np.all(sm==u)
            assert int(t[0,1]^t[1,1]^t[2,1])==int(t[0,7]^t[1,3])==574
        detail,A,S=assess(name,h)
        detail['even_clean_spoofs']=len(aliases(h))
        detail['stabilizers_shared_with_R1_including_identity']=len(span(h)&span(R))
        info.append(detail)
        route+=routes(name,A)
        if name=='submitted':assert ion_weight(A[-1])==18
        with ExitStack() as st:
            step=1<<19
            jobs=[]
            for dev in devices():
                j=st.enter_context(Job(dev,source,'sim_rev2_decoder'))
                jobs.append((j,j.buffer(t),j.buffer(u),j.buffer(np.empty(step,'u1'))))
            assert len(jobs)==2
            c=np.zeros((2,256),'i8')
            for start in range(0,1<<26,step*2):
                for d,(j,l,q,o) in enumerate(jobs):j.run(step,start+d*step,step,0,l,q,o)
                for d,(j,l,q,o) in enumerate(jobs):
                    v=j.read(o,np.empty(step,'u1'))
                    if start==0 and d==0:
                        rows+=result(name,np.bincount(v[:N],minlength=256))
                    c[d]+=np.bincount(v,minlength=256)
            for d,(j,*_) in enumerate(jobs):
                sides.append(dict(device=j.device.name,basis=name,records=c[d].sum()))
            ext=result(name,c.sum(axis=0))
            if name=='submitted':
                assert ext[0]['correct']==65957227 and ext[0]['wrong']==2211
            rows+=ext
            print(*ext,sep='\n')
    write('variants.csv',rows)
    write('devices_extra.csv',sides)
    write('algebra.csv',info)
    write('observables.csv',route)
if __name__=='__main__':run()

