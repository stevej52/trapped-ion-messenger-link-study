"""Exact Pauli-frame channel of two helpers and two messengers.
Classical flip refers to the ideal pre-contact ZZ branch. 24 remaining sites optional."""
from transport import *
def verify():
    # Matrix on helper subspace conditioned on both Z read bits
    for r in range(4):
        op=np.zeros((4,4))
        for i in range(4):
            for bell in (0,3):
                if (bell^i)==r:op[i,i]+=1/np.sqrt(2)
        P=np.diag([float(j.bit_count()%2==r.bit_count()%2) for j in range(4)])
        np.testing.assert_allclose(op,P/np.sqrt(2))
def calc(bell,outward,contact,ret,read,spec):
    # Low two bits helper Xs, next two Zs, highest bit reported parity inversion.
    d=np.zeros(32);d[0]=1
    def apply(p,changes):
        nonlocal d
        d=(1-p)*d+p/len(changes)*sum(d[np.arange(32)^w] for w in changes)
    def messenger(i,e,before):
        return ((e&1)*16)^(((e>>1)<<(i+2)) if before else 0)
    def helper(i,e):
        return ((e&1)<<i)^((e>>1)<<(i+2))
    # 0,I;1,X;2,Z;3,Y. CNOT propagates target Z to control. X on target flips measurement.
    apply(bell,[messenger(0,m&3,1)^messenger(1,m>>2,1) for m in range(1,16)])
    for i in (0,1):
        apply(outward,[messenger(i,e,1) for e in range(1,4)])
        apply(contact,[helper(i,m&3)^messenger(i,m>>2,0) for m in range(1,16)])
        apply(ret,[messenger(i,e,0) for e in range(1,4)])
        apply(read,[16])
    assert abs(d.sum()-1)<1.e-12
    good=d[0]+d[12] # ZZ acts only by a branch phase within each parity sector
    return dict(bell=bell,outbound_per_ion=outward,per_CNOT=contact,return_per_ion=ret,read_per_ion=read,
          idle_spectator_per_ion=spec,raw_parity_error=d[16:].sum(),ideal_instrument_weight=good,
          reported_disagrees_with_final_sector=sum(p for k,p in enumerate(d) if ((k&3).bit_count()+int(k>=16))%2),
          at_least_one_idle_hit=1-(1-spec)**24,ideal_weight_no_idle_hit=good*(1-spec)**24)
def run():
    verify()
    rows=[]
    for r in [0.,.0001,.0005,.001,.0017,.003,.01]:
        rows.append(dict(test='flat_per_event',**calc(r,r,r,r,r,0)))
    for r in [0.,1.e-6,1.e-5,1.e-4]:
        rows.append(dict(test='illustration',**calc(.0017,.0001,.0017,.0001,.001,r)))
    rows.append(dict(test='reads_only',**calc(0,0,0,0,.001,0)))
    assert abs(rows[-1]['raw_parity_error']-.001998)<1.e-12
    print(rows[3],rows[-3],rows[-1])
    save('parity_channel.csv',rows)
if __name__=='__main__':run()
