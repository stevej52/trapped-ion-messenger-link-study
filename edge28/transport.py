"""Simultaneous symmetric trap-center feasibility. Prescribed single-particle potential, not trap trajectories."""
from plane import *
import csv
O=D/'results'
def save(name,r):
    with (O/name).open("w",newline="") as f:
        w=csv.DictWriter(f,list(r[0])); w.writeheader();w.writerows(r)
req=39.9626*1.66053906660e-27*(2*np.pi*1e6)**2/1.602176634e-19/1e6
def drives(x,extra=()):
    c=[field(u,x-375,50)+field(v,x+375,50) for u,v in [(A,B),(B,A),(G,G)]]
    c+=[field(A,x,50)+field(B,x,50),field(G,x,50)]
    for up in extra:
        c.append(field(up,x,50)+field([(-r,-l,y,z) for l,r,y,z in up],x,50))
    return np.stack(c,axis=-1)[...,[0,2],:]
def M(x,extra=(),h=.001):
    return np.concatenate([drives(x,extra),((drives(x-h,extra)-drives(x+h,extra))/(2*h))[...,:1,:]],axis=-2)
def run():
    S=np.unique(np.r_[np.arange(35.,341.,1),187.5,93.75,281.25])
    target=np.array([0.,0.,req,0.,0.,req])
    base=M(375.)
    coef=np.concatenate([np.broadcast_to(base,(len(S),3,5)),M(S)[:,:2,:]],axis=1)
    V=np.linalg.solve(coef,np.tile(target[:5],(len(S),1))[...,None])[:,:,0]
    ratio=(M(S)[:,2,:]*V).sum(axis=1)/req
    np.testing.assert_allclose((M(S,h=.002)[:,2,:]*V).sum(axis=1)/req,ratio,rtol=1e-6,atol=2e-6)
    np.testing.assert_allclose((coef@V[...,None])[:,:,0],np.tile(target[:5],(len(S),1)),atol=1e-6)
    data=[dict(s_um=s,curvature_ratio=r,**dict(zip(('AR','BR','GR','ABmid','Gmid'),v)),peak_V=np.max(abs(v))) for s,v,r in zip(S,V,ratio)]
    save('transport.csv',data)
    print('baseline negative',sum(ratio<0),len(S),*[d for d in data if d['s_um'] in (155,187.5,270)],sep='\n')
    # Exploratory in-gap strips with at least 4 um axial spacing, mirror on both halves.
    variants={'one':[(151,224)],'two':[(151,185.5),(189.5,224)],'three':[(151,172),(176,199),(203,224)]}
    out=[]
    for tag,spans in variants.items():
        pads=[rectangles(i,j) for i,j in spans]
        J=M(S,pads)
        C=np.concatenate([np.broadcast_to(M(375.,pads),J.shape),J],axis=1)
        U=np.linalg.pinv(C,rcond=1e-13)@target
        residual=np.max(abs(C@U[...,None]-target[:,None]),axis=(1,2))
        assert residual.max()<1e-5
        # L2 optimum bounds the requested peak voltage from below /sqrt(d).
        peak=abs(U).max(axis=1)
        bound=np.linalg.norm(U,axis=1)/np.sqrt(U.shape[1])
        for s,v,r,p,l in zip(S,U,residual,peak,bound):
            out.append(dict(pad_groups_per_gap=tag,s_um=s,residual=r,peak_L2_solution_V=p,lower_bound_peak_V=l,drives=' '.join(f'{x:.10g}' for x in v)))
        print(tag,[(s,round(p,3),round(l,3)) for s,p,l in zip(S,peak,bound) if s in [35,75,100,140,155,187.5,230,270,300,340]])
    save('exploratory_segments.csv',out)
if __name__=='__main__':run()

