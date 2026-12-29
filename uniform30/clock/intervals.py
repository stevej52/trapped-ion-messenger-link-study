"""Physical interval and readout accounting in microseconds. Python stdlib."""
from frames import *
from protect import batches
from math import pi,exp
def check(flavor,links,g,skew,near=25,emit=False):
    # In a single batch skew every odd-index edge by the same amount in every wave.
    # The half-open exclusion window is the last near us outbound, contact, and first near us inbound.
    occ=35+55+200+g+200+175
    occupancy=[0]*6
    intervals=[[] for w in range(6)]
    t=2870
    events=[]
    barriers=[]
    assignments={}
    impossible=0
    rows=plan if flavor=='original' else batches
    for b,rset in enumerate(rows,1):
        batch=[l for l in links if int(l['batch'])==b]
        head=min(int(l['wave']) for l in batch)
        settle=[]
        contacts=[[] for _ in range(6)]
        for l in batch:
            e=int(l['edge'])
            assert int(l['check']) in rset
            wave=int(l['wave'])
            start=t+(wave-head)*occ+(e%2)*skew
            assert start>=occupancy[e]
            occupancy[e]=start+occ
            settle.append(start+occ)
            a=start+35+55+200
            for side in ['left','right']:
                w=int(l[side+'_well']);h=int(l[side+'_helper'])
                contacts[w].append((side,h))
                assert int(l['check'])==assignments.setdefault((b,w,h),int(l['check']))
                intervals[w].append((a,a+g))
                events.append(dict(batch=b,wave=wave,edge=e,check=l['check'],well=w,helper=h,
                    bell_start=start,split_start=start+35,travel_start=start+90,
                    near_start=a-near,gate_start=a,gate_end=a+g,near_end=a+g+near,
                    read_start=a+g+200,pair_free=start+occ))
        for w,seq in enumerate(contacts):
            # Upper bound with one helper locked at either end throughout a batch.
            max_native=max(seq.count(('left',h1))+seq.count(('right',h2)) for h1,h2 in permutations(range(1,6),2))
            impossible+=len(seq)-max_native
        t=max(settle)
        for i in rset:
            barriers.append(dict(batch=b,check=i,first_contact_start=t,contact_end=t+140))
            t+=140
        for bar in barriers:
            if bar['batch']==b:
                bar.update(helper_read_start=t,helper_read_end=t+175)
        t+=175
    t+=7736
    assert t==12951+(10+(flavor=='extended'))*occ+3*skew and len(assignments)==65
    def collision(d):
        return sum(max(a,c)-d<min(b,e)+d for seq in intervals for (a,b),(c,e) in combinations(seq,2))
    if emit:
        write(flavor+'_events.csv',events)
        write(flavor+'_barriers.csv',barriers)
    return dict(variant=flavor,gate_us=g,skew_us=skew,near_per_side_us=near,
        gate_conflicts=collision(0),near_conflicts=collision(near),cycle_us=t,margin_us=22000-t,
        spare_35us_slots=max(0,(22000-t)//35),wells_max_contacts=max(map(len,intervals)),events=len(events),
        incompatible_with_fixed_end_helpers=impossible)
def run():
    rows=[]
    # Last part of a hypothetical quintic 0 -> 336 um approach inside the static x=300 contour.
    lo,hi=0,1
    for _ in range(60):
        u=(lo+hi)/2
        if 336*u**3*(10-15*u+6*u**2)<300:lo=u
        else:hi=u
    near=200*(1-hi)
    print('quintic inside fixed 60 um contour',near)
    ceil=int(near)+1
    for tag,file in [('original','links.csv'),('protected','protected_links.csv'),('extended','extended_links.csv')]:
        links=read(file)
        for g,skew,h in [(80,100,25),(80,130,25),(80,80+2*ceil,ceil),(80,206,63),(80,218,69),(80,480,200),(150,170,25),(150,200,25),(150,150+2*ceil,ceil)]:
            rec=check(tag,links,g,skew,h,emit=(g,skew)==(80,130))
            rows.append(rec)
            if g==80 and skew<=130:print(rec)
    write('intervals.csv',rows)
    # Conservative extra 35 us Bell preparation retained per busy edge use before each split.
    rec=[]
    for g,hold in [(80,840),(150,1350)]:
        for prep in (0,35):
            cycle=2870+10*(prep+55+400+g+175)+hold+2345+7736
            rec.append(dict(gate_us=g,bell_prep_us=prep,claimed_hold_total_us=hold,total_us=cycle,
                            margin_22ms=22000-cycle,whole_extra_35us_slots=max(0,(22000-cycle)//35)))
    write('ledger.csv',rec)
    # Single-mode, illustrative heating from one-sided PSD, no spatial correlations.
    n=1.602176634e-19**2*2e-14/(4*39.9626*1.6605390666e-27*1.054571817e-34*2*pi*1e6)
    rate=n*(50/30)**4
    hot=[]
    for k in (18,20,21,22):
        for model in ('flat','1_over_f'):
            alpha=1 if model=='flat' else 2
            for ramps in (0,25):
                # Average rate during linear frequency ramps between 1.00 and 0.38 MHz.
                f=.38
                from math import log
                factor=(log(1/f)/(1-f) if alpha==1 else 1/f)
                budget=rate*(22000-k*(80+2*ramps)+k*80/f**alpha+k*2*ramps*factor)*1e-6
                hot.append(dict(gates=k,PSD=model,ramp_us=ramps,n50_per_s=n,n30_per_s=rate,
                            fixed_MHz_fraction=1-k*(80+2*ramps)/22000,added_n=budget))
    write('heating.csv',hot)
    ps=[]
    for p in (4e-5,7e-5,7.69e-5,(1-.998**(1/13))/2,9e-5,.0001):
        ps.append(dict(p_ion=p,flip_xor13=(1-(1-2*p)**13)/2,flip_xor5=(1-(1-2*p)**5)/2,
              wrong_edge_sign=2*p*(1-p),any_flip_169=1-(1-p)**169,decay_given_dark=1-exp(-.000145/1.17)))
    write('readout.csv',ps)
if __name__=='__main__':run()

