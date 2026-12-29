from near import *
def run():
    m,_=trial(20)
    rate=e**2*2.e-14*(50/30)**4/(4*mass*HBAR*2*pi*m[1]*1000)
    data=[]
    with (R/'position_pulses.csv').open() as g:
        for r in csv.DictReader(g):
            k=int(r['helper'])
            p=dict(T=float(r['T_us']),N=int(r['bins']),mu=float(r['beat_kHz']),omega=float(r['peak_kHz']),weights=np.fromstring(r['weights'],sep=' '),sign=float(r['sign']),real=True)
            w=scale_m(m,k,float(r['drive_ratio']))
            J=paths(w,p,3200)
            rec=dict(k=k)
            for color,density in [('flat',rate),('inverse',rate*1000/m[1])]:
                for gain in [1.,1.005]:
                    def loss(scale):
                        return channel(w,dict(p,omega=p['omega']*gain),J*gain**2,[14,14+k],density*scale)[0]
                    l,h=0.,2.
                    for i in range(42):
                        q=(l+h)/2
                        if loss(q)<.0004:l=q
                        else:h=q
                    label=color+('_plus' if gain>1 else '')
                    rec[label]=l
                    rec[label+'_half']=loss(.5)
                    rec[label+'_quarter']=loss(.25)
            data.append(rec)
    save('noise.csv',data)
    best=[]
    for label in ['flat','inverse','flat_plus','inverse_plus']:
        score,choice=max((min(min(data[k-1][label],data[13-k][label]) for k in g),g) for g in itertools.combinations(range(1,14),5))
        best.append(dict(spectrum=label,both_ends_max_fraction=score,possible_helper_indices=str(choice),all_positions_limit=min(d[label] for d in data),
            worst_half=max(d[label+'_half'] for d in data),worst_quarter=max(d[label+'_quarter'] for d in data)))
        print(best[-1])
    save('noise_bounds.csv',best)
    sys.path.insert(0,str(D/'clock'))
    from intervals import check,read
    timings=[]
    for label in ['protected','extended']:
        for per in [0,15]:
            for flex in [0,5]:
                z=check(label,read(label+'_links.csv'),80,160+flex,40)
                waves=11 if label=='extended' else 10
                assert not z['near_conflicts']
                charged=z['cycle_us']+per*2*waves
                timings.append(dict(**z,added_time_per_leg_us=per,extra_buffer=flex,charged_us=charged,remaining_us=22000-charged))
    save('clock40.csv',timings)
if __name__=='__main__':run()
