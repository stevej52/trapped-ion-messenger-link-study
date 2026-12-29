from near import *
def run():
    rows=[];prm=[]
    for gap in [19.,20.,22.]:
        m,row=trial(gap)
        for t in [80,100,120]:
            sub=for_pair(m,1)
            p,_=plan(sub,t,32,step=2.,lo=140.,hi=650.)
            p,z=plan(sub,t,32,step=.1,lo=p['mu']-4.,hi=p['mu']+4.)
            dat=calc(m,p,1)
            assert abs(dat['cost_check']/z-1)<1.e-4
            name='close'+str(len(rows))
            prm.append(dict(**record(name,p),gap=gap,drive_ratio=p['ratio']))
            d=dict(id=name,T=t,mu=p['mu'],cost=z,**row,**dat)
            rows.append(d)
            print(name,t,gap,p['mu'],*[round(dat[u],8) for u in ('omega_m','omega_h','one_ideal','one_white','one_pink','white_fraction')],flush=True)
            save('close.csv',rows);save('close_pulses.csv',prm)
if __name__=='__main__':run()
