from hot import *
def run():
    m=load()
    rows=[];prm=[]
    for n,T in [(8,80),(16,80),(32,80),(32,60),(32,100),(32,120)]:
        sub=for_pair(m,1)
        p,_=plan(sub,T,n,step=2.,lo=40.,hi=1550.)
        p,z=plan(sub,T,n,step=.1,lo=p['mu']-4.,hi=p['mu']+4.)
        dat=calc(m,p,1)
        assert abs(dat['cost_check']/z-1)<1.e-4
        name='wide'+str(len(rows))
        prm.append(dict(**record(name,p),drive_ratio=p['ratio']))
        d=dict(id=name,T=T,N=n,mu=p['mu'],cost=z,**dat)
        rows.append(d)
        print(name,T,n,p['mu'],*[round(dat[u],8) for u in ('omega_m','omega_h','one_ideal','one_white','one_pink','white_fraction')],flush=True)
        save('wide.csv',rows);save('wide_pulses.csv',prm)
if __name__=='__main__':run()
