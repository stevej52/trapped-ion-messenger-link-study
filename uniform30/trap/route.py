from best import *
from dwell3D import linear,test
def calc(n=250):
    t=np.linspace(0.,25.,n+1)
    r=t/25.;y=10*r**3-15*r**4+6*r**5
    fs=1.-.62*y
    centers=300.+26.48242255731*y
    V=[];vals=[]
    for time,f,s in zip(t,fs,centers):
        u=np.r_[s,np.full(13,375.)]
        c=np.r_[-u[::-1],u]
        x=harmonic(c,f)[0]
        v,res,z=optimize(x[14:],f,False,.3,1.,[0,1])
        def F(x):
            a,b,c=curves(x)
            return a@v,c@v
        X,J,R=axial(x,F)
        lam=np.linalg.eigvalsh(J/k1)
        assert R<1.e-6 and min(lam)>0
        V.append(v)
        vals.append(dict(t_us=time,f_target=f,s=s,x_m=X[14],x_h1=X[15],gap=X[15]-X[14],lowest_MHz=np.sqrt(min(lam)),max_voltage=max(abs(v)),max_Ez=max(abs(fe(X)[1]@v))))
    return np.array(V),vals
def run():
    v,rows=calc()
    u=v+5.01*np.gradient(v,.1,axis=0,edge_order=2)
    w=v-5.01*np.gradient(v,.1,axis=0,edge_order=2)
    for row,vin,vout in zip(rows,u,w):row.update(approach_cmd=max(abs(vin)),return_cmd=max(abs(vout)))
    save('static_path.csv',rows)
    print('max V, approach, return, max vertical, gap START/END',abs(v).max(),abs(u).max(),abs(w).max(),max(r['max_Ez'] for r in rows),rows[0],rows[-1])
    np.savez(D/'static_path.npz',V=v,cmd=u,ret=w)
    R=[]
    for i in range(0,len(rows),25):
        info=rows[i];f=info['f_target'];s=info['s']
        G=np.r_[s,np.full(13,375.)]
        x=harmonic(np.r_[-G[::-1],G],f)[0]
        def F(x):
            a,b,c=curves(x)
            return a@v[i],c@v[i]
        X,J,r=axial(x,F)
        C,bias=linear(X,v[i])
        for voltage in (15.3834858,16.,17.,48.):
            z=test(C,bias,voltage,256)
            R.append(dict(t_us=info['t_us'],**z))
    for V0 in (15.3834858,16.,17.,48.):
        q=[q for q in R if q['V_peak']==V0]
        print(V0,sum(r['stable'] for r in q),min((r['lowest_radial_MHz'] for r in q if r['stable']),default=''))
    save('path3D.csv',R)
if __name__=='__main__':run()
