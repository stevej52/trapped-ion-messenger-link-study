from diag import *
def optimize(x,f,guard,vert,reg,ix):
    E=-repulse(np.r_[-x[::-1],x])[0][14:]
    a,b,c=curves(x,guard=guard)
    A=np.vstack((a[ix],c[0],np.mean(c[1:],axis=0)))
    y=np.r_[E[ix],k1*f*f,k1*f*f]
    L=np.vstack((a,vert*b,reg*np.eye(a.shape[-1])))
    t=np.r_[E,np.zeros(len(x)+a.shape[-1])]
    P=np.linalg.inv(np.linalg.cholesky(L.T@L)).T
    v0=P@(P.T@(L.T@t))
    v=v0+(P@np.linalg.pinv(A@P))@(y-A@v0)
    assert max(abs(A@v-y))<1.e-5
    return v,max(abs(a@v-E)),max(abs(b@v))
def run():
    f=.38
    x,s=goal(f)
    rows=[]
    for guard in [False,True]:
        cases=[]
        for vert in [.001,.01,.1,.3,1.,2.,4.,8.,16.]:
            for reg in [.01,.3,1.,2.,4.,8.,16.,32.,64.,128.]:
                for ix in [[0,1],[0,1,7],[0,1,7,13],[0,1,4,7,10,13]]:
                    v,res,z=optimize(x,f,guard,vert,reg,ix)
                    if max(abs(v))<=3.0:cases.append((res+.1*z,res,z,max(abs(v)),vert,reg,ix,v))
        for score,res,z,peak,vert,reg,ix,v in sorted(cases,key=lambda q:q[0])[:8]:
            info=loaded(v,s,f,guard)
            row=dict(guard=guard,peak=peak,res=res,ez=z,vert=vert,reg=reg,n=len(ix),**info,drives=' '.join(f'{u:.12g}' for u in v))
            print(guard,np.round([peak,res,z,vert,reg,len(ix)],4),info.get('gap_um',''),info.get('f1_kHz',''),info.get('f2_kHz',''))
            rows.append(row)
    save('alt.csv',rows)
if __name__=='__main__':run()

