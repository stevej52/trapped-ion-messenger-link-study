from static import *
def goal(f=.38,gap=24.):
    def fgap(s):
        c=np.r_[s,np.full(13,375.)]
        return harmonic(np.r_[-c[::-1],c],f)[0][14:]
    lo,hi=200.,360.
    for _ in range(38):
        mid=(lo+hi)/2
        x=fgap(mid)
        if x[1]-x[0]>gap:lo=mid
        else:hi=mid
    return x,mid
def run():
    rows=[]
    for f in (.38,1.):
        y,s=goal(f)
        print('goal',f,s,y[0],y[1],y[-1])
        for frame in ['fixed15','soft24']:
            if frame=='fixed15':
                xiso,_=harmonic(np.full(13,0.),1.)
                x=np.r_[336.,375.+15*xiso/xiso[-1]]
            else:x=y
            E=-repulse(np.r_[-x[::-1],x])[0][14:]
            for guard in [True,False]:
                a,b,c=curves(x,guard=guard)
                for n,ix in enumerate([[0,1,7,13],[0,1,4,7,10,13],[0,1,3,5,7,9,11,13]]):
                    for ztrim in [False,True]:
                        for curv in ('none','m','both'):
                            A=a[ix];B=E[ix]
                            if ztrim:
                                A=np.vstack((A,b[ix]));B=np.r_[B,np.zeros(len(ix))]
                            if curv!='none':
                                A=np.vstack((A,c[0]));B=np.r_[B,k1*f**2]
                            if curv=='both':
                                A=np.vstack((A,c[7]));B=np.r_[B,k1*f**2]
                            v,lb,co=dual(A,B)
                            r=dict(frame=frame,f=f,m_x=x[0],h1_x=x[1],h13_x=x[-1],n=len(ix),free_guard=guard,vert=ztrim,curv=curv,peak_lb=lb,peak_l2=max(abs(v)),cond=co)
                            rows.append(r)
                            if (f==.38 and guard and co<1.e8):print(frame,n,ztrim,curv,round(lb,3),round(co,1))
    save('constrained.csv',rows)
if __name__=='__main__':run()
