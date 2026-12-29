from alt import *
def build(gap=24.,step=.001,verbose=False):
    f=.38
    x,s=goal(f,gap)
    v,res,z=optimize(x,f,False,.3,1.,[0,1])
    def F(x):
        a,b,c=curves(x,h=step)
        return a@v,c@v
    X,J,r=axial(np.r_[-x[::-1],x],F)
    assert r<1.e-6
    lam,Q=np.linalg.eigh(J/k1)
    assert min(lam)>0 and max(abs(v))<3
    freq=1.e6*np.sqrt(lam)
    short=J[14:,14:]/k1
    la,q=np.linalg.eigh(short)
    fh=1.e6*np.sqrt(la)
    if verbose:
        print('requested,center',gap,s,'actual',X[15]-X[14],'x',X[14:],'peak',max(abs(v)),'max vertical Ez',max(abs(fe(X)[1]@v)))
        print('spectrum Hz',fh,'products',q[0,:]*q[1,:])
        print('full',freq)
        print('curvature MHz2',F(X)[1][14:]/k1)
    return dict(x_um=X,drives_V=v,H_MHz2=J/k1,f_hz=freq,U=Q,f14_hz=fh,U14=q,target_x_um=x)
def run():
    g=24.
    for _ in range(6):
        data=build(g)
        g+=24.-(data['x_um'][15]-data['x_um'][14])
    data=build(g,verbose=True)
    compare=build(g,.002)
    assert abs(data['x_um'][15]-data['x_um'][14]-24.)<1.e-6
    np.testing.assert_allclose(compare['f_hz'],data['f_hz'],atol=1.)
    np.savez(D/'best.npz',**data)
    save('best_positions.csv',[dict(i=i,x_um=x) for i,x in enumerate(data['x_um'])])
    save('best_modes14.csv',[dict(k=k,freq_hz=f,**{'u'+str(j):x for j,x in enumerate(data['U14'][:,k])}) for k,f in enumerate(data['f14_hz'])])
    save('best_volts.csv',[dict(slice=i,start_um=l,stop_um=r,C_V=data['drives_V'][abs(i-11)],W_V=data['drives_V'][12+abs(i-11)]) for i,(l,r) in enumerate(rects)])
if __name__=='__main__':run()

