"""A static 28-calcium-ion test over one symmetric approach, with fixed radial coordinates."""
from corridor import *
K=1.602176634e-19/(4*pi*8.8541878128e-12)*1e12  # acceleration field times distance^2 in microns
def coulomb(x):
    r=x[...,None]-x[...,None,:]
    d=abs(r)
    diag=np.arange(r.shape[-1])
    d[...,diag,diag]=np.inf
    field=K*(r*(1/d**3-(d*d+1e4)**-1.5)).sum(axis=-1)
    d[...,diag,diag]=1.
    k=K*(2/d**3+(1e4-2*d*d)*(d*d+1e4)**-2.5)
    k[...,diag,diag]=0
    k[...,diag,diag]=-k.sum(axis=-1)
    return field,-k
def chain():
    x=np.arange(-6,7)*2.6
    for i in range(15):
        charge,k=coulomb(x)
        x+=np.linalg.solve(k+np.eye(13)*req,charge-req*x)
    assert max(abs(coulomb(x)[0]-req*x))<1e-7
    return x
def evaluate(file,kind,dx=.05):
    wave=np.loadtxt(O/file,delimiter=',',skiprows=1)
    n=(wave.shape[1]-2)//2
    v=wave[:,2:n+2]
    t,s=wave[:,:2].T
    base=layout(3 if kind=="stand_off" else 2)
    pads=[[p] for p in base]
    if kind in ('wings','stand_off'):
        pads+=[[(i,j,a,b) for a,b in (bands[0],bands[2])] for i,j,y,z in base]
    u=np.arange(0,430,dx)
    matrix=drives(u,pads)[...,5:]
    # cubic interpolation for off-grid electric fields and exact derivative of the interpolant
    def value(x,rows):
        f=abs(x)/dx
        i=f.astype(int)
        assert i.min()>=1 and i.max()<=len(u)-3
        b=(f-i)[...,None]
        def sample(j):return np.einsum('ijkl,il->ijk',matrix[i+j],v[rows])
        m,a,c,d=[sample(j) for j in [-1,0,1,2]]
        k1=(c-m)/2;k2=m-2.5*a+2*c-d/2;k3=(d-m)/2+1.5*(a-c)
        e=a+b*(k1+b*(k2+b*k3))
        return np.sign(x)*e[...,0],e[...,1],-((k1+b*(2*k2+3*b*k3))/dx)[...,0]
    x0=chain()
    def command(ii):
        plus=np.concatenate((s[ii,None],np.repeat((375+x0)[None,:],len(ii),0)),axis=1)
        return np.c_[-plus[:,::-1],plus]
    def solve(x,ii):
        z=np.arange(28)
        for step in range(50):
            fx,ez,a=value(x,ii)
            F,J=coulomb(x)
            J[:,z,z]+=a
            r=fx+F
            ampl=abs(r).max(axis=1)
            if ampl.max()<1e-7:break
            dq=np.linalg.solve(J,r[...,None])[...,0]
            # damp moves to avoid chain crossings or large offsets
            alpha=np.maximum(1,np.maximum(abs(dq).max(axis=1),(-2*np.diff(dq,axis=1)/np.diff(x,axis=1)).max(axis=1)))
            x+=dq/alpha[:,None]
        return x,ez,np.linalg.eigvalsh(J)[:,0]/req,ampl
    allrows=[]
    for i in range(0,len(s),100):
        idx=np.arange(i,min(i+100,len(s)))
        expected=command(idx)
        x,ez,L,r=solve(expected.copy(),idx)
        for j,a in enumerate(idx):
            good=L[j]>0 and r[j]<1.e-6 and min(np.diff(x[j]))>0
            rec=dict(t_us=t[a],s_um=s[a],pass_axial=int(good),force_resid_Vm=r[j],low_lambda_MHz2=L[j],
            lowest_MHz=np.sqrt(L[j]) if good else '',max_core_shift_um=max(abs(x[j,15:]-expected[j,15:])) if good else '',
            max_Ez_external_Vm=max(abs(ez[j,15:])) if good else '',messenger_to_nearest_um=x[j,15]-x[j,14] if good else '',
            messenger_shift_um=x[j,14]-s[a] if good else '')
            allrows.append(rec)
    ok=[d for d in allrows if d['pass_axial']]
    print(kind,dx,len(ok),'of',len(s))
    print('max drift/Ez, min freq, min gap',max(d['max_core_shift_um'] for d in ok),max(d['max_Ez_external_Vm'] for d in ok),min(d['lowest_MHz'] for d in ok),min(d['messenger_to_nearest_um'] for d in ok))
    print('first inconclusive',next((x['s_um'] for x in allrows if not x['pass_axial']),None))
    return allrows
def run():
    for f,k in [('rail_wave.csv','center'),('wide_wave.csv','wings')]:
        a=evaluate(f,k)
        b=evaluate(f,k,.025)
        for d,g in zip(a,b):
            assert d['pass_axial']==g['pass_axial']
            if d['pass_axial']:
                for c in ('max_core_shift_um','lowest_MHz','messenger_to_nearest_um'):assert abs(d[c]-g[c])<.0001
        save('loaded_28_'+k+'.csv',b)
if __name__=='__main__':run()
