"""Exploratory split DC corridor. Simultaneous axial nulls, no loaded crystalline re-optimization."""
from transport import *
def cut(i,j,k):
    q=(j-i+4)/k
    return [(i+m*q,i+(m+1)*q-4,-20,20) for m in range(k)]
def layout(k):
    # Positive half, preserve guard ends, tabs and 4 um spacing. Other pads fixed at DC ground.
    sections=cut(2,68,k)+cut(72,132,k)+cut(136,147,1)
    gap=cut(151,224,2)
    return sections+gap+[(375-r,375-l,y,z) for l,r,y,z in sections[::-1]]+[(375+l,375+r,y,z) for l,r,y,z in sections]
def mm(x,pads,h=.001):
    return M(x,[[p] for p in pads],h)[...,5:]
def solution(s,pads,tau=5.01):
    J=mm(s,pads)
    C=np.concatenate([np.broadcast_to(mm(375.,pads),J.shape),J],axis=1)
    v=np.linalg.pinv(C,rcond=1.e-13)@np.array([0.,0.,req,0.,0.,req])
    check(v,s,pads)
    return v
def check(v,s,pads):
    assert np.max(abs(v@mm(375.,pads,h=.002).T-[0.,0.,req]))<.00001
    assert np.max(abs((mm(s,pads,h=.002)@v[...,None])[...,0]-[0.,0.,req]))<.00001
def run():
    result=[]
    trace=[]
    # Pure pre-emphasis of 5.01 us single pole, no amplitude clamp.
    t=np.linspace(0,200,2001)
    q=t/200
    s=35+(340-35)*(10*q**3-15*q**4+6*q**5)
    for k in (1,2,3,4):
        pads=layout(k)
        v=solution(s,pads)
        dv=np.gradient(v,t,axis=0,edge_order=2)
        u=v+5.01*dv
        print(k,len(pads),'volts, command, slew, location',abs(v).max(),abs(u).max(),abs(dv).max(),s[abs(v).max(axis=1).argmax()])
        result.append(dict(subdiv=k,mirrored_drives=len(pads),peak_pad_V=abs(v).max(),peak_preemphasis_V=abs(u).max(),peak_slew_V_per_us=abs(dv).max(),peak_at_s=s[abs(v).max(axis=1).argmax()]))
        if k==2:
            save('rails.csv',[dict(channel=i+1,x_min_um=l,x_max_um=r,y_min_um=y,y_max_um=z) for i,(l,r,y,z) in enumerate(pads)])
            np.savetxt(O/'rail_wave.csv',np.column_stack((t,s,v,u)),fmt='%.10g',delimiter=',',header=','.join(['time_us','target_um']+[a+str(i+1) for a in ('V','cmd') for i in range(len(pads))]),comments='')
    save('rails_screen.csv',result)
if __name__=='__main__':run()
