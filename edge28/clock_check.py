"""Retiming and illustrative pair-mode splitting. This is not a gate model."""
from loaded import *
def run():
    rows=[]
    for waves in [9,10]:
        for t in (35,50,75,100,104,140,190):
            for split in (35,55):
                for stagger in (0,1):
                    clock=2870+2345+7736+waves*(35+split+400+t+175)+3*stagger*t
                    max_t=(20000-2870-2345-7736-waves*(35+split+400+175))/(waves+3*stagger)
                    rows.append(dict(waves=waves,contacts_us=t,split_us=split,skew_us=stagger*t,stagger=stagger,clock_us=clock,slack_us=20000-clock,max_contact_us=max_t))
    save('timing_sensitivity.csv',rows)
    a=[]
    for gap in (10.,20.,35.,50.,60.,60.22135262,75.):
        coupling=K*(2/gap**3+(1.e4-2*gap**2)/(gap**2+1.e4)**2.5)
        sep=1.e6*(np.sqrt(1+2*coupling/req)-1)
        a.append(dict(distance_um=gap,splitting_Hz=sep,one_beat_us=1.e6/sep))
    save('two_ion_scale.csv',a)
    print(a)
if __name__=='__main__':run()

