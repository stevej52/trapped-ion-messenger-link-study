from hot import *
import sys
sys.path.insert(0,str(D/'trap'))
from best import build
from dwell3D import linear,test
def trial(gap):
    model=build(gap)
    x=model['x_um'];v=model['drives_V']
    m=(x,model['f_hz']/1000,model['U'],None)
    ok=test(*linear(x,v),16.,256)
    row=dict(design_gap=gap,actual_gap=x[15]-x[14],peak_voltage=max(abs(v)),messenger=x[14],helper=x[15],lowest_kHz=m[1][0],second_local_kHz=m[1][2],stable=ok['stable'],min_radial=ok['lowest_radial_MHz'],vertical_nm=ok['largest_z_half_range_nm'])
    return m,row
if __name__=='__main__':
    rows=[]
    for gap in [26.,24.,23.,22.,21.,20.,19.,18.,17.,16.,15.,14.,13.,12.,11.,10.]:
        try:
            m,row=trial(gap)
            print(*[round(v,4) if type(v)!=str else v for v in row.values()])
            rows.append(row)
        except (AssertionError,np.linalg.LinAlgError,ValueError) as exc:print(gap,'unresolved',exc)
    save('gap_screen.csv',rows)

