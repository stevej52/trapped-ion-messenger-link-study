"""Run python -B verify.py --hashes first in an unmodified extracted copy."""
from pathlib import Path
import csv,os,sys,hashlib,subprocess
import numpy as np
base=Path(__file__).resolve().parent
os.chdir(base)
if not __debug__:raise ValueError('Keep assertions enabled.')
def check(file):
    with open(file,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def run(file):
    p=base/file
    subprocess.run([sys.executable,'-B',p.name],cwd=p.parent,check=True)
if '--hashes' in sys.argv:
    for line in Path('SHA256SUMS').read_text().splitlines():
        h,file=line.split('  ',1)
        assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==h,file
# Release copy: spec.md (the specification given to the study) is not released, so the check that
# submitted.py equals the code block in spec.md is switched off here. Nothing else is changed.
if '--rebuild' in sys.argv:
    for name in ('osc','modes/scan','modes/check_aux','trap/rf','trap/static','trap/diag','trap/alt','trap/best','trap/dwell3D','trap/route','trap/arrival','design','paired','hot','wide','near','close','approach','retime','motion','final_path','positions','secular','clock/frames','clock/protect','clock/intervals','clock/dirty','clock/residual','envelope'):
        run(name+'.py')
if '--gpu' in sys.argv:run('pulses.py')
from design import check as pulse_check
from pulses import exact,draws
from osc import models
pulse_check()
group=models()
for row in check('results/random.csv'):
    p=group[row['model']]
    idx=int(row['id']); w=draws(idx,1)[1]
    sc,peak,phase,_=exact(p,float(row['mu']),w)
    np.testing.assert_allclose([sc[0],peak[0]],[float(row['cpu_cost']),float(row['cpu_peak'])],rtol=2.e-7)
    np.testing.assert_allclose(sc[0],float(row['gpu_cost']),rtol=.001)
assert sum(int(r['trial_count']) for r in check('results/gpu.csv'))==524288
assert sum(int(r['gpu_pass']) for r in check('results/gpu.csv') if r['model']!='fixed')==0
f=check('results/final_rf.csv')
assert sum(int(r['stable']) for r in f)==len(f)==11 and abs(float(f[-1]['gap'])-20.039)<.0001
v=np.load('results/final_path.npz')
assert max(abs(v[k]).max() for k in v.files)<2.845
assert .0159<float(check('results/final_roundtrip.csv')[-2]['n_total'])<.0161
r=check('results/all_positions.csv')
assert len(r)==13 and sum(float(x['one_white'])<.0004 for x in r)==1
assert sum(float(x['one_pink'])<.0004 for x in r)==0
assert float(check('results/noise_bounds.csv')[0]['worst_half'])<.0004
for flavor,count in [('protected',56),('extended',60)]:
    assert len(check('clock/'+flavor+'_links.csv'))==count
    assert len(check('clock/'+flavor+'_contacts.csv'))==208
    assert len(check('clock/'+flavor+'_helper_reads.csv'))==65
    assert int(check('clock/'+flavor+'_counts.csv')[1]['logical'])==0
assert check('clock/one_site_input.csv')[-2]['residual_syndrome']=='1102'
assert [float(x['charged_us']) for x in check('results/clock40.csv') if x['added_time_per_leg_us']=='15' and x['extra_buffer']=='0']==[21181,21956]
print('Source, reference calculations, archived GPU minima, paths, pulse, heating and scheduling checks passed.')

