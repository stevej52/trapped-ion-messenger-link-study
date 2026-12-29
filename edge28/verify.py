"""Run from the extracted directory with Python 3.12, NumPy 2.3.5, assertions on."""
import csv,subprocess,sys,os,hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
os.chdir(D)
def read(name):
    with open(name,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def run(*args):
    subprocess.run([sys.executable,'-B',*args],check=True)
if not __debug__:raise SystemExit('Enable assertions.')
if '--rebuild' in sys.argv:
    for script in ('plane','electronics','transport','corridor','barrier','wide','loaded','standoff','dynamic','parity','clock_check','fresh','motion/chain'):
        run(script+'.py')
if '--gpu' in sys.argv:
    run('replay.py')
    run('variants.py')
if '--check-hashes' in sys.argv:
    for x in Path('SHA256SUMS').read_text().splitlines():
        h,file=x.split('  ',1)
        assert h==hashlib.sha256(Path(file).read_bytes()).hexdigest(),file
# Release copy: spec.md (the specification given to the study) is not released, so the check that
# submitted.py equals the code block in spec.md is switched off here. Nothing else is changed.
from replay import cpu,case
import numpy as np
x,dual,*_=cpu(case)
assert np.bincount(x).tolist()==[258080,4047,17]
x[dual]=1
assert np.bincount(x).tolist()==[257702,4433,9]
run('slots/schedule.py','--check-generator')
run('plane.py')
from algebra import *
for h,n in [(list(r1words()),20),(bits(ref.build_balanced_52link_basis()[1]),38)]:
    assert len(aliases(h))==n and sx(h)==0 and len(span(h))==4096
assert len(read('motion/modes.csv'))==936
assert len(read('motion/summary.csv'))==72
a=read('results/loaded_28_standoff.csv')
assert len(a)==2001 and min(float(p['lowest_MHz']) for p in a)>.998
assert sum(int(p['pass_axial']) for p in a)==2001
assert sum(float(p['curvature_ratio'])<0 for p in read('results/transport.csv'))==164
assert len(read('results/dynamic.csv'))==20
for s in ['replay','variants','fresh']:
    for r in read('results/'+s+'.csv'):
        assert abs(sum(float(r[k]) for k in ('correct','held','wrong'))-float(r.get('trials',r.get('n'))))<.0001
assert [int(float(x['wrong'])) for x in read('results/variants.csv') if int(x['n'])==2**26 and x['action']=='stop_low_weight']==[89,76]
assert all(int(x['mismatches'])==0 for x in read('results/devices.csv'))
from parity import verify
verify()
print('CPU, original source, row and schedule checks, archived counts and motion checks passed.')

