"""Rerun what can be rerun on a laptop in minutes, and compare the printed outputs.

    python -B verify_release.py             about one minute
    python -B verify_release.py --triples   adds the 1,038,220 three-reading faults (about 2.5 more minutes)
    python -B verify_release.py --rebuild   adds both bundles' full rebuilds (about 6 more minutes)

Needs Python 3.12 or newer and NumPy (the archived runs used Python 3.12 and NumPy 2.3.5; this release was
checked with Python 3.12.10 and NumPy 2.5.5). Keep assertions on. Everything runs on a temporary copy, so
nothing in this folder is changed. Exit code 0 means every hard check passed.

What it does:
  1. checks every file against SHA256SUMS.txt;
  2. runs edge28/verify.py --check-hashes (fingerprints, CPU replay of both decoder policies, algebra,
     schedules, stored motion and stability results);
  3. runs uniform30/verify.py --hashes (fingerprints, pulse quadrature, GPU minima against a CPU calculation,
     path, noise and clock checks);
  4. runs check-rate-audit/audit.py and compares the table it writes with the archived one;
  5. runs independent-checks/t3_third_way.py (the readout-fault counts of Section 4.3) and
     independent-checks/t7_check.py (the outer-code counts of Section 4.5);
  6. with --rebuild, reruns both bundles' simulations and compares every rebuilt CSV with the archived one.
Each step's printed output is compared line by line with the output recorded for this release in
verify-expected/. A printed difference alone is reported, not failed, because number formatting can change
between NumPy versions; the hard checks are the programs' own assertions and the key figures listed below.
"""
import csv, difflib, hashlib, os, shutil, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED = HERE / 'verify-expected'
if not __debug__:
    raise SystemExit('Keep assertions enabled (do not use -O).')

def sha_check():
    bad, n = [], 0
    for line in (HERE / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        h, name = line.split('  ', 1)
        n += 1
        if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != h:
            bad.append(name)
    return n, bad

def run(args, cwd):
    env = dict(os.environ, PYTHONIOENCODING='utf-8')
    p = subprocess.run([sys.executable, '-B', *args], cwd=cwd, capture_output=True, text=True,
                       encoding='utf-8', errors='replace', env=env)
    return p.returncode, p.stdout, p.stderr

def compare(name, out):
    ref = EXPECTED / (name + '.txt')
    if not ref.exists():
        return 'no recorded output'
    a = ref.read_text(encoding='utf-8').splitlines()
    b = out.splitlines()
    if a == b:
        return 'printed output identical to the recorded run'
    diff = [d for d in difflib.unified_diff(a, b, 'recorded', 'now', lineterm='', n=0)]
    return 'printed output differs in %d lines:\n      ' % sum(1 for d in diff if d[:1] in '+-' and d[:3] not in ('+++', '---')) + '\n      '.join(diff[:12])

def numeric_diff(a_path, b_path):
    """Largest relative difference between two CSV files with the same shape."""
    A = list(csv.reader(open(a_path, encoding='utf-8-sig')))
    B = list(csv.reader(open(b_path, encoding='utf-8-sig')))
    if len(A) != len(B) or A[:1] != B[:1]:
        return None
    worst = 0.0
    for ra, rb in zip(A[1:], B[1:]):
        if len(ra) != len(rb):
            return None
        for x, y in zip(ra, rb):
            if x == y:
                continue
            try:
                fx, fy = float(x), float(y)
            except ValueError:
                return None
            worst = max(worst, abs(fx - fy) / max(abs(fx), abs(fy), 1e-300))
    return worst

results = []
def record(step, ok, note):
    results.append((step, ok))
    print(('PASS  ' if ok else 'FAIL  ') + step + '\n      ' + note, flush=True)

def main():
    import numpy
    print('Python', sys.version.split()[0], '| NumPy', numpy.__version__)
    n, bad = sha_check()
    record('SHA256SUMS.txt', not bad, '%d files checked%s' % (n, '' if not bad else '; mismatched: ' + ', '.join(bad)))

    tmp = Path(tempfile.mkdtemp(prefix='verify_release_'))
    work = tmp / 'copy'
    shutil.copytree(HERE, work, ignore=shutil.ignore_patterns('.git'))
    try:
        rc, out, err = run(['verify.py', '--check-hashes'], work / 'edge28')
        ok = rc == 0 and 'checks passed' in out
        record('edge28/verify.py --check-hashes', ok, compare('edge28', out) + ('' if ok else '\n' + err[-2000:]))

        rc, out, err = run(['verify.py', '--hashes'], work / 'uniform30')
        ok = rc == 0 and 'checks passed' in out
        record('uniform30/verify.py --hashes', ok, compare('uniform30', out) + ('' if ok else '\n' + err[-2000:]))

        rc, out, err = run(['audit.py'], work / 'check-rate-audit')
        same = (work / 'check-rate-audit' / 'cpu_expectation.csv').read_bytes() == \
               (HERE / 'check-rate-audit' / 'cpu_expectation.csv').read_bytes()
        rel = numeric_diff(HERE / 'check-rate-audit' / 'cpu_expectation.csv', work / 'check-rate-audit' / 'cpu_expectation.csv')
        key = "'wrong_ppm': np.float64(1.1490" in out or "'wrong_ppm': 1.1490" in out
        key2 = "'wrong_ppm': np.float64(103.867" in out or "'wrong_ppm': 103.867" in out
        ok = rc == 0 and (same or (rel is not None and rel < 1e-9)) and key and key2
        record('check-rate-audit/audit.py', ok,
               ('cpu_expectation.csv byte-identical' if same else 'cpu_expectation.csv max relative difference %s' % rel)
               + '; 1.149 and 103.867 per million found: %s\n      ' % (key and key2) + compare('check-rate-audit', out))

        args = ['independent-checks/t3_third_way.py', 'uniform30/clock', 'edge28/distance.json']
        if '--triples' in sys.argv:
            args.append('--triples')
        rc, out, err = run(args, work)
        keys = ['185 / 0 / 0 / 0 | doubles (17020) 15982 / 274 / 696 / 68',
                'doubles (15576) 14510 / 274 / 716 / 76 | pre-existing+one (66906) 65284 / 248 / 1102 / 272',
                'singles H/C/D/S 151 / 4 / 12 / 2',
                '60     through-two at p=0.1%: S = 56.623 per million, H = 16.72020 %']
        if '--triples' in sys.argv:
            keys.append('60 through-three at p=0.1%: S = 56.990 per million')
        ok = rc == 0 and all(k in out for k in keys)
        record('independent-checks/t3_third_way.py' + (' --triples' if '--triples' in sys.argv else ''), ok,
               compare('t3_triples' if '--triples' in sys.argv else 't3', out) + ('' if ok else '\n' + err[-2000:]))

        rc, out, err = run(['independent-checks/t7_check.py', 'edge28'], work)
        keys = ['R1_signed: my recount two-well errors 59535, look-alike of a one-well error 3780',
                'submitted: my recount two-well errors 59535, look-alike of a one-well error 3780',
                'syndromes 574 574 | residual labels [6, 2, 1, 0, 0, 0] | residual syndrome 0 | residual in stabiliser group False | wells touched 3 | ion weight 12',
                '574 is a one-well syndrome: False']
        ok = rc == 0 and all(k in out for k in keys)
        record('independent-checks/t7_check.py', ok, compare('t7', out) + ('' if ok else '\n' + err[-2000:]))

        if '--rebuild' in sys.argv:
            for bundle in ('edge28', 'uniform30'):
                rc, out, err = run(['verify.py', '--rebuild'], work / bundle)
                ok = rc == 0 and 'checks passed' in out
                same = changed = 0
                worst = []
                for f in sorted((HERE / bundle).rglob('*.csv')):
                    rel_name = f.relative_to(HERE / bundle)
                    g = work / bundle / rel_name
                    if f.read_bytes() == g.read_bytes():
                        same += 1
                        continue
                    changed += 1
                    worst.append((numeric_diff(f, g), str(rel_name).replace('\\', '/')))
                shown = ', '.join('%s %s' % (w, ('%.2g' % r) if r is not None else 'not comparable')
                                  for r, w in sorted(worst, key=lambda t: -(t[0] if t[0] is not None else 9))[:8])
                record(bundle + '/verify.py --rebuild', ok,
                       '%d CSV files byte-identical after the rebuild, %d changed; largest relative changes: %s'
                       % (same, changed, shown or 'none') + ('' if ok else '\n' + err[-2000:]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    failed = [s for s, ok in results if not ok]
    print('\nAll hard checks passed.' if not failed else '\nFAILED: ' + ', '.join(failed))
    return 1 if failed else 0

if __name__ == '__main__':
    sys.exit(main())
