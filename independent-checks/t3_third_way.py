"""T-3 third-way recount, written 28 Dec 2026 from the written fault model only
(Uniform30/clock/README.md and PHYSICS-P3/RESULTS.md text), not from frames.py, protect.py or dirty.py.

Model, as written:
- 13 outer checks; each acts on a 5-well path with an inner-logical 8-ion operator per well.
- A messenger read flip on edge j of check c (path positions j|j+1) flips that edge's ZZ sign, so the
  controller's frame is wrong by the check's operator on the wells beyond the cut. The check's own bit
  is unchanged; only later checks (in data-contact order) see the discrepancy.
- Both messenger reads of one Bell pair set the same sign: two flips on the same pair cancel.
- A helper read flip flips only that check's reported bit.
- A repeated check measures each of its four edge signs twice on fresh pairs; any disagreement holds.
- Decision: zero record -> release; exactly two set bits -> hold; a recognised single-well syndrome ->
  apply that correction and release; anything else -> hold.
- Outcomes on release: residual syndrome nonzero -> D; zero syndrome and residual in the outer
  stabiliser group -> C (clean); zero syndrome and not in the group -> S (silent logical error).
Usage: python t3_third_way.py <dir with checks.csv> <distance.json>
"""
import csv, json, sys, itertools, math
from collections import Counter

checks_dir, dist_path = sys.argv[1], sys.argv[2]
spec = json.load(open(dist_path, encoding='utf-8-sig'))

def anti(a, b):
    return sum(x != y and x != 'I' and y != 'I' for x, y in zip(a, b)) % 2

Xb, Zb, stabs = spec['Xbars'], spec['Zbars'], spec['stabilizers']
# the logical basis must be canonical, and the bars must commute with the inner stabilisers
for i in range(3):
    for j in range(3):
        assert anti(Xb[i], Zb[j]) == (i == j)
        assert anti(Xb[i], Xb[j]) == 0 and anti(Zb[i], Zb[j]) == 0
for s in stabs:
    assert all(anti(s, b) == 0 for b in Xb + Zb)

def label(op):
    assert all(anti(op, s) == 0 for s in stabs), op   # must be an inner logical
    z = [anti(op, Xb[i]) for i in range(3)]          # Z-part of logical i
    x = [anti(op, Zb[i]) for i in range(3)]          # X-part of logical i
    return sum(x[i] << i for i in range(3)) | sum(z[i] << (3 + i) for i in range(3))

def lsym(a, b):  # symplectic product of two 6-bit well labels
    ax, az, bx, bz = a & 7, a >> 3, b & 7, b >> 3
    return (bin(ax & bz).count('1') + bin(az & bx).count('1')) % 2

rows = list(csv.DictReader(open(checks_dir + '/checks.csv', encoding='utf-8-sig')))
assert len(rows) == 13
ops = {int(r['check']): [r['well%d' % w] for w in range(6)] for r in rows}
paths = {int(r['check']): [int(v) for v in r['path'].split('-')] for r in rows}
L = {c: [label(o) for o in ops[c]] for c in ops}        # per-well labels of each check

# cross-check: label symplectic product equals physical anticommutation, well by well
for c1 in ops:
    for c2 in ops:
        for w in range(6):
            assert lsym(L[c1][w], L[c2][w]) == anti(ops[c1][w], ops[c2][w])

def vec(per_well):  # 36-bit whole-well vector
    return sum(l << (6 * w) for w, l in enumerate(per_well))

def vsym(a, b):
    return sum(lsym((a >> (6 * w)) & 63, (b >> (6 * w)) & 63) for w in range(6)) % 2

CV = {c: vec(L[c]) for c in ops}
for c1 in ops:
    for c2 in ops:
        assert vsym(CV[c1], CV[c2]) == 0
span = {0}
for c in ops:
    span |= {s ^ CV[c] for s in span}
print('outer stabiliser group size', len(span))

def synd(e):  # 13-bit, bit (c-1) for check c
    return sum(vsym(e, CV[c]) << (c - 1) for c in ops)

table = {}
for w in range(6):
    for l in range(1, 64):
        s = synd(l << (6 * w))
        assert s not in table and s != 0
        table[s] = l << (6 * w)
print('single-well syndromes', len(table), ' with two bits set', sum(bin(s).count('1') == 2 for s in table))

SCHED = {
    '52 ten': ([1, 2, 5, 9, 3, 6, 7, 11, 4, 8, 10, 12, 13], set()),
    '56':     ([13, 4, 12, 8, 10, 3, 7, 11, 1, 5, 2, 6, 9], {9}),
    '60':     ([13, 4, 12, 8, 10, 3, 7, 11, 1, 5, 2, 6, 9], {9, 13}),
}

def readings(rep):
    out = []
    for c in ops:
        for k in range(5):
            out.append(('H', c, k, 0, 0))
        for j in range(4):
            for cp in range(2 if c in rep else 1):
                for end in range(2):
                    out.append(('M', c, j, cp, end))
    return out

def discrepancy(c, j):  # check c's operator on path positions j+1..4
    v = 0
    for w in paths[c][j + 1:]:
        v ^= L[c][w] << (6 * w)
    return v

def outcome(order, rep, flips, e0=0):
    pos = {c: i for i, c in enumerate(order)}
    hbit = Counter(); msign = Counter()
    for t, c, j, cp, end in flips:
        if t == 'H':
            hbit[c] ^= 1
        else:
            msign[(c, j, cp)] ^= 1
    disc = []
    for c in ops:
        for j in range(4):
            if c in rep:
                s1, s2 = msign[(c, j, 0)], msign[(c, j, 1)]
                if s1 != s2:
                    return 'H'
                if s1:
                    disc.append((c, j))
            elif msign[(c, j, 0)]:
                disc.append((c, j))
    err = e0
    rec = synd(e0)
    for c, j in disc:
        d = discrepancy(c, j)
        err ^= d
        for k in ops:
            if pos[k] > pos[c] and vsym(d, CV[k]):
                rec ^= 1 << (k - 1)
    for c in ops:
        if hbit[c]:
            rec ^= 1 << (c - 1)
    if rec == 0:
        res = err
    elif bin(rec).count('1') == 2:
        return 'H'
    elif rec in table:
        res = err ^ table[rec]
    else:
        return 'H'
    if synd(res):
        return 'D'
    return 'C' if res in span else 'S'

def tally(it):
    c = Counter(it)
    return '%d / %d / %d / %d' % (c['H'], c['C'], c['D'], c['S']), c

results = {}
for name, (order, rep) in SCHED.items():
    R = readings(rep)
    N = len(R)
    one = tally(outcome(order, rep, [r]) for r in R)
    two = tally(outcome(order, rep, [a, b]) for a, b in itertools.combinations(R, 2))
    pre = tally(outcome(order, rep, [r], e0) for e0 in table.values() for r in R)
    print('%-6s N=%d  singles H/C/D/S %s | doubles (%d) %s | pre-existing+one (%d) %s' % (
        name, N, one[0], sum(two[1].values()), two[0], sum(pre[1].values()), pre[0]))
    results[name] = (N, one[1], two[1], pre[1])

# probability at p = 0.1% per reading, through two flips (archived convention)
p = 0.001
for name, (N, one, two, pre) in results.items():
    s2 = one['S'] * p * (1 - p) ** (N - 1) + two['S'] * p * p * (1 - p) ** (N - 2)
    h2 = one['H'] * p * (1 - p) ** (N - 1) + two['H'] * p * p * (1 - p) ** (N - 2)
    print('%-6s through-two at p=0.1%%: S = %.3f per million, H = %.5f %%' % (name, s2 * 1e6, h2 * 100))

if '--triples' in sys.argv:
    name = '60'
    order, rep = SCHED[name]
    R = readings(rep)
    N = len(R)
    tri = Counter(outcome(order, rep, list(t)) for t in itertools.combinations(R, 3))
    print('60 triples (%d):' % sum(tri.values()), dict(tri))
    one, two = results[name][1], results[name][2]
    s3 = sum(cnt['S'] * p ** k * (1 - p) ** (N - k) for k, cnt in [(1, one), (2, two), (3, tri)])
    print('60 through-three at p=0.1%%: S = %.3f per million' % (s3 * 1e6))
