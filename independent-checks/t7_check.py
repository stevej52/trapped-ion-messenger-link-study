"""T-7 check, 28 Dec 2026. Usage: python t7_check.py <scratch copy of the 28-ion bundle>
1. Runs the bundle's own algebra.assess() on both outer check sets (it asserts 59,535 two-well errors,
   3,780 one-well look-alikes, 798,720 single-flip tests, distance 9).
2. Recounts the look-alikes with my own loop (all 15 well pairs x 63 x 63 labels).
3. Checks the README's counterexample: labels [1,1,1,0,0,0] and [7,3,0,0,0,0] in the submitted (Rev2) basis
   both give syndrome 574, and their difference [6,2,1,0,0,0] is an undetected nontrivial logical error."""
import sys, itertools
sys.path.insert(0, sys.argv[1])
import algebra as A
sets = {'R1_signed': list(A.r1words()), 'submitted': A.bits(A.ref.build_balanced_52link_basis()[1])}
for tag, H in sets.items():
    box, rows, S = A.assess(tag, H)
    one = {}
    for w in range(6):
        for k in range(1, 64):
            one.setdefault(A.synd(k << (6 * w), H), (w, k))
    alias = total = 0
    for i, j in itertools.combinations(range(6), 2):
        for a in range(1, 64):
            for b in range(1, 64):
                total += 1
                alias += A.synd((a << (6 * i)) | (b << (6 * j)), H) in one
    print('%s: my recount two-well errors %d, look-alike of a one-well error %d' % (tag, total, alias))
H = sets['submitted']
rows = [A.swap(t) for t in H]
S = A.span(rows)
def vec(labels): return sum(l << (6 * w) for w, l in enumerate(labels))
e1, e2 = vec([1, 1, 1, 0, 0, 0]), vec([7, 3, 0, 0, 0, 0])
s1, s2 = A.synd(e1, H), A.synd(e2, H)
res = e1 ^ e2
print('syndromes', s1, s2, '| residual labels', [(res >> (6 * w)) & 63 for w in range(6)],
      '| residual syndrome', A.synd(res, H), '| residual in stabiliser group', res in S,
      '| wells touched', len(A.sites(res)), '| ion weight', A.ion_weight(res))
# is the 13-bit pattern 574 also a one-well syndrome (i.e. would automatic repair pick a single-well fix)?
print('574 is a one-well syndrome:', any(A.synd(k << (6 * w), H) == 574 for w in range(6) for k in range(1, 64)))
