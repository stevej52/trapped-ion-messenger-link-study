"""Numeric comparison of two CSV files cell by cell: rows, columns, largest absolute and relative difference.
Usage: python csvdiff.py <dirA> <dirB> file1 file2 ..."""
import csv, sys, math
a_dir, b_dir, files = sys.argv[1], sys.argv[2], sys.argv[3:]
for f in files:
    A = list(csv.reader(open(a_dir + '/' + f, encoding='utf-8-sig')))
    B = list(csv.reader(open(b_dir + '/' + f, encoding='utf-8-sig')))
    if len(A) != len(B) or A[0] != B[0]:
        print('%-36s SHAPE/HEADER DIFFERS rows %d vs %d' % (f, len(A), len(B))); continue
    mabs = mrel = 0.0; nonnum = 0; worst = ''
    for ra, rb in zip(A[1:], B[1:]):
        if len(ra) != len(rb): nonnum += 1; continue
        for h, x, y in zip(A[0], ra, rb):
            if x == y: continue
            try:
                fx, fy = float(x), float(y)
            except ValueError:
                nonnum += 1; continue
            d = abs(fx - fy); r = d / max(abs(fx), abs(fy), 1e-300)
            if d > mabs: mabs = d
            if r > mrel and max(abs(fx), abs(fy)) > 1e-9: mrel = r; worst = '%s: %s vs %s' % (h, x, y)
    print('%-36s rows %6d  max abs %.3g  max rel %.3g  non-numeric diffs %d  worst %s' % (f, len(A) - 1, mabs, mrel, nonnum, worst))
