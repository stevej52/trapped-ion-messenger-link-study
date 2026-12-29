# Job D. Exact order counts

One flipped reading on clean data, no flags. All 13! = 6,227,020,800 check permutations are in the population. Row numbers start at one.

| Required result (held / correct / detectable / silent) | Orders | Permitted first | Permitted last |
|---|---:|---|---|
| 56 pairs, 173 / 4 / 0 / 0 | 37,895 | 13 | 1, 3, 5, 8, 9, 11 |
| 60 pairs, 185 / 0 / 0 / 0 | 431,363 | 1, 2, 3, 5, 8, 9, 10, 11, 13 | 1, 3, 5, 8, 9, 11, 13 |
| Both, with the order unchanged | 37,895 | 13 | 1, 3, 5, 8, 9, 11 |

The first and last columns give possibilities separately. See endpoints.csv for all 55 allowed combinations and counts. The joint orders, sorted by last check, divide as 1 (6,347), 3 (927), 5 (13,421), 8 (3,427), 9 (13,522), 11 (251). One joint order is 13 4 7 1 2 5 8 10 11 6 12 3 9.

## Why 13 is forced for 56, but optional for 60

The first check has all other checks after it, so a messenger fault's observed syndrome equals its full syndrome. For every possible first check the two outer cuts are repaired correctly. Each cut has two possible wrong readings, giving all four requested correct releases immediately. For checks 1–12 one inner cut gives a silent logical error and the other holds. Check 13 holds for both inner cuts. Thus only 13 can lead the 56-pair schedule. For 60 pairs every single wrong sign in the first check triggers a mismatch. Every helper flip gives a one-bit syndrome and holds. Both schedules repeat the last check's signs, so all its single flips hold. Both targets therefore require all eleven interior checks to hold on each single flip.

## Method and independent count check

orders.py computes 48-ion Pauli products up to phase, reduces against the 42 independent inner and outer generators, and computes a map of all accepted repairs from the one-well logical generators. For every candidate current row r and later set T, each link's observed syndrome is its full syndrome restricted to T. The row is disallowed if any released link leaves a residual. Otherwise the recurrence subtracts its count of correctly released links from a remaining allowance and sums the counts of the permissible tails indexed by their final row. Repeated rows cost zero. The base case accepts a sole final row only at zero allowance.

reverse.py uses the first-position proof, calculates syndromes by character comparison, and counts in reverse, starting with an arbitrary repeated last check. It builds the later set one row at a time, allowing only interior rows whose four restricted syndromes all hold. It reproduced every endpoint multiplicity from the first calculation. The first-row proof uses the same Pauli repair classifier as orders.py.

## Reproduce

In PowerShell in the D directory, run these lines in order. Both scripts set their own priority to BelowNormal on Windows. Each uses one CPU thread.

    python -B orders.py
    python -B reverse.py

orders.json gives all endpoint counts. orders56.csv and ordersboth.csv list the identical full joint set, one order per line after a header. The following generator prints the full 60-only population, including the joint set.

    python -B -c "from orders import schedules; [print(*seq) for seq in schedules(0)]"

All code inputs come from the supplied P3 order. No project results or original implementations were consulted.
