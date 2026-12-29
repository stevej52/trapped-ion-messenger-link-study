# Job C • single wrong reading, 52 pairs

Run `python -B singles.py` from this folder. Python standard library, one process at BelowNormal on Windows. The only input is the P3 order. The output `cases.csv` lists 338 events, including each check, link, readout location, frame discrepancy, observed and full syndromes, decision and released residual. A dash in a syndrome field denotes no fired checks. Blank fields are inapplicable.

| Order, check numbers in contact order | Held | Correct | Detectable | Silent |
|---|---:|---:|---:|---:|
| Ten waves, 1 2 5 9 3 6 7 11 4 8 10 12 13 | 151 | 4 | 12 | 2 |
| Nine waves, 1 2 5 9 3 6 7 10 11 4 8 12 13 | 155 | 4 | 8 | 2 |

The ten-wave result matches the handoff exactly. All 65 helper faults are held in both orders. On check 10, steps 2 and 3 (numbered from 0), the later checks see nothing in ten waves. In nine waves they see {8} and {4,11}, respectively. Both endpoints of each of those two links change from detectable release to HOLD. No other decision changes.

## Two silent events in either order

1. Check 1, third link (c = 2), messenger read at well 3.
2. Check 1, same link, messenger read at well 4.

Either reading flip on the link from well 3 to well 4 changes the inferred frame by `IIXIYIIZ` on well 4 and `YIXIIZII` on well 5. The full and observed syndromes are both {2,6,7,8}. The allowed one-well correction for this pattern is `IZYIXIII` on well 1, up to inner stabilizers. The resulting residual has zero syndrome on all 13 outer and 30 inner checks. It anticommutes with the following witness, which commutes with all 43 checks. A product of the checks cannot anticommute with that witness. Each line below lists wells 0 through 5.

```
residual  IIIIIIII IZYIXIII IIIIIIII IIIIIIII IIXIYIIZ YIXIIZII
witness   IIIIIIII IIIIIIII IIIIIIII IIIIIZXY IIXYZYXZ IIXZZIYZ
```

## Method

The simulation carries all 48 physical data ions, with two Pauli bits per ion. It builds each legal one-well correction from the six physical logical representatives, checks their 378 syndromes are unique and nonempty, and checks the combined stabilizer rank is 42. It walks each contact order with no initial error, inserting a helper flip on its check or a frame discrepancy just after that check according to F1/F2. No well flags are used. A released residual is correct exactly when physical row reduction by the 43 generators leaves zero, ignoring global phase. A nonzero remainder with all-zero syndrome supplies a logical witness by dualizing one nonzero output coordinate of the row reduction. Both commutation conditions are checked directly.
