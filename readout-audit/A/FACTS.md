# Job A. Circuit facts from the order

All tests passed. Input was the P3 order alone. Run in this folder with PowerShell.

~~~powershell
[System.Diagnostics.Process]::GetCurrentProcess().PriorityClass = 'BelowNormal'
python -B facts.py
~~~

The edge order is 01, 12, 23, 34, 45, 50. The first twelve rows have loads [8, 8, 8, 8, 8, 8], totaling 48. All thirteen have loads [9, 9, 8, 8, 9, 9], totaling 52. Each path visits exactly its five active wells in consecutive forward order.

The 78 pairs of checks all commute. Multiplication in order gives phase i^2 times the 48-ion identity before the five minus signs. Including the signs gives +I. Both the physical and inner-code logical Pauli spans contain 4,096 elements ignoring phase, hence rank 12. All local strings commute with all five inner generators. Those generators are independent and the three listed logical X/Z pairs have the canonical commutation relations.

Data contacts per row are [16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16], totaling 208. Each row uses 4 pairs, 8 messenger readings and 5 helper readings. The 13 rows use 104 messenger plus 65 helper readings, totaling 169. Each pair has two messenger-to-helper contacts, so 60 pairs have 120.

The 63 nonidentity products of the six logical generators at each well give 378 distinct nonzero even syndromes. The weight histogram is {2: 20, 4: 125, 6: 165, 8: 65, 10: 3}. Exactly 20 have weight two. See patterns.csv for witnesses. Bits are in check order 1 to 13 and wells are numbered 0 to 5.
