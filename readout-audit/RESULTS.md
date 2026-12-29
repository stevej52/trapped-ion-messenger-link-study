# Six-well memory • P3 reading-fault audit

**All three counts reproduce.** On the archived check orders the independent counts are **2 of 169**, **272 of 66,906** and **68 of 17,020**. The three denominators describe different experiments. They cannot be compared as per-cycle failure rates.

**At a 0.1% error chance per physical reading**, the clean-input model gives about **1,729**, **64.4** and **57.0 silent logical errors per million attempted cycles** for the original 52, reordered 56 and reordered 60 pairs, respectively. The corresponding holds are **13.96%, 15.80% and 16.81%**. These values include higher numbers of flips. All are model calculations. No hardware was measured.

The original programs **already put messenger errors at their links and propagate their effects into later checks**. The new work independently verifies that placement with a signed circuit simulation, exhausts the order choices, extends the probability calculation and adds a separate gate-fault test. Some low-rate points in the requested grid already existed in the archive.

## Claimed / recomputed / agrees?

For event counts, **H / C / D / S** means hold / correct release / detectable residual on release / silent logical error on release. A silent error has zero syndrome and acts nontrivially modulo the stabilizers. Inputs are unflagged unless stated otherwise.

| Test | Claimed | Recomputed | Agrees? |
|---|---|---|---|
| Active wells match the listed path | 5 consecutive per check | 5 on each of 13 | Yes |
| Commuting pairs, signed product | All, +I | 78 of 78, +I | Yes |
| Harmless whole-well patterns | 4,096 | 4,096, rank 12 | Yes |
| Nonidentity labels per well | 63 | 63 | Yes |
| Distinct one-well check patterns | 378 | 378 | Yes |
| With two checks set | 20 | 20 | Yes |
| First 12 checks, pairs / peak edge | 48 / 8 | 48 / 8 | Yes |
| All 13 checks, pairs / peak edge | 52 / 9 | 52 / 9 | Yes |
| Basic check, pairs / messenger / helper / total readings | 4 / 8 / 5 / 13 | 4 / 8 / 5 / 13 | Yes |
| Basic cycle, messenger / helper / total readings | 104 / 65 / 169 | 104 / 65 / 169 | Yes |
| Data contacts | 208 | 13 × 16 = 208 | Yes |
| Messenger contacts, 60 pairs | 120 | 120 | Yes |
| 52 pairs, ten waves, 169 single flips | 151 / 4 / 12 / 2 | 151 / 4 / 12 / 2 | Yes |
| 52 pairs, nine waves, 169 single flips | No separate claim | 155 / 4 / 8 / 2 | Different order |
| 56 pairs, 177 single flips | 173 / 4 / 0 / 0 | 173 / 4 / 0 / 0 | Yes |
| 60 pairs, 185 single flips | 185 / 0 / 0 / 0 | 185 / 0 / 0 / 0 | Yes |
| 56 pairs, pre-existing error plus one flip | 272 silent of 66,906 | 65,284 / 248 / 1,102 / 272 of 66,906 | Yes |
| Origin of those 272 | First row, check 13 | All 272 on check 13 | Yes |
| 60 pairs, pre-existing error plus one flip | 68,828 / 0 / 1,102 / 0 of 69,930 | 68,828 / 0 / 1,102 / 0 of 69,930 | Yes |
| 60 pairs, two flips on clean data | 68 silent of 17,020 | 15,982 / 274 / 696 / 68 of 17,020 | Yes |
| Old 13-bit experiment at 0.1% per check | 1.13 per million | 76 / 67,108,864 = 1.132488 per million | Yes for old wrong releases |
| Old 13-bit experiment at 2% per check | 103.87 per million | 103.867499 per million by probability sum | Yes for old wrong releases |

The first twelve checks load all six edges eight times each. Adding check 13 gives 9, 9, 8, 8, 9, 9 in edge order 01, 12, 23, 34, 45, 50. The unsigned product is −I. Five minus signs restore +I. The 378 patterns have weights 2, 4, 6, 8 and 10 with counts 20, 125, 165, 65 and 3. There are 359 releasable words including zero. See [circuit facts](A/FACTS.md) and [one-well labels](A/patterns.csv).

## What a wrong reading does

The physical gates deposit a data by-product set by the true messenger signs. **A flipped recorded digit alone leaves the physical state unchanged.** It makes the controller track the wrong correction. With a physical correction based on that report, the same discrepancy would be applied to the data. The distinction matters when describing the mechanism.

A helper flip changes only the reported check bit. A messenger flip leaves its own helper parity unchanged. It reverses the inferred helper orientation after that link. This leaves that check's data operator on the remaining wells in the controller's frame. Only later, anticommuting checks change their frame-adjusted values. Selecting the other side of the cut adds one harmless full check. F1 and F2 both hold under these conventions.

A signed stabilizer simulation used 48 data ions entangled with 48 mathematical reference ions, five helpers, and eight or sixteen messengers per check. It tracked the possible measurement branches symbolically, then solved for the discrepancy without inserting the proposed suffix by hand. It verified all 104 messenger and 65 helper placements in the basic cycle, plus repeated-check tests, 650 placements in all. See [derivation and simulator checks](B/RESULTS.md).

**Both silent single flips** are in check 1, step 2 counting from zero, on the 3–4 link. One is the read at well 3, the other at well 4. Either puts `IIXIYIIZ` on well 4 and `YIXIIZII` on well 5 in the erroneous frame. The observed checks {2, 6, 7, 8}, word 226, lead to the wrong repair `IZYIXIII` on well 1. The residual commutes with all checks, but anticommutes with the independent logical [witness](C/SINGLES.md). Both schedules have these same two cases.

The ten-wave order is **1 2 5 9 / 3 6 7 11 / 4 8 10 12 13**. Moving check 10 into the middle batch, after 7, changes four outcomes. Both ends of steps 2 and 3 of check 10 now hold instead of releasing detectable residuals. See [all 338 single placements](C/cases.csv).

### Placement in the archived cycle

In the original ten-wave timing file, the two silent sites are **M1_e3a and M1_e3b in wave 1**, read at **3,570–3,745 µs**. Check 1 touches data at **5,235–5,375 µs**. Those are scheduled times from the start of the cycle, with the archive's example timings. Each wrong sign affects the correction for that contact interval. A second counter used the timestamps to select later checks and put helper flips at their batch readout. It recovered all three single, double and pre-existing-error silent totals. The nine-wave order has no corresponding timestamp file in the supplied clock folder.

[All 531 archived reading sites](sites.csv) • [188 silent double flips](silent_pairs.csv) • [620 silent input-plus-flip cases](silent_inputs.csv). These files cover the original 52, 56 and 60 schedules. Site labels follow the archive. M is a messenger on edge e from well e to its forward neighbor, a or b selects the endpoint, and H is a helper. For disagreeing copies, the recorded first-copy word is diagnostic only. Each initial syndrome identifies a unique well error. Bit zero is check 1. A residual coset is the 36-bit whole-well label after reducing by the outer checks.

## Order dependence

The observed part of a cut's syndrome is its intersection with the later checks. Summing over subsets covers all 6,227,020,800 permutations, without imposing transport feasibility. Each candidate order uses the last row for the 56-pair repeat and both ends for 60. These are combinatorial orders, with no claim that all fit the archived wave budget.

| One-flip requirement | Orders | Possible first | Possible last |
|---|---:|---|---|
| 56 only | 37,895 | 13 | 1, 3, 5, 8, 9, 11 |
| 60 only | 431,363 | 1, 2, 3, 5, 8, 9, 10, 11, 13 | 1, 3, 5, 8, 9, 11, 13 |
| Both on the same order | 37,895 | 13 | 1, 3, 5, 8, 9, 11 |

Check 13 is forced by the **56-pair** row. Checks 1 through 12 each give a silent middle cut if first and unprotected. All first rows already give four correct releases at the outer cuts. Check 13 holds at both middle cuts, so every interior row must hold every single flip. Repeating both ends removes the first-row restriction. [Endpoint multiplicities](D/endpoints.csv) give the allowed combinations.

On the 37,895 joint orders the ranges below are separate minima and maxima for each outcome.

| Experiment | H | C | D | S |
|---|---:|---:|---:|---:|
| 56, pre-existing plus one | 63,910–66,116 | 248–252 | 270–2,476 | 272–328 |
| 60, pre-existing plus one | 67,454–69,660 | 0–4 | 270–2,476 | 0–56 |
| 60, two clean-input flips | 15,558–16,292 | 246–318 | 426–1,108 | 28–94 |

For 56 pairs, check 13 contributes 272 silent cases in **every** joint order. Other rows contribute zero to 56 more. Only 36,834 joint orders stop at 272. The complete 60-pair pre-existing-error row holds for 136 joint orders and the 68 silent double flips for 2,230. **Ten orders match every claim together.** All ten are listed below. On the larger 60-only population, the corresponding counts are 414 and 12,560, with 14 in common. The two silent ranges widen to 0–364 and 18–126. [Full extrema](scan.json) and [all matching outcomes](matches.csv) are included.

~~~
13 12 4 11 8 10 6 7 3 1 9 2 5
13 12 4 11 8 10 7 3 6 1 9 2 5
13 12 4 11 8 10 7 6 3 1 9 2 5
13 12 4 11 8 7 3 5 2 1 10 6 9
13 12 4 11 8 7 3 5 2 10 1 6 9
13 12 4 6 7 11 9 3 10 5 1 2 8
13 12 4 7 11 2 3 8 6 10 9 5 1
13 12 4 7 2 11 3 8 6 10 9 5 1
13 12 4 7 6 11 9 3 10 5 1 2 8
13 4 12 8 10 3 7 11 1 5 2 6 9
~~~

**The archived order** is **13 4 12 8 / 10 3 7 11 / 1 5 2 6 9**. Check 9 is repeated at 56 pairs. Checks 9 and 13 are repeated at 60. The actual link schedules have ten and eleven waves respectively. The archive was opened only after the independent circuit, single-flip, order and full harder-count results existed. The archived order is used in all rate tables below.

For two clean flips, the archived 56-pair row is 14,510 / 274 / 716 / 76. Two flips on the same pair cancel. Across the two copies of a link there are four endpoint choices that give two agreeing wrong signs. On these orders none of those agreeing pairs is silent. [Individual silent cases for all ten orders](E/replayed_silents.csv) include the initial error, observations and residuals.

## Job F • new reading-fault calculations

All probabilities below are per attempted cycle on clean data. Each physical reading flips independently with probability p. H is in percent. D and S are **per million attempts**. For example, 57 per million means a probability of 0.000057. Each line is unconditional, with no renormalization over releases or low numbers of faults.

### Through two wrong readings

Let **a** count single flips that cause a given outcome and **b** count unordered double flips that cause it. For N readings their combined probability is **a p (1−p)^(N−1) + b p² (1−p)^(N−2)**. This is the archived convention. The final column is the probability of three or more flips, omitted here. The same 52-pair silent totals hold for nine waves. The nine-wave H and D results are included separately.

| Pairs | p (%) | H (%) | D (ppm) | S (ppm) | 3+ (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 52 ten | 0.007 | 1.05110 | 832.940 | 138.576 | 0.000027 |
| 52 ten | 0.01 | 1.49795 | 1,185.613 | 197.101 | 0.000078 |
| 52 ten | 0.05 | 7.24815 | 5,647.553 | 929.531 | 0.009283 |
| 52 ten | 0.1 | 13.89183 | 10,625.687 | 1,727.795 | 0.069807 |
| 52 ten | 0.2 | 25.39165 | 18,777.242 | 2,983.514 | 0.493789 |
| 52 ten | 0.5 | 46.95632 | 32,017.887 | 4,784.282 | 5.366471 |
| 52 ten | 1 | 52.79250 | 32,816.810 | 4,517.445 | 23.972522 |
| 52 nine | 0.007 | 1.07876 | 556.281 | 138.576 | 0.000027 |
| 52 nine | 0.01 | 1.53727 | 792.415 | 197.101 | 0.000078 |
| 52 nine | 0.05 | 7.43171 | 3,811.949 | 929.531 | 0.009283 |
| 52 nine | 0.1 | 14.22876 | 7,256.402 | 1,727.795 | 0.069807 |
| 52 nine | 0.2 | 25.95915 | 13,102.266 | 2,983.514 | 0.493789 |
| 52 nine | 0.5 | 47.80277 | 23,553.388 | 4,784.282 | 5.366471 |
| 52 nine | 1 | 53.50559 | 25,685.968 | 4,517.445 | 23.972522 |
| 56 | 0.007 | 1.20319 | 3.466 | 0.368 | 0.000031 |
| 56 | 0.01 | 1.71408 | 7.036 | 0.747 | 0.000090 |
| 56 | 0.05 | 8.25351 | 164.000 | 17.408 | 0.010641 |
| 56 | 0.1 | 15.72476 | 600.999 | 63.793 | 0.079785 |
| 56 | 0.2 | 28.41349 | 2,017.519 | 214.150 | 0.561085 |
| 56 | 0.5 | 50.88813 | 7,445.471 | 790.301 | 5.995733 |
| 56 | 1 | 54.49471 | 12,333.095 | 1,309.099 | 26.104780 |
| 60 | 0.007 | 1.28616 | 3.367 | 0.329 | 0.000035 |
| 60 | 0.01 | 1.83196 | 6.834 | 0.668 | 0.000102 |
| 60 | 0.05 | 8.80138 | 158.782 | 15.513 | 0.012123 |
| 60 | 0.1 | 16.72020 | 579.554 | 56.623 | 0.090627 |
| 60 | 0.2 | 30.03070 | 1,930.004 | 188.564 | 0.633615 |
| 60 | 0.5 | 52.74400 | 6,953.013 | 679.317 | 6.657802 |
| 60 | 1 | 54.51258 | 11,062.413 | 1,080.810 | 28.259619 |

### Second-order Taylor expansion

The literal degree-two expression for each of H, D and S is **a p + [b − (N−1)a] p²**. The coefficients below independently specify the requested expansion. [All Taylor values](F/TABLES.md) and [unrounded values of both conventions](F/probs.csv) are included.

| Pairs | H | D | S |
| --- | ---: | ---: | ---: |
| 52 ten | 151p − 12036p² | 12p − 1446p² | 2p − 292p² |
| 52 nine | 155p − 12722p² | 8p − 760p² | 2p − 292p² |
| 56 | 173p − 15938p² | 716p² | 76p² |
| 60 | 185p − 18058p² | 696p² | 68p² |

For 60 pairs at 0.1%, the strict quadratic gives **68 ppm**, the through-two contribution gives **56.623 ppm**, and the full probability is **57.005 ppm**. The first two approximations agree through degree two in p. At 1% the 52-pair Taylor expression gives a negative silent probability and cannot be used as a rate. Treating omitted events as safe would also undercount risk.

### Including three and more wrong readings

| Pairs | p (%) | H (%) | D (ppm) | S (ppm) |
| --- | ---: | ---: | ---: | ---: |
| 52 ten | 0.007 | 1.05112 | 832.954 | 138.577 |
| 52 ten | 0.01 | 1.49803 | 1,185.653 | 197.102 |
| 52 ten | 0.05 | 7.25693 | 5,652.374 | 929.657 |
| 52 ten | 0.1 | 13.95779 | 10,661.974 | 1,728.736 |
| 52 ten | 0.2 | 25.85825 | 19,034.458 | 2,989.985 |
| 52 ten | 0.5 | 52.02683 | 34,830.060 | 4,848.646 |
| 52 ten | 1 | 75.44105 | 45,491.626 | 4,761.131 |
| 52 nine | 0.007 | 1.07879 | 556.295 | 138.577 |
| 52 nine | 0.01 | 1.53735 | 792.456 | 197.102 |
| 52 nine | 0.05 | 7.44048 | 3,816.823 | 929.650 |
| 52 nine | 0.1 | 14.29468 | 7,293.111 | 1,728.683 |
| 52 nine | 0.2 | 26.42545 | 13,362.703 | 2,989.627 |
| 52 nine | 0.5 | 52.86936 | 26,407.111 | 4,845.217 |
| 52 nine | 1 | 76.13335 | 38,577.455 | 4,748.941 |
| 56 | 0.007 | 1.20322 | 3.478 | 0.368 |
| 56 | 0.01 | 1.71416 | 7.071 | 0.748 |
| 56 | 0.05 | 8.26371 | 168.168 | 17.492 |
| 56 | 0.1 | 15.80123 | 632.298 | 64.423 |
| 56 | 0.2 | 28.95126 | 2,238.206 | 218.513 |
| 56 | 0.5 | 56.63456 | 9,813.452 | 834.418 |
| 56 | 1 | 79.52648 | 22,588.991 | 1,479.243 |
| 60 | 0.007 | 1.28619 | 3.377 | 0.329 |
| 60 | 0.01 | 1.83206 | 6.862 | 0.668 |
| 60 | 0.05 | 8.81316 | 162.142 | 15.564 |
| 60 | 0.1 | 16.80823 | 604.733 | 57.005 |
| 60 | 0.2 | 30.64604 | 2,106.792 | 191.216 |
| 60 | 0.5 | 59.20874 | 8,821.470 | 706.232 |
| 60 | 1 | 81.96400 | 18,897.287 | 1,184.213 |

A parity transform sums all contributions to H and D. For S, the calculation subtracts correct releases from releases with zero residual syndrome, solving the correction equations across two 26-link halves. The omitted part of the correct count is bounded. The largest width of any S interval is below **0.000215 per million**. Both endpoints round to the values shown. A separate enumeration through three flips matches the integer coefficients in all four schedules. See [intervals](F/all_orders.csv), [verification](F/validated.csv) and [method](F/METHOD.md).

**Which readings dominate?** In 52 pairs the two check-1 messenger endpoints give the linear term. At two flips, 24 silent cases involve two messengers and 20 involve a helper and messenger. At 56 and 60 pairs the single-flip term vanishes. The leading counts are 40 helper–messenger plus 36 messenger–messenger for 56, and 40 plus 28 for 60. No helper-only pair is silent. At 60 pairs, 40 of 68 is 58.8%. [Breakdown](F/by_type.csv)

## Does not reproduce

- **The description of 1.13 and 103.87 as silent logical errors under this scoring rule is wrong.** Both numbers reproduce as the old model's *wrong releases*. Its inputs include background data faults, bursts, trusted locations and warnings. It counts releases with residual syndromes as wrong too. With clean data or one initial well error and only the 13 final values flipped, this audit's silent rate is exactly zero for every p. On release, the residual syndrome equals the flip mask. Any nonzero mask remains detectable.
- Applying 151 / 4 / 12 / 2 to the nine-wave order fails. That row belongs to ten waves. No specified circuit-count claim failed on the archived order.
- The statement that the archive had never placed faults inside the cycle does not fit the saved code. The independent derivation and wider probability checks were still useful.

The older sample used a different denominator from a rate conditional on release. An independent CPU replay of the archived random stream gave **76** wrong releases at 0.1% and **6,953** at 2% in the same 67,108,864 attempts. Of those, 15 and 6,902 respectively had a nonzero final flip mask and thus detectable residual syndrome. The old exact probability calculation gives **1.149011** and **103.867499** wrong per million attempts. The order quotes a sample at the first rate and an expectation at the second. Our separate probability sum matched all 13 archived points. The old rates cannot be added to Job F. See [old probabilities](legacy.csv), [CPU replay](replay.json) and [final-bit control](F/final_only.csv).

## Comparison with the original programs

No scoring discrepancy was found against the corresponding unpinned rows in `frames.py`, `protect.py` or `dirty.py`. Those use the same sign suffix, later-check mask, unflagged decision rule and harmless subgroup. The original encodes a repeated link with a flag and assigns the data effect to the first copy. A disagreeing sign holds. The independent cross-check uses the opposite side of the cut and second copy, giving identical outcomes.

The original additionally tests a correct location pin. This can permit a two-bit correction or veto a correction in a different well. It changes the 56-pair silent count from 272 to 124 and the 60-pair detectable count from 1,102 to 248. Pinning is excluded from the main tables. The archive also includes a different within-batch candidate, distinct from the nine-wave schedule. Its single-flip totals are 153 / 6 / 8 / 2.

The comparison read original sources and CSVs without executing their writers. All 700 single-site records across four archived variants matched by location and outcome, as did their zero, one and two flip totals, 16 archived probability points, all six input-error rows, the next-ideal-cycle classifications, the ambiguous words and the syndrome-226 witness checks. Different valid logical witnesses prove the same error. The original 60-pair counts and our recount use 185 readings, even though the introductory probability paragraph in the archived README names only 169 and 177. [Comparison log](comparison.txt) • [Counts](compared.csv) • [Independent review](check/REVIEW.md)

## Job G • new optional gate-fault calculation

At 0.1% per reading and 0.17% per gate, the 60-pair model gives **about 109 silent errors per million attempts**. A separate perfect check inside the wells catches errors in **25.95405% of attempts**, independent of reading rate and schedule. This catch is counted first. H below is additional. For example, 60 pairs at 0.1% has about 23.97% further holds, so about 49.92% of attempts either trigger the inner screen or hold.

The gate model assumes independent, uniformly random nonidentity Pauli pairs after each messenger contact or data contact, 15 alternatives. It follows the archived link waves, then contacts data ions in ascending index inside each well. The ten-wave order is used for 52. A final ideal inner check on each well detects the combined syndrome, allowing cancellations. The circuit for measuring that inner syndrome was unavailable. Its own faults are excluded.

| Pairs | p (%) | H (%) | D (ppm) | S ± SE (ppm) |
| --- | ---: | ---: | ---: | ---: |
| 52 | 0.007 | 12.732 | 7,917.1 | 926.10 ± 0.11 |
| 52 | 0.01 | 13.005 | 8,124.0 | 958.82 ± 0.11 |
| 52 | 0.05 | 16.528 | 10,745.5 | 1,367.16 ± 0.12 |
| 52 | 0.1 | 20.627 | 13,687.4 | 1,809.25 ± 0.14 |
| 52 | 0.2 | 27.908 | 18,610.9 | 2,496.41 ± 0.21 |
| 52 | 0.5 | 43.928 | 27,952.2 | 3,438.16 ± 0.51 |
| 52 | 1 | 58.276 | 34,403.3 | 3,185.80 ± 1.21 |
| 56 | 0.007 | 13.905 | 5,228.4 | 28.82 ± 0.09 |
| 56 | 0.01 | 14.212 | 5,236.2 | 30.84 ± 0.09 |
| 56 | 0.05 | 18.141 | 5,404.0 | 63.24 ± 0.10 |
| 56 | 0.1 | 22.664 | 5,761.6 | 115.51 ± 0.13 |
| 56 | 0.2 | 30.561 | 6,854.8 | 245.28 ± 0.20 |
| 56 | 0.5 | 47.214 | 11,619.7 | 665.87 ± 0.50 |
| 56 | 1 | 61.043 | 19,306.6 | 1,041.96 ± 1.11 |
| 60 | 0.007 | 14.769 | 5,140.1 | 29.83 ± 0.10 |
| 60 | 0.01 | 15.092 | 5,144.9 | 31.73 ± 0.10 |
| 60 | 0.05 | 19.229 | 5,268.7 | 61.62 ± 0.10 |
| 60 | 0.1 | 23.968 | 5,560.8 | 108.56 ± 0.13 |
| 60 | 0.2 | 32.178 | 6,482.7 | 221.73 ± 0.20 |
| 60 | 0.5 | 49.159 | 10,406.2 | 567.81 ± 0.46 |
| 60 | 1 | 62.757 | 16,029.6 | 831.66 ± 0.93 |

**Precision.** Every case with at most two total faults was counted exactly, including distinct Pauli choices and excluding multiple faults on the same gate. Two counters agreed on all 18 rows. For higher counts, the program samples distinct gate and reading locations separately within each pair of fault counts, sums their effects and weights each group by the two binomial probabilities. The 181,590,394 sampled cycles across three schedules are reused across the seven p values. Less than 0.00001 ppm of probability was omitted per point. The ± column is one estimated Monte Carlo standard error in ppm, with a half-count adjustment for variance only. H and D standard errors are below 22 ppm each. The exact inner catch comes from a separate finite-state calculation. Rates are conditional on the physical assumptions and the sampling errors do not describe hardware uncertainty.

Of the single faulty-gate Pauli placements, 12 of 4,680 are silent in the 52-pair circuit, all at check 1, wells 3 or 4. None of 4,800 and none of 4,920 are silent in the other two schedules. Two gate faults still allow 3,091 silent placements for 56 pairs and 3,299 for 60. The absence of a single-fault case is insufficient to estimate the full probability.

[Propagation and tests](G/G.md) • [Exact low-count data](G/pairs.csv) • [52 estimates](G/rates52.csv) • [56 estimates](G/rates56.csv) • [60 estimates](G/rates60.csv)

## Assumptions doing the work

- The input is a valid encoded state except for the explicitly enumerated initial error. The 378 × N tests count possibilities equally. They do not supply a frequency for a pre-existing error.
- The helpers begin in plus states. Bell pairs, controlled gates and read bases implement the stated parity measurements. Data contacts are sequential by check. Helpers are isolated after contact. Earlier results are never updated retroactively.
- A faulty reading is a classical inversion. The usual Pauli frame is applied consistently at each later check. Repetition compares parities on fresh pairs before the data contacts. The two copies can fail together.
- Clean-input rates use independent equal per-reading probabilities. Single-ion and final-check probabilities have different meanings. A 13-bit XOR formula alone loses the location-dependent frame error.
- No well pin or warning enters Jobs C–F. Exactly two set checks force a hold. Changing that decision or the order changes the count. Holds have no modeled retry cost. Detectable residuals remain releases and are not automatically repaired in a later cycle.
- Gate errors are included only in Job G. Noise correlations, leakage, movement, imperfect preparation, lifetime and faults inside the local measurement circuits are outside this audit. All rates are examples.

Audit of 26 December 2026. (Release copy: the links to its command and case files are removed here, because those files carry private folder paths and are not released.)

## Appendix • literal Taylor values for Job F

These are degree-two polynomial evaluations only. Negative values mark a failed approximation. Use the full table above for probabilities.

| Pairs | p (%) | H (%) | D (ppm) | S (ppm) |
| --- | ---: | ---: | ---: | ---: |
| 52 ten | 0.007 | 1.05110 | 832.915 | 138.569 |
| 52 ten | 0.01 | 1.49796 | 1,185.540 | 197.080 |
| 52 ten | 0.05 | 7.24910 | 5,638.500 | 927.000 |
| 52 ten | 0.1 | 13.89640 | 10,554.000 | 1,708.000 |
| 52 ten | 0.2 | 25.38560 | 18,216.000 | 2,832.000 |
| 52 ten | 0.5 | 45.41000 | 23,850.000 | 2,700.000 |
| 52 ten | 1 | 30.64000 | -24,600.000 | -9,200.000 |
| 52 nine | 0.007 | 1.07877 | 556.276 | 138.569 |
| 52 nine | 0.01 | 1.53728 | 792.400 | 197.080 |
| 52 nine | 0.05 | 7.43195 | 3,810.000 | 927.000 |
| 52 nine | 0.1 | 14.22780 | 7,240.000 | 1,708.000 |
| 52 nine | 0.2 | 25.91120 | 12,960.000 | 2,832.000 |
| 52 nine | 0.5 | 45.69500 | 21,000.000 | 2,700.000 |
| 52 nine | 1 | 27.78000 | 4,000.000 | -9,200.000 |
| 56 | 0.007 | 1.20319 | 3.508 | 0.372 |
| 56 | 0.01 | 1.71406 | 7.160 | 0.760 |
| 56 | 0.05 | 8.25155 | 179.000 | 19.000 |
| 56 | 0.1 | 15.70620 | 716.000 | 76.000 |
| 56 | 0.2 | 28.22480 | 2,864.000 | 304.000 |
| 56 | 0.5 | 46.65500 | 17,900.000 | 1,900.000 |
| 56 | 1 | 13.62000 | 71,600.000 | 7,600.000 |
| 60 | 0.007 | 1.28615 | 3.410 | 0.333 |
| 60 | 0.01 | 1.83194 | 6.960 | 0.680 |
| 60 | 0.05 | 8.79855 | 174.000 | 17.000 |
| 60 | 0.1 | 16.69420 | 696.000 | 68.000 |
| 60 | 0.2 | 29.77680 | 2,784.000 | 272.000 |
| 60 | 0.5 | 47.35500 | 17,400.000 | 1,700.000 |
| 60 | 1 | 4.42000 | 69,600.000 | 6,800.000 |
