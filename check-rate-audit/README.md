# Check error sensitivity • 24 December 2026

This folder accompanies revision 2 of the research history. The 13-bit score belongs to the earlier signed R1 decoder in the 28-ion edge study (H33). It is a probability of a wrong release under that decoder's scoring rule. It does not establish logical error per cycle for the later 60-pair protocol in H34.

## The numerical result

At a 0.1% independent error probability on each of the 13 final check bits, the archived random stream reproduces 76 wrong releases in 67,108,864 attempts. At 2% the same stream gives 6,953, or 103.608 per million attempts. The CPU probability calculation gives 103.867 per million attempts, or 135.777 per million releases, at 2%. There was no hardware measurement.

The four-link illustration uses 1 − (1 − 0.00496632728)^4 = 0.019717812, the chance of at least one bad sign if the four errors are independent. This is not an independently established check-bit error probability. The simulation with this parameter is a stress test. Different fault mechanisms can give identical sign-error probabilities. A bad messenger sign can change the subsequent operation on data. A final-bit-only model cannot represent that sequence.

## Reproduce

Use Python 3.12 with NumPy 2.3.5 in a writable copy, keeping assertions enabled. No network, cloud instance or trap is needed.

- Run `python -B audit.py` to regenerate cpu_expectation.csv. The script also checks the recorded GPU totals if present.
- Run `python -B audit.py --gpu` on Windows with two OpenCL GPUs to reproduce gpu_replay.csv. Both cards see disjoint halves of the same 67,108,864 positions. The three parameter tests reuse the same random histories. Do not add their trial counts as independent evidence.
- inputs contains the original submitted kernel, OpenCL driver, decoder definitions, parity example and baseline counts. The original edge archive matched all 71 listed SHA-256 entries before the inputs were copied. The replay adapts the kernel in memory to apply the same targeted hold as the signed R1 stop_low_weight row of results/variants.csv, with two-pin automatic repair off. The modified threshold applies separately to all thirteen observations. Correct counts are per attempt. Held jobs are unresolved. Silent wrong is defined by the old kernel's scoring rule. The newer H34 separates residual and logical faults, so the two scores cannot be equated.

## Independent CPU calculation

Every well has a probability of 0.012 of an error chosen uniformly from 63 nonzero labels. On a hit there is a 0.68 trusted location probability. The chance of a softer warning for an unpinned hit is 0.75, versus 0.015 for an empty site. A penetrating burst has probability 0.15 × 0.08. It overwrites a uniformly selected well and pins it. The CPU uses ideal independent probabilities. The GPU pseudorandom stream has finite precision.

The CPU sums over allowed releases using weighted distributions of the 4,096 syndromes. Each well adds its label's syndrome by XOR. The zero release requires no pins. A single-well repair requires either a pin on that well alone, or no pins, no warning elsewhere and a record of weight other than two. The last weight includes the independent thirteenth reading. Correct recovery requires zero effective flips together with clean data or the matching one-well correction. All other releases are scored wrong.

For each of 4,096 possible flip masks on the first twelve readings, precisely one value of the final flip passes parity. All other 4,096 masks hold. The code weights each admissible mask of total weight w by p^w (1−p)^(13−w). It counts all weights with no rare-event sampling. At 2%, two flips contribute 88.727 wrong releases per million attempts and four flips contribute 14.451. Those figures include the background and burst model. The other inputs and fault assumptions are fixed. This expectation applies only to the hypothetical model.

