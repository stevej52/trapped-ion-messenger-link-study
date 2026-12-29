# Job F. New calculation for independent reports

Run the following in the PHYSICS-P3 folder with the original P3 order available at its supplied location. The physical Pauli basis comes from D/orders.py. All scripts set process priority BelowNormal on Windows. The all-orders program uses single-threaded NumPy. Tested with Python 3.7.4 and NumPy 1.17.2.

    python -B F\rates.py
    python -B F\all_orders.py
    python -B F\validate.py
    python -B F\tables.py

See TABLES.md for rates per million attempted cycles. All four schedules use clean inputs, no well flags and only independent classical mistakes in reporting individual measurements. The two repeated schedules use the specified matching order in TABLES.md. The 56-pair schedule repeats the signs of check 9. The 60-pair schedule repeats those of 9 and 13. These numbers are consequences of this choice of order. They are calculations, not device measurements.

## Three ways to report second-order information

For held, detectable or silent outcomes let a and b count single readings and unordered pairs causing the outcome, respectively. The count N includes every individual reading. Correct release is certain with zero flips.

- The actual Taylor polynomial through degree two is a p + [b − (N − 1)a] p².
- The exact probability mass due to at most two wrong readings is a p(1−p)^(N−1) + b p²(1−p)^(N−2). This is a lower bound for each of those three outcomes. There is no conditioning on the number of wrong readings.
- The full probabilities below include more flips. The numerical problem with the first two approaches is visible at p = 1%. Three or more readings flip in 23.97%, 26.10% and 28.26% of attempted 52-, 56- and 60-pair cycles. A negative Taylor value is a failed approximation. It cannot be used as a probability.

The Taylor and low-weight entries in probs.csv are fractions per attempt. The matching counts are in terms.csv. A leading silent event in the 52-pair schedules is either messenger on the third link of check 1. The 44 silent pairs comprise 20 helper plus messenger and 24 messenger plus messenger events. The 56-pair and 60-pair schedules have no first-order silent event. Their silent pair populations are 40 + 36 and 40 + 28, respectively. No pair of helpers alone can be silent. No matching error in both copies of one repeated link is silent in these schedules. See by_type.csv. In silent.csv, M denotes an original messenger, R a repeat messenger and H a helper. Indices are zero based, and messenger index 2c + j specifies endpoint j of step c.

## Full probabilities and error bound

Each ordinary link sign is wrong with probability q = 2p(1−p). On a repeated link, agreement with a correct sign has probability (1−q)² and agreement with a wrong sign has probability q². Disagreement always holds. This keeps the probability mass of all experiments, including every rejected repeat. Each block of five helper reports contributes an independent check error with probability d = [1−(1−2p)^5]/2.

Let E be the product of all active suffix Paulis and T its true syndrome. A is the XOR of their later-check syndromes, M = T XOR A is what earlier checks missed, and B is the helper parity error. Observed syndrome is A XOR B. Let U contain 0 and the 358 allowed nonzero repair syndromes. Release requires agreement on every repeated link and A XOR B in U. A release has zero residual syndrome precisely when B = M, because the applied repair has syndrome A XOR B. Write Q for the event of a release with zero residual syndrome. Thus Q requires T in U and B = M, as well as all agreements.

**Hold and detectable.** Compute release by Walsh expansion of the indicator of U on 13 observed bits. Compute Q by expanding the indicator of U on the 12 independent true-syndrome bits and projecting B XOR M onto zero. The final row's M bit is always zero, so its helper contributes a separate factor 1−d. For each binary character in either expansion, a selected ordinary sign contributes 1−2q, a selected repeated sign contributes (1−q)²−q² = 1−2q and an unselected repeated sign contributes (1−q)²+q². A selected helper parity contributes 1−2d. The sums divide by 2^13 and 2^24 respectively. Multiplicities are accumulated by integer counts of the three factors. Hold is 1 minus release. Detectable release is release minus Q. Both quantities include all orders.

**Correct and silent.** Quotient the physical Pauli vectors by the 42 independent checks (30 inner, 12 outer). Active suffix vectors span a rank-24 space containing all 359 allowed repair cosets. For a correct release E must be one of these cosets and B = M. Split 52 signs into two sets of 26, each of rank 24. Given a mask on one side, each target coset has exactly four solutions on the other side. Enumerate all masks of weight up to four on either side and keep each full mask once. This counts 51,382,870 distinct masks. For n active ordinary signs, t active repeated signs, r repeated links and h set bits in M, the weight is

    q^(n+2t) (1−q)^(52+r−n−2t) d^h (1−d)^(13−h).

The sum gives a lower bound C0 on correct release. Omitted correct masks have at least five active signs on each side. For a half with z repeated signs, let W be the total agreeing probability of having at least five active signs, computed by a direct two-binomial sum. For each fixed opposite mask at most 4 × 359 masks can be correct. Any one omitted mask has probability at most q^5 (1−q)^(26+z−5), since q is below 1/2 and at least five parity errors are necessary. Let V be 4 × 359 times that bound. The missing mass is at most

    (1−d)^13 min(W_left W_right, W_left V_right, W_right V_left).

The helper factor bounds any particular required parity pattern. Subtract C0 from Q for the silent upper bound and subtract the missing mass once more for the lower bound. The largest interval in all_orders.csv is below 0.000215 per million. Endpoints round identically at 0.001 per million for all 28 entries. Algebraic sums use 60-digit decimal arithmetic for probability evaluation. CSV endpoints are numerical representations of the analytic bounds.

**Verification.** histograms.csv stores the integer character weights and correct-mask counts. validate.py substitutes the formal variable x = p/(1−p) and counts patterns by expanding the weighted generating functions through x³ after removing the common (1−p)^N. It separately enumerates every combination of zero through three distinct wrong reading positions. All 16 integer rows agree, including all four outcomes per row. See validated.csv. The rate calculation does not use those reference counts as inputs.

## The 13 final values alone

Holding all other assumptions fixed, the two quoted positive rates cannot arise from independent flips of only the final 13 check bits on clean or single-well inputs. For a true syndrome T and final mask F, any release uses a repair with syndrome T XOR F. The residual syndrome is F. Every nonempty F therefore leaves a detectable residual on release. With F zero, these inputs are correctly repaired, already clean, or held. This is true for every p and every distribution on the specified inputs. Other data-fault populations, temporal protocols or meanings of a silent error require their own audit. See final_by_weight.csv and final_only.csv for this restricted comparison. A probability per final value and a probability per individual report describe different experiments.
