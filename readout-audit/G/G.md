# Job G • Physical gate faults, new calculation

The 52-pair cycle has 12 silent single-gate Pauli placements. All are after a helper-to-messenger CNOT of check 1, in well 3 or 4. They produce the same apparent check pattern {2, 6, 7, 8} as the two silent single readings. The 56- and 60-pair schedules have none at single-gate order. Both still admit silent pairs.

| Pairs | Gate sites | Caught inside well | Held | Correct | Detectable residual | Silent |
|---|---:|---:|---:|---:|---:|---:|
| 52 | 312 | 2,652 | 1,579 | 338 | 99 | 12 |
| 56 | 320 | 2,652 | 1,738 | 343 | 67 | 0 |
| 60 | 328 | 2,652 | 1,858 | 343 | 67 | 0 |

Each row sums to 15 times the number of sites. These are counts conditional on exactly one gate fault and no reading flips. Probabilities including reading errors are reported in the main audit.

## Assumptions and method

The first 52-pair cycle uses the ten-wave check order. Both repeated schedules use 13, 4, 12, 8, 10, 3, 7, 11, 1, 5, 2, 6, 9. The actual link waves and copy numbers come from clock/links.csv, protected_links.csv and extended_links.csv. Within each well, data contacts use ascending ion index as in extended_contacts.csv. That local order is used for all three schedules. Simultaneous contacts on disjoint ions commute. Helpers and Bell pairs begin clean. No idle, motion, reset, leakage or inner-check faults are included. No hardware rate is inferred.

Use one of 15 nonidentity Pauli pairs, uniformly, immediately after each affected gate. The first character always acts on the helper. An X component there propagates through later CNOTs onto messengers and through later controlled Paulis onto data. A Z component flips its X-basis reading. An X component on a messenger flips its Z reading. A data Pauli changes subsequent helper parity when it anticommutes with an addressed letter. The fault is inserted after the contact, so it cannot flip a helper result through that same contact. A change to a first-copy link sign contributes the path suffix to the inferred frame. Both copies participate in the mismatch test. On unflagged trials the link reports agree, making the choice of first copy immaterial.

The five response components in vectors.csv combine by XOR. They give disagreement bits, frame-adjusted observed values, 30 ideal inner checks, 13 actual outer check bits on the frame residual, and a 54-bit representative modulo all 42 independent stabilizers. First count any final inner syndrome as W, even when other flags fire. This models one perfect inner screen at cycle end, allowing cancellations and including partial helper errors. No inner-check circuit is available. Of the rest, hold on disagreement or a rejected observed value. For accepted observations, the repair clears the observed syndrome. A different actual outer syndrome leaves a detectable residual. If the syndromes coincide, compare the residual coset with that of the repair to distinguish silent errors from correct outcomes.

## Verification and rerun

Run from PHYSICS-P3\G with Python 3.7+ and the original order and schedule CSVs at their supplied paths. All use the standard library and a single BelowNormal process.

- python -B gates.py writes vectors.csv with individual physical gate and reading faults.
- python -B check_gates.py independently propagates through sequential gates, keeping physical Pauli and frame separate. All 14,931 single placements and 3,000 seeded combinations of 2, 3, 5 or 10 faults agree with the response vectors.
- python -B pairs.py writes pairs.csv. It combines equal vectors by multiplicity and subtracts every pair of mutually exclusive errors on a single gate. For g faulty gates and r wrong readings, multiply counts by (q/15)^g (1-q)^(N-g) p^r (1-p)^(M-r), with q the gate fault probability, N gate sites and M readings. Terms with g+r greater than two are outside this CSV.
