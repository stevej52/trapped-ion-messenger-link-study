# A messenger-ion link between two stationary ion wells: a simulation study and where it breaks

**Author:** Steven Joseph Johnson  
**Version:** 1.0, 29 December 2026  
**Licences:** text and data CC BY 4.0 ([LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt)); programs MIT
([LICENSE-MIT.txt](LICENSE-MIT.txt))

**Credit.** Directed and published by Steven Joseph Johnson, who answers for it. The designs, simulations, analysis
and writing were done almost entirely by AI systems (Codex from OpenAI and Claude from Anthropic), as set out in
Section 9.

**Simulation only. Nothing was built or measured.** Every number in this note comes from a computer model, from an
exact count within a stated model, or from a time budget. The error rates used by the decoder study (Section 4.6)
were typed in as inputs; they were not derived from the ion model.

## Limits (read first)

- **No specialist has read this work.** Every check so far was made by an AI system checking another AI system.
  A person who works on surface ion traps should read the electrostatics, the gate model and the noise assumption
  before any of it is relied on.
- **Nothing was built or measured.** Every figure is from a model, an enumeration or a budget.
- **The joint run of the gate and the arrival motion was not done.** The messenger's landing (Section 4.2) and the
  gate were simulated separately. The noise requirement of Section 4.2 is therefore a stated requirement under one
  gate model, not a gate result.
- The decoder's error rates (Section 4.6) are typed-in inputs, and its counts are sampled.
- Holds are not recovered: no retry or recovery after a hold has been worked out, and holds cost no time here.
- Where a figure was only re-read from a file, and not rerun for this release, the text says so (see also
  "How to verify" at the end).

## Abstract

We report a simulation study of one link in a proposed trapped-ion memory. Two stationary wells of 13 calcium-40 ions
each (eight data ions holding an [[8,3,3]] code and five helper ions) are joined by a messenger ion that is carried
along the chip and parked beside each well; six such wells are tied together by an outer code. The study set out to
test the link and found where it breaks. (1) With the original electrodes the messenger's trap is unstable at 164 of
309 sampled positions. With 46 independent drives all 2,001 sampled positions are stable, but the messenger then stops
60.22 µm from the chain, where the two-ion exchange frequency is 817 Hz, far too slow for a gate. (2) In a second
geometry at a uniform 30 µm ion height, the messenger reaches 20.04 µm from a loaded well with 0.016 quanta of
coherent motion after the round trip. But an 80 µs gate meets a 0.04% error goal for only 1 of the 13 possible partner
ions under flat field noise, and for none under 1/f noise. We state the field-noise level the gate would need and how
it depends on the published height scaling of that noise. (3) A wrong messenger reading leaves the ions unchanged but
puts the controller's record of corrections wrong beyond that link. Tests with one faulty reading miss this; tests
with two find it: 68 silent logical errors among 17,020 two-reading faults, or about 57 per million cycles at 0.1%
error per reading. (4) Exact counts in the outer code show why repairing a confident-looking pair of errors is worse
than holding the result back. We also retire an earlier headline figure and set out the evaluation rules that the
study's own numbers support.

## 1. What this note is, and what it is not

- It is a limits study. It reports where one link of a proposed memory fails in simulation, with the number that
  decides each failure. It does not propose a working device, and the six-well memory is described only as the setting.
- Three kinds of result appear, and each is labelled where it is used:
  - **Exact within the model:** complete enumerations of stated fault sets (Sections 4.3 and 4.5), the replay of a
    stored random stream, and schedule arithmetic.
  - **Sampled:** the decoder counts (a fixed random stream of 67,108,864 trials with typed-in rates) and the gate-fault
    run (Section 4.3).
  - **Modelled:** the electrostatics and ion motion (single-particle and classical, no noise sources, no laser forces)
    and the gate (a simplified spin-dependent force with assumed noise).

## 2. The setting

The proposed memory has six wells in a ring, each holding 13 ions: eight data ions carrying an [[8,3,3]] inner code
(three logical qubits per well) and five helper ions. The six wells are joined by an outer code of 13 signed checks;
each check touches five consecutive wells. The outer checks are measured through the links: for each edge between
neighbouring wells, a Bell pair is prepared, its two halves are carried as messenger ions to the two wells, each local
helper acts as the control of a CNOT onto its messenger, and the two messengers are read. The XOR of their two
readings gives the sign of the helper-helper ZZ parity across that edge. The helpers are later read in the X basis,
and the XOR of five helper readings gives the check result.

The neighbouring wells are 750 µm apart, with the messenger's midpoint 375 µm from each. The first study used ion
height 50 µm and a 1 MHz axial frequency in the wells; the second used a uniform ion height of 30 µm.

Background (re-read for this release, not rerun; the report is not part of this release): an earlier simulation in
the same project, a report of 22 December 2026 on a linked six-block memory, compared it with two plain blocks, with
the cost of the transfers charged (1,000 ticks, 6,000 jobs per design, 0.10% two-qubit noise). Two independent blocks
returned the full 12-qubit payload in 77.20% of the jobs (4,632 of 6,000) and the linked arrangement in 30.35%
(1,821). But the two plain blocks also returned a wrong payload without warning in 1,103 of 6,000 jobs (18.4%),
against 11 (0.18%) for the linked arrangement, which mostly failed by holding (4,168 unresolved; the report notes that
its unresolved count overstates the warnings a real controller would have). Each job began with an error in each input
block; data per tick, two-qubit gates and readout each had 0.10% independent error. That result stopped the
project from adding more linked blocks and led it to look closely at the link itself, which is the subject of this
note.

## 3. Methods and every assumed rate

Software: Python 3.12 with NumPy 2.3.5 (the archived versions). Both studies were rerun on 28 December 2026 with
these versions, and the checks of this release were rerun on 29 December 2026 with Python 3.12.10 and NumPy 2.5.5
(Section 3.4).

### 3.1 First study: the 28-ion edge (50 µm height)

| Quantity | Value used | Kind |
|---|---|---|
| Ions | 26 core ions (two wells of 13) plus 2 messengers, calcium-40 | assumed |
| Ion height, core axial frequency | 50 µm, 1 MHz (axial curvature 16.35 V/m per µm) | assumed |
| Electrode model | conducting plane, rectangular electrodes, image charges; other surfaces at DC ground | model |
| Physics included | single-particle trap tests; nonlinear axial force balance of all 28 ions with pair repulsion and image charges; classical axial motion (velocity Verlet) | model |
| Physics left out | cooling, laser forces, waveform quantisation, RF micromotion, splitting and rejoining, all stochastic noise | not modelled |
| Messenger route | quintic path from 35 to 300 µm over 200 µs; 46 drives (23 central, 23 wing), mirrored; command pre-emphasis with a 5.01 µs pole; 0.1 µs updates | assumed |
| Link fault example | 0.17% per Bell pair and per gate, 0.01% per transport leg per ion, 0.1% per reading; gives 0.497% wrong raw parity (`edge28/README.md`) | assumed (illustrative) |
| Decoder model (typed in) | six wells with random Pauli labels on three inner logical qubits per well; 1.2% background error per well; 68% chance of a trusted location flag ("pin") on such an error; a softer warning on 75% of unpinned errors and on 1.5% of empty wells; a burst with probability 15% and 8% penetration that overwrites a random well; independent 0.1% flips of each of the 13 check bits | assumed |
| Decoder sample | 67,108,864 trials from a fixed random stream; a separate stream of 16,777,216 records | sampled |

### 3.2 Second study: uniform 30 µm height

| Quantity | Value used | Kind |
|---|---|---|
| Landing | nominal 20 µm request, 20.039 µm after loading; reached from a 60.09 µm parking gap in 40 µs, 80 µs dwell, 40 µs return | modelled |
| Drive limit | peak command 2.845 V after retiming (251 frames, 0.16 µs apart) | modelled |
| RF stability | linear 3D check at 11 frozen configurations, not continuous | modelled |
| Gate model | a commuting, linear spin-dependent force with both sidebands; effective Lamb-Dicke coefficient 0.08 × √(1 MHz / f) times the signed mode component; peak effective drive at most 450 kHz per addressed ion; 80 µs pulse in 32 bins; two-spin phase π/4; initial mean phonon number 0.5; error is the average gate infidelity over spin coherences | assumed |
| Partner ions | each of the 13 ions of the loaded well taken in turn as the gate partner (20.04 µm for the nearest) | tested one at a time |
| Field noise | one-sided spectrum S_E = 2 × 10⁻¹⁴ V² m⁻² Hz⁻¹ at 1 MHz and 50 µm height, scaled by (50/30)⁴ = 7.716 to 1.543 × 10⁻¹³ at 30 µm; flat and 1/f spectra; heating rate Γ = e² S_E / (4 m ħ ω); independent heating of each mode | assumed |
| Noise left out | spatially correlated noise, technical tones, carrier coupling, photon scattering, leakage, finite pulse bandwidth | not modelled |

### 3.3 The readout-fault model and the clock

- Every physical reading (messenger and helper) flips independently with probability p. All other operations are
  ideal. The data start clean, except where one pre-existing single-well error is added on purpose.
- Decision rule: an all-zero 13-bit record is released; a record with exactly two set bits is held; a recognised
  one-well syndrome is corrected; any other record is held. Where a check's links are measured twice, any
  disagreement between the two parity signs is held.
- Outcomes: held (nothing released; no retry or recovery is charged), clean release, release with a detectable
  remaining syndrome, and silent logical error (zero syndrome, a nontrivial logical operator left on the data).
- Clock per wave: 35 µs Bell-pair preparation, 55 µs split, two 215 µs trips, 80 µs contact, 175 µs reading and reset
  (`uniform30/README.md`). Fixed work per cycle: a 2,870 µs flagged local check, 2,345 µs of data and helper contacts,
  and a 7,736 µs cooling reserve (12,951 µs in all; `uniform30/clock/README.md`), plus three 160 µs offsets between
  batches. The cooling reserve was taken from a fit for a different chain and species (stated in an audit of
  26 December 2026, not released); it is not a cooling requirement for this device.
- The 175 µs reading and reset assume 99.993% reading fidelity. That is an assumption, not a result: the single-ion
  benchmark cited by the study (99.99% at 145 µs average adaptive detection [49]) does not establish it for many ions
  read at once.

### 3.4 Reruns

On 28 December 2026, on the archived Python 3.12 and NumPy 2.3.5:
- First study: the bundle's own `verify.py --check-hashes` passed (all 71 archived fingerprints matched; the CPU
  replay of the 262,144 initial records and all stored checks agree). A full `--rebuild` of a second copy
  (13 programs) also passed: 25 of 42 result tables came back byte-identical and the other 17 differ only
  numerically, below 3 × 10⁻⁵ relative in the route, wave, transport and mode files.
- Second study: `verify.py --hashes` passed, and a full `--rebuild` (29 programs) passed. The headline tables agree
  with the archive to about one part in a million or better.
- Readout faults: the six original programs were rerun and all 35 tables they write came back byte-identical. A third,
  independent counter was written from the written fault model only, without reading the original code, and it gives
  the same counts (Section 4.3).
- Outer code: the look-alike counts and the counterexample were recomputed from the bundle's own algebra program and
  recounted with a separate loop (Section 4.5).

On 29 December 2026, for this release (Python 3.12.10, NumPy 2.5.5), `verify_release.py` reran both bundle
verifiers, the decoder-rate audit, the independent readout-fault counter (including all three-reading faults) and the
outer-code check; all passed (see "How to verify").

Not rerun: the two-GPU decoder extension (it needs two OpenCL GPUs; two separate replays were made on 26 December),
the gate-fault run, and the six-block comparison of Section 2.

## 4. Results

### 4.1 With the original electrodes the messenger cannot be brought close

- In the restricted trap (five voltage freedoms, mirror symmetry), the messenger's curvature is negative, so its trap
  is unstable, at **164 of 309** sampled positions.
- Adding independent electrodes helps. Two exploratory routes are stable at **1,696** and **1,897 of 2,001** sampled
  positions. The 46-drive route is stable at **2,001 of 2,001**.
- But that route stops **60.221 µm** from the chain. There the two-ion exchange splitting is **817.28 Hz**, so one full
  beat takes **1.224 ms**, far too slow for a gate inside the memory's cycle. This is a warning about this kind of
  interaction at this distance, not a general lower bound: a real gate would use laser forces and the full set of
  modes of the loaded crystal.
- The classical tracking along the route is smooth in this ideal model (the projected excess energy summed over modes
  is of order 10⁻⁸ quanta). That figure is not a temperature and says nothing about real heating.

### 4.2 A closer landing at 30 µm height, and the field noise the gate would need

- The messenger reaches **20.039 µm** from the loaded well with every command under **2.845 V**, and all 11 frozen RF
  checks are stable. After approach, 80 µs dwell and return, the coherent motion left is **0.016 quanta** across both
  ends (0.0159 to 0.0161 for the integration settings tried).
- Gate error at the nearest partner ion: **0.03403%** per two-ion contact under flat noise and **0.08024%** under 1/f
  noise; with both ends driven at once (four ions, two contacts), 0.08006% and 0.18870%. (Read from
  `uniform30/results/all_positions.csv`, row `ion1`, columns `one_white`, `one_pink`, `both_white`, `both_pink`; that
  table is fingerprint-checked by `uniform30/verify.py`, and the rebuild of 28 December reproduced it to 9.6 × 10⁻⁷
  relative.)
- Across the 13 possible partners, the 0.04% goal is met at **1 of 13** under flat noise and at **0 of 13** under 1/f
  noise.
- **The requirement.** In this model all 13 partners meet 0.04% only if the field noise at 30 µm and 1 MHz is at most
  **0.633** of the assumed value for a flat spectrum, that is **about 9.8 × 10⁻¹⁴ V² m⁻² Hz⁻¹**, or at most **0.260**
  of it for 1/f noise, **about 4.0 × 10⁻¹⁴ V² m⁻² Hz⁻¹** (`uniform30/results/noise_bounds.csv`, column
  `all_positions_limit`). With half the flat noise power the worst partner is at 0.0318%; with a quarter of the 1/f
  power, 0.0385% (same file, `worst_half` and `worst_quarter`).
- **How it depends on the height law.** The assumed 30 µm level comes from a 50 µm reference scaled by distance to the
  fourth power. If the reference is right but the exponent is β instead of 4, the 30 µm noise changes by a factor
  (5/3)^(β−4): 0.489 at β = 2.6, 0.600 at 3.0, 0.903 at 3.8. So the flat-noise requirement is met everywhere only if
  β ≤ 3.10, and the 1/f requirement only if β ≤ 1.36. Published exponents are about 4 [23], 3.79 ± 0.12 [24] and about
  2.6 over 50 to 300 µm with 1/f frequency dependence [25]. Under this model the flat budget fails with the two steeper
  published exponents and passes with 2.6, and the 1/f budget fails with all three. If the reference level itself is
  twice as bad, every partner fails.
- This is a **stated requirement under one gate model**, not a gate result. The gate and the arrival motion were
  simulated separately; they have not been run together (Limits, and Section 6).

### 4.3 A wrong messenger reading, and why tests with one fault miss it

**Mechanism.** A wrong messenger reading does not change the ions. It reverses the controller's inferred helper
orientation beyond that link, which leaves that check's data operator on the remaining wells in the controller's
record of corrections (its Pauli frame). Only later checks that anticommute with it are misread, and a correction
based on them then acts wrongly on the data. The same applies if a correction is applied physically from the wrong
report.

**Counts.** Exact enumerations within the model of Section 3.3, for three link schedules. The entries are
hold / clean release / detectable remaining syndrome / **silent logical error**.

| Schedule | One wrong reading | Two wrong readings | One pre-existing well error plus one wrong reading |
|---|---|---|---|
| 52 Bell pairs, ten waves, 169 readings | 151 / 4 / 12 / **2** (of 169) | 13,332 / 250 / 570 / **44** (of 14,196) | 57,686 / 252 / 5,596 / **348** (of 63,882) |
| 56 pairs, one check's links repeated, 177 readings | 173 / 4 / 0 / **0** (of 177) | 14,510 / 274 / 716 / **76** (of 15,576) | 65,284 / 248 / 1,102 / **272** (of 66,906) |
| 60 pairs, two checks' links repeated, eleven waves, 185 readings | 185 / 0 / 0 / **0** (of 185) | 15,982 / 274 / 696 / **68** (of 17,020) | 68,828 / 0 / 1,102 / **0** (of 69,930) |

These counts were obtained three ways: by the original programs (rerun, byte-identical), by an audit on 26 December
with its own signed stabiliser simulation (its tables and reports are in `readout-audit/`), and by a separate counter
written on 28 December from the fault model alone (`independent-checks/t3_third_way.py`, rerun for this release). For
the 60-pair schedule, all 1,038,220 three-reading faults were also enumerated: **440** are silent (rerun for this
release).

**Rates.** With every reading wrong independently with probability 0.1%, counting faults of up to two readings, the
silent logical error rate per attempted cycle is **1,727.8**, **63.8** and **56.6 per million** for 52, 56 and 60
pairs, with **13.89%**, **15.72%** and **16.72%** of cycles held. Including three-reading faults the 60-pair figure is
**56.99 per million**; the 26 December audit's value with all higher faults is 57.005 per million. These are model
probabilities under independent, equal reading errors, not measurements.

**Order matters.** The 56- and 60-pair orders were found by search. Of all orders of the 13 checks, 37,895 pass the
one-fault test for both repeat patterns, and only ten match every archived count (26 December audit,
`readout-audit/D/D.md`; re-read, not rerun).

**With gate faults (sampled; re-read, not rerun).** Adding independent, uniformly random two-ion Pauli faults at 0.17%
after every messenger and data contact gives about **109 silent errors per million** attempts for 60 pairs at 0.1% per
reading (108.6, standard error 0.13, in `readout-audit/G/rates60.csv`). That figure assumes a perfect check inside
each well, which catches 25.95% of attempts; no circuit for that check exists in the study, and its own faults are
left out.

**What the counts do not include.** Holds are not recovered: no retry or recovery after a hold has been worked out and
holds cost no time here. Releases with a detectable remaining syndrome are counted as releases, not repaired; for 60
pairs, 948 of the 1,102 such cases are not recognised by the next ideal cycle and 154 hold there.

### 4.4 Timing

- First study, 20 ms cycle: ten waves leave **144 µs** spare with a 35 µs gate slot, and run **351 µs** over with a
  200 µs slot (`edge28/slots/timing.csv`). The clock fits only with a fast gate.
- Second study, 22 ms cycle, 60 pairs in eleven waves: 12,951 + 11 × 775 + 3 × 160 = **21,956 µs**, leaving **44 µs**
  (this row is asserted by the study's verification program, which passed on 28 and 29 December). No retries,
  recovery or helper moves are priced in it. A cooling reserve 1% longer would alone cost 77.36 µs (1% of 7,736 µs).
- At least **74 of the 120** messenger contacts of this assignment cannot be made with two fixed helper ions, one at
  each end of a well (`uniform30/README.md`). Recounted for this release from `uniform30/clock/extended_links.csv`:
  74 of the 120 contacts use helper 2, 3 or 4 of the five, counting helpers 1 and 5 as the end helpers. The routing
  time this implies has not been estimated.

### 4.5 A worked example in the outer code: a confident wrong repair is worse than holding back

The inner [[8,3,3]] code in each of six wells with the 13 outer checks (rank 12) gives a [[48,6,9]] code. It is a
routine concatenation, two below the best known distance for these parameters (the public table gives a lower bound of
11 and an upper bound of 15 for [[48,6]] [38]). It is used here only as the setting; we make no claim about the code.

- There are 378 one-well syndromes and **59,535** two-well errors (15 well pairs × 63 × 63). Of these, **3,780** give
  exactly a one-well syndrome. Repeating the same perfect check cannot tell them apart from one-well errors. A correct
  location flag can veto them; a missed flag cannot.
- Counterexample (pins at wells 0 and 1): the whole-well logical labels [1,1,1,0,0,0] and [7,3,0,0,0,0] both give
  syndrome **574**. Repairing one as if it were the other leaves [6,2,1,0,0,0]: zero syndrome, not in the stabiliser
  group, touching three wells, smallest ion weight 12. So an automatic pair repair leaves an undetected three-well
  logical error. Syndrome 574 is not a one-well syndrome, so only the pair-repair rule chooses this correction.
- There are 1,260 undetected three-well errors, with smallest ion weight 9 (asserted in `edge28/algebra.py`).
- The counts are the same for both outer check sets that were tested. They are exact within the stated model of
  whole-well Pauli labels. All of this section was rerun for this release.

### 4.6 The decoder study, and a retired headline

The decoder study uses the typed-in rates of Section 3.1. Its counts are sampled, in 67,108,864 trials
(`edge28/results/variants.csv`).

- For the submitted check set: **3,731** wrong releases with automatic pair recovery (stated in `edge28/README.md`,
  item 4 of "Decoder findings"; from the two-GPU extension, replayed by two separate parties on 26 December, not rerun
  for this release), **2,211** when two-pin cases are held, and **89** with an extra hold on apparent one-well
  corrections that rest on exactly two set bits.
- For the signed check set: **1,208** and **76**.
- The holds trade wrong answers for withheld good ones: for the signed set the extra hold withholds **70,110** good
  results per 67,108,864 attempts (65,957,227 against 65,887,117). Counted as correct results per hour (each hold
  assumed to cost one 20 ms slot and then end), the two-pin hold alone gives 176,911.1; the extra hold gives 176,723.0
  and a one-bit repeat 176,723.3, essentially the same (rows `as_proposed`, `stop_low_weight` and `one_bit_fresh` of
  `edge28/results/variants.csv`). For the submitted set the same three figures are 176,911.1, 176,555.5 and 176,556.4.

**The retired headline.** Earlier summaries quoted "1.13 silent errors per million". That figure is the sampled count
76 of 67,108,864 above, in the typed-in model at 0.1% error per check bit. It should not be read as a hardware rate:
- Its exact expectation in the same model is **1.149 per million** attempts, and 76% of it (0.875 per million) comes
  from wrong releases with no flipped check reading at all (`check-rate-audit/`, rerun for this release).
- At 2% per check bit the same model gives **103.867 per million attempts**, or 135.777 per million releases, with
  23.50% of attempts held (same audit, rerun).
- At 50% warning coverage instead of 75% it rises to 3.40 per million (an audit of 26 December 2026; re-read from its
  report, which is not part of this release; not rerun).
- It counts *wrong releases* of an older model with no physical readout circuit. It is not a silent logical error rate
  of the circuit in Section 4.3, and it must not be set beside the 57 per million there.

## 5. How to judge such a memory

These rules are good practice in the field (Section 7). Each is tied here to a figure from this study.

| Rule | What this study shows |
|---|---|
| Count correct, usable results per hour, not error alone | For the signed set, the extra hold cuts wrong releases from 1,208 to 76 but withholds 70,110 good results per 67,108,864; correct results per hour fall from 176,911 (two-pin hold alone) to 176,723, the same as a one-bit repeat |
| Report error per attempt *and* per release | 103.867 per million attempts is 135.777 per million releases, with 23.50% held |
| Report holds and detectable releases next to silent errors | About 57 silent per million (60 pairs, 0.1%) comes with 16.7% to 16.8% holds and about 580 to 605 per million detectable releases |
| Give the comparison the same resources and the same noise | Not exercised by a comparison in this study; the hold and the repeat of Section 4.6 are compared at a stated cost per attempt (one slot per hold, one extra slot per repeat) |
| Turn features on one at a time | 3,731 (automatic repair), then 2,211 (two-pin hold), then 89 (extra hold) |
| Ask whether a number is a run or a budget | The 22 ms cycle of Section 4.4 is a sum of assigned times (21,956 µs), not a simulated cycle |
| Make the most important input twice as bad | 0.1% to 2% check-bit error (Section 4.6); the noise height law (Section 4.2) |
| Test dirty inputs and two faults, not only single faults | 0 of 185 single wrong readings are silent, but 68 of 17,020 pairs are |
| Use deliberate counterexamples | The syndrome-574 pair repair (Section 4.5) |

## 6. What failed, why, and what is missing

**What failed, in short.**
- The original electrodes cannot hold the messenger along its route (164 of 309 positions unstable).
- With enough electrodes the route is stable but stops at 60 µm, where the interaction is too weak for a gate.
- The 20 µm landing at 30 µm height works for the motion in this model, but the gate meets its goal only if the
  surface noise is lower than assumed, and the published height laws put that on either side of the line.
- The link carries a fault that only two-fault tests reveal, and it reaches the data through the correction record.
- The 22 ms clock has 44 µs left before any recovery, retry or routing time.
- An automatic pair repair in the outer code can leave an undetected three-well logical error.

**Missing tests, before any of this should be relied on.**
1. **The joint run of the gate and the arrival motion.** They were simulated separately. A run with the messenger's
   real arrival motion, the full set of crystal modes and the gate drive together is the real check of Section 4.2.
2. **A specialist's read.** Every check so far was made by an AI system checking another AI system.
3. Recovery after a hold, and its time cost.
4. The gate with faults inside the local check circuits, with correlated or biased readings, and with realistic
   reading errors instead of independent equal flips.
5. A listing of all 120 contacts with ion, light path and time, to see whether the 22 ms schedule survives routing.
6. Laser forces, carrier coupling and a 3D time-dependent crystal in the gate model.
7. A reading and reset of 99.993% fidelity inside 175 µs is assumed; the cited single-ion benchmark (99.99% at 145 µs
   average adaptive detection [49]) does not establish it for many ions read at once.

## 7. Related work

**Moving ions past stationary memory ions.** The idea of a moving "head" ion that visits stationary ions in an array of
microtraps goes back to Cirac and Zoller [1]; moving ions between trap zones by electrode voltages is the basis of the
QCCD architecture [2], and a gate between separated qubits using a shuttled ion was shown by Wan et al. [3]. The
closest work to this note is the drive-through gate of Hsu et al. [4], who propose entangling a continuously moving
communication ion with stationary memory ions and estimate a gate error of order 10⁻⁴ (closest trap distance 10 µm,
shuttling at 0.2 m/s). Their estimate does not include surface field noise. Memories with moving helper ions are
studied in Cyclone [5], in a 2 × L array of modules with shuttled helper modules [6], and with transport and heating
counted in the error-correction simulation in THeatA [7]; see also Moveless [8]. Neutral atoms as messengers between
ion chains [9] and between Rydberg-atom processors [10] have been proposed. A fault-tolerant parity readout on a
shuttling ion processor was shown by Hilder et al. [11], and a matter link between ion-trap modules by shuttling by
Akhtar et al. [12].

**Ions in separate wells.** Coulomb exchange between ions held in separate wells 40 to 54 µm apart has been measured,
at kHz rates [13, 14, 15]. Our 817 Hz at 60 µm (Section 4.1) is of the same kind.

**Wrong readings in distributed checks.** That faults on links between modules act as readout errors and combine into
hook errors is shown by Schmidt et al. [16]; that readout errors on pairwise measurements are equivalent to two data
errors, so that a code correcting every single data error can still fail on a single readout fault, by
Grans-Samuelsson et al. [17] (their Section II). Flags for
faults that spread [18], checks through very noisy networks [19], distributed ion-trap error correction with
verification pairs [20], Bell-measurement lattice surgery that keeps hook errors away from logical operators [21], and
counting of fault paths [22] are all published. The mechanism of Section 4.3 is therefore known in general.

**Surface field noise.** Distance scaling of about d⁻⁴ [23], an exponent of 3.79 ± 0.12 [24], and about d⁻²·⁶ with 1/f
frequency dependence [25] have been measured, and the field is reviewed in [26]. A recent trap design study models
heating at 25 to 35 µm for exponents 3, 3.5 and 4 [27]. The link from heating to gate error is standard [28].

**Outer codes over blocks.** Quantum Reed-Solomon codes are due to Grassl, Geiselmann and Beth [29]. Treating each
inner block as one symbol of an outer algebraic code over high-rate inner codes is the setting of Wills et al. [30].
Holding back rather than risking a wrong correction is the principle of abort and soft-output decoders [31, 32] and of
earlier post-selected schemes [33]; passing inner failures to the outer code as erasures is studied in [34, 35, 36];
outer checks over many inner patches in [37].

**Evaluation.** Reporting logical error on accepted runs together with the acceptance rate is standard in
post-selection work [39, 40, 41, 42]; raw and post-selected figures side by side are given for example by Evered et
al. [43] (a CZ gate at 99.854(4)%, 99.941(3)% after loss post-selection). Frameworks that separate correction from
filtering and price the acceptance overhead are [44, 45], and benchmarking recommendations are in [46, 47, 48].

The bundled study guides (`edge28/README.md`, `uniform30/README.md`, `uniform30/clock/README.md`) also cite [49] to
[55] for sub-steps measured in other devices.

## 8. What we found no earlier statement of

Two separate prior-art readings were made on 28 December 2026 (arXiv, open full texts, OpenAlex and Zenodo; no
paywalled sources). A search can find close work; it cannot show that something is new. With that limit:
- We found no earlier statement of the exhaustive fault counts for this readout circuit (0 of 185, 68 of 17,020 and
  440 of 1,038,220 silent at 60 pairs) or of the frame mechanism worked through for this particular link.
- We found no earlier statement of a field-noise requirement at 30 µm for a messenger-edge gate, with the height-law
  thresholds of Section 4.2. The underlying noise measurements are published [23, 24, 25].
- We found no earlier statement of the 60.22 µm stand-off and 817 Hz figure for this electrode set, of the 22 ms
  schedule with 44 µs left, or of the 3,780-of-59,535 count and the syndrome-574 example. The last two are expected
  for a routine construction and are offered only as worked examples.
- The evaluation rules of Section 5 are each practised in the field. We found no earlier list that puts them together,
  each tied to a failure from one project.

## 9. Contributions

- **Steven Joseph Johnson** directed the work, chose among the proposals at each step, and publishes this note. He
  answers for it.
- **Codex** (OpenAI) made the project's reports and both simulation studies, and wrote their programs. The
  specifications the studies tested were supplied to Codex; the records available do not say who wrote them. The
  files do not record which Codex model was used.
- **Codex** made the audits of 26 December 2026 (the readout-fault audit with its signed stabiliser simulation and
  gate-fault run, the decoder sensitivity audit, and the clock and error-chain arithmetic).
- **Claude** (Anthropic) wrote the reviews of the project. **Claude (Opus 5.5)** made the double checks of
  28 December 2026 (the reruns on the archived software, the independent readout-fault counter, the outer-code
  recount), wrote this note and assembled this release, including the reference checks of 29 December 2026.
- Of the two prior-art readings of 28 December, one was made in a Codex project (its report does not name the model)
  and one by Claude (Opus 5.5).
- Because AI systems checked AI systems almost throughout, the checks are not independent of AI error. No specialist
  has read this note yet.

## 10. Data and programs

Fingerprints of every file are in [SHA256SUMS.txt](SHA256SUMS.txt).

| Folder | What it is | Note section |
|---|---|---|
| `edge28/` | the first study (28-ion edge, 50 µm): its guide `README.md`, its programs, `results/`, `slots/`, `motion/`, its own `verify.py` and `SHA256SUMS` | 4.1, 4.4, 4.5, 4.6 |
| `uniform30/` | the second study (uniform 30 µm): guide, programs, `results/`, `trap/`, `modes/`, `clock/` (the readout-fault enumeration), its own `verify.py` and `SHA256SUMS` | 4.2, 4.3, 4.4 |
| `check-rate-audit/` | the 26 December audit of the decoder rates, with its program `audit.py` and inputs | 4.6 |
| `readout-audit/` | tables and reports of the 26 December readout-fault audit (second method for Section 4.3, and the gate-fault run) | 4.3 |
| `independent-checks/` | the 28 December checks: `t3_third_way.py` (readout-fault counter), `t7_check.py` (outer code), `csvdiff.py` (numeric comparison of CSV files) | 4.3, 4.5 |
| `verify_release.py`, `verify-expected/` | the release's verify step and the printed outputs recorded for it | all |

**Changes made for this release** (the originals are kept unchanged elsewhere):
- `edge28/verify.py` and `uniform30/verify.py`: one line each is replaced by a comment. The line compared
  `submitted.py` with the code block in `spec.md`, the specification handed to the study, which is not released
  (it carries figures the study itself corrected). Everything else in both programs is unchanged.
- `edge28/SHA256SUMS` and `uniform30/SHA256SUMS` list the released files with their release fingerprints (only
  `verify.py` differs from the archive). The archived lists are kept as `SHA256SUMS.archived`; they also name the
  three files that are not released.
- `independent-checks/t3_third_way.py`: one line is corrected (`cnt[k]['S']` to `cnt['S']` in the summary line of
  the optional `--triples` mode, which stopped with an error after printing its counts). The counts it prints are
  unchanged.
- `readout-audit/RESULTS.md`: its last text line (before the appendix) linked to two files that are not released,
  because they carry private folder paths, and labelled the audit as unpublished, as it then was. In the release
  copy that line is replaced by a dated note saying the links were removed. Nothing else in the file is changed.

**Left out, and why:**
- `spec.md` in both studies: the specifications handed to the studies; they carry uncorrected figures.
- `Report.pdf` and `report.py` in both studies: the summaries print the retired "1.13 per million" as a rate, and
  their metadata carries a private author line.
- `Archive.zip` of the first study: a zipped duplicate of the loose files, with 72 of its 147 entries Mac bookkeeping
  files.
- All 24 programs of the readout audit and four of its text files (`RUN.md`, `E/E.md`, `gate.md.in`,
  `report.md.in`): 28 files, 11 of them with private folder paths. Every one of its programs reads the audit's work
  order (not released) or imports a program that does, so none can be rerun from this release. Its tables and reports are released; the independent counter in `independent-checks/` reruns the
  counts.
- The six-block study of Section 2, the 26 December audit reports quoted as "re-read", and all work orders, prompts and
  chat records.

## How to verify

```
python -B verify_release.py            # about one minute
python -B verify_release.py --triples  # adds the 1,038,220 three-reading faults, about 2.5 more minutes
python -B verify_release.py --rebuild  # adds both studies' full rebuilds, several more minutes
```

It needs Python 3.12 or newer with NumPy, works on a temporary copy, and compares each program's printed output with
the output recorded in `verify-expected/`. Each study can also be checked on its own, as its guide says
(`python -B verify.py --check-hashes` in `edge28/`, `python -B verify.py --hashes` in `uniform30/`). The archived
runs used Python 3.12 and NumPy 2.3.5.

**Rerun by `verify_release.py`** (passed on 29 December 2026 with Python 3.12.10 and NumPy 2.5.5): every stored
result that the two studies' verifiers assert (among them 164 of 309, 1,696, 1,897 and 2,001 of 2,001, the CPU
replay of the decoder records with the two-pin hold, the 89 and 76 wrong releases, the 20 and 38 look-alike
patterns, 20.039 µm, 2.845 V, 0.0159 to 0.0161 quanta, 1 of 13 and 0 of 13 partners, the 21,956 µs clock row); the
decoder-rate audit (1.149 and 103.867 per million, 135.777 per million releases, 23.50% held); all readout-fault
counts and rates of Section 4.3 through two readings, and with `--triples` the 440 of 1,038,220 and 56.99 per million;
and all outer-code counts of Section 4.5. With `--rebuild`, both studies' simulations are regenerated and each
study's own `verify.py --rebuild` checks the results against the archive (60.221 µm, 817.28 Hz, the gate errors and
the noise limits of Section 4.2); this passed on 29 December 2026 in about nine minutes. After that,
`verify_release.py` also prints a rough comparison of every rebuilt CSV file with the released one: 26 and 40 files
came back byte-identical. Its "largest relative change" figure is crude: it divides by values that can be near zero,
and it calls files with changed layout or text "not comparable". Those lines were not looked into for this release,
and the pass rests on the studies' own checks.

**Only re-read for this release:** the 3,731 wrong releases (two-GPU extension); the 70,110 withheld results and the
correct-per-hour figures (read from `edge28/results/variants.csv`); the four gate errors of Section 4.2 (read from
`uniform30/results/all_positions.csv`, which the verifier fingerprints); the gate-fault run (109 per million, 25.95%);
the 37,895 orders; the 3.40 per million at 50% warning coverage; the 77.20% and 30.35%, 1,103 and 11 wrong, and 4,168 unresolved of Section 2; the 74 of 120
contacts (recounted by hand from the contact table).

## References

All links were opened on 29 December 2026. arXiv records were read through the arXiv interface; the sentences and
figures quoted from papers were checked in their full texts on arXiv. Journal versions behind a paywall were not read;
for them the bibliographic data come from the publisher's DOI record.

1. J. I. Cirac and P. Zoller, "A scalable quantum computer with ions in an array of microtraps", Nature 404, 579-581 (2000). https://doi.org/10.1038/35007021 (paywalled; not read).
2. D. Kielpinski, C. Monroe and D. J. Wineland, "Architecture for a large-scale ion-trap quantum computer", Nature 417, 709-711 (2002). https://doi.org/10.1038/nature00784 (paywalled; not read).
3. Y. Wan, D. Kienzler, S. D. Erickson, K. H. Mayer et al. (12 authors, last D. Leibfried), "Quantum gate teleportation between separated qubits in a trapped-ion processor", arXiv:1902.02891 (2019), https://arxiv.org/abs/1902.02891; published as "Quantum gate teleportation between separated zones of a trapped-ion processor", Science 364, 875 (2019).
4. T. Hsu, W.-H. Png, K.-T. Lin, M.-S. Chang and G.-D. Lin, "Drive-Through Quantum Gate: Non-Stop Entangling a Mobile Ion Qubit with a Stationary One", arXiv:2601.16537 (2026). https://arxiv.org/abs/2601.16537
5. S. Khan, A. Anand, K. R. Brown and J. M. Baker, "Cyclone: Designing Efficient and Highly Parallel QCCD Architectural Codesigns for Fault Tolerant Quantum Memory", arXiv:2511.15910 (2025). https://arxiv.org/abs/2511.15910
6. E. Tham, M. Ye, I. Khait, J. Gamble and N. Delfosse, "Distributed fault-tolerant quantum memories over a 2xL array of qubit modules", arXiv:2508.01879 (2025). https://arxiv.org/abs/2508.01879
7. E. Ishikawa, N. Hirai, K. Miyanishi, H. Ebi et al. (11 authors, last S. Nishio), "THeatA: Transport- and Heating-aware QEC simulation with Cooling Strategies for QCCD Trapped-Ion Systems", arXiv:2611.30676 (2026). https://arxiv.org/abs/2611.30676
8. S. Khan, S. Vittal, K. Brown and J. Baker, "Moveless: Minimizing Overhead on QCCDs via Versatile Execution and Low Excess Shuttling", arXiv:2508.03914 (2025). https://arxiv.org/abs/2508.03914
9. S. Kotochigova, S. Gupta and B. Blinov, "Neutral Atoms in Optical Tweezers as Messenger Qubits for Scaling up a Trapped Ion Quantum Computer", arXiv:2501.04223 (2025). https://arxiv.org/abs/2501.04223
10. I. V. Dudinets, S. S. Straupe, A. K. Fedorov and O. V. Lychkovskiy, "All-to-all connectivity of Rydberg-atom-based quantum processors with messenger qubits", arXiv:2504.05087 (2025); Phys. Rev. A 113, 062602 (2026). https://arxiv.org/abs/2504.05087
11. J. Hilder, D. Pijn, O. Onishchenko, A. Stahl et al. (10 authors, last U. Poschinger), "Fault-tolerant parity readout on a shuttling-based trapped-ion quantum computer", Phys. Rev. X 12, 011032 (2022), arXiv:2107.06368. https://arxiv.org/abs/2107.06368
12. M. Akhtar, F. Bonus, F. R. Lebrun-Gallagher, N. I. Johnson et al. (10 authors, last W. K. Hensinger), "A high-fidelity quantum matter-link between ion-trap microchip modules", Nature Communications 14, 531 (2023), arXiv:2203.14062. https://arxiv.org/abs/2203.14062
13. K. R. Brown, C. Ospelkaus, Y. Colombe, A. C. Wilson, D. Leibfried and D. J. Wineland, "Coupled quantized mechanical oscillators", Nature 471, 196-199 (2011), arXiv:1011.0473. https://arxiv.org/abs/1011.0473
14. M. Harlander, R. Lechner, M. Brownnutt, R. Blatt and W. Hänsel, "Trapped-ion antennae for the transmission of quantum information", Nature 471, 200 (2011), arXiv:1011.3639. https://arxiv.org/abs/1011.3639
15. A. C. Wilson, Y. Colombe, K. R. Brown, E. Knill, D. Leibfried and D. J. Wineland, "Tunable spin-spin interactions and entanglement of ions in separate potential wells", Nature 512, 57-60 (2014), arXiv:1407.5127. https://arxiv.org/abs/1407.5127
16. M. Schmidt, M. Moureau, B. Rodatz, B. Poór, E. Mounzer and L. Grans-Samuelsson, "Resource-adaptive distributed fault tolerance with very noisy Bell pairs", arXiv:2609.03048 (2026). https://arxiv.org/abs/2609.03048
17. L. Grans-Samuelsson, D. Aasen and P. Bonderson, "A fault-tolerant pairwise measurement-based code on eight qubits", arXiv:2409.13681 (2024). https://arxiv.org/abs/2409.13681
18. R. Chao and B. W. Reichardt, "Quantum error correction with only two extra qubits", Phys. Rev. Lett. 121, 050502 (2018), arXiv:1705.02329. https://arxiv.org/abs/1705.02329
19. N. H. Nickerson, Y. Li and S. C. Benjamin, "Topological quantum computing with a very noisy network and local error rates approaching one percent", Nature Communications 4, 1756 (2013), arXiv:1211.2217. https://arxiv.org/abs/1211.2217
20. D. K. L. Oi, S. J. Devitt and L. C. L. Hollenberg, "Scalable error correction in distributed ion trap computers", Phys. Rev. A 74, 052313 (2006), arXiv:quant-ph/0606226. https://arxiv.org/abs/quant-ph/0606226
21. T. H. Haug, T. Hillmann, A. F. Kockum and R. Van Laer, "Lattice surgery with Bell measurements: Modular fault-tolerant quantum computation at low entanglement cost", arXiv:2510.13541 (2025). https://arxiv.org/abs/2510.13541
22. A. Kukliansky and B. Lackey, "Quantum Circuit Tensors and Enumerators with Applications to Quantum Fault Tolerance", arXiv:2405.19643 (2024). https://arxiv.org/abs/2405.19643
23. J. A. Sedlacek, A. Greene, J. Stuart, R. McConnell, C. D. Bruzewicz, J. M. Sage and J. Chiaverini, "Distance scaling of electric-field noise in a surface-electrode ion trap", Phys. Rev. A 97, 020302 (2018), arXiv:1712.00188. https://arxiv.org/abs/1712.00188
24. I. A. Boldin, A. Kraft and C. Wunderlich, "Measuring anomalous heating in a planar ion trap with variable ion-surface separation", Phys. Rev. Lett. 120, 023201 (2018), arXiv:1708.03147. https://arxiv.org/abs/1708.03147
25. D. An, C. Matthiesen, E. Urban and H. Häffner, "Distance scaling and polarization of electric-field noise in a surface ion trap", Phys. Rev. A 100, 063405 (2019), arXiv:1906.06489. https://arxiv.org/abs/1906.06489
26. M. Brownnutt, M. Kumph, P. Rabl and R. Blatt, "Ion-trap measurements of electric-field noise near surfaces", Rev. Mod. Phys. 87, 1419-1482 (2015), arXiv:1409.6572. https://arxiv.org/abs/1409.6572
27. N. Archa, Abhinand P, A. Shabeeb and N. Kumar, "Design and Finite-Element Analysis of a New Inclined Blade-Electrode Architecture for Trapped-Ion Quantum Information Processing", arXiv:2609.12662 (2026). https://arxiv.org/abs/2609.12662
28. C. J. Ballance, T. P. Harty, N. M. Linke, M. A. Sepiol and D. M. Lucas, "High-fidelity quantum logic gates using trapped-ion hyperfine qubits", Phys. Rev. Lett. 117, 060504 (2016), arXiv:1512.04600. https://arxiv.org/abs/1512.04600
29. M. Grassl, W. Geiselmann and T. Beth, "Quantum Reed-Solomon Codes", in Applied Algebra, Algebraic Algorithms and Error-Correcting Codes (AAECC-13), Lecture Notes in Computer Science 1719, 231-244 (1999), arXiv:quant-ph/9910059. https://arxiv.org/abs/quant-ph/9910059
30. A. Wills, M. E. Beverland, L. S. Bishop, J. M. Gambetta, P. Rall, V. Siddhu and A. W. Cross, "Concatenating Algebraic Codes over High-Rate Quantum LDPC Codes", arXiv:2605.21898 (2026). https://arxiv.org/abs/2605.21898
31. S. C. Smith, B. J. Brown and S. D. Bartlett, "Mitigating errors in logical qubits", Communications Physics 7, 386 (2024), arXiv:2405.03766. https://arxiv.org/abs/2405.03766
32. N. Meister, C. A. Pattison and J. Preskill, "Efficient soft-output decoders for the surface code", arXiv:2405.07433 (2024). https://arxiv.org/abs/2405.07433
33. E. Knill, "Quantum Computing with Very Noisy Devices", arXiv:quant-ph/0410199 (2004), https://arxiv.org/abs/quant-ph/0410199; published as "Quantum computing with realistically noisy devices", Nature 434, 39-44 (2005).
34. Y. Wu, S. Kolkowitz, S. Puri and J. D. Thompson, "Erasure conversion for fault-tolerant quantum computing in alkaline earth Rydberg atom arrays", Nature Communications 13, 4657 (2022), arXiv:2201.03540. https://arxiv.org/abs/2201.03540
35. Z. Li, I. Kim and P. Hayden, "Concatenation Schemes for Topological Fault-tolerant Quantum Error Correction", Quantum 7, 1089 (2023), arXiv:2209.09390. https://arxiv.org/abs/2209.09390
36. Z. Li, L.-J. Xing and X.-M. Wang, "A family of asymptotically good quantum codes based on code concatenation", arXiv:0901.0042 (2008). https://arxiv.org/abs/0901.0042
37. C. Gidney, M. Newman, P. Brooks and C. Jones, "Yoked surface codes", arXiv:2312.04522 (2023). https://arxiv.org/abs/2312.04522
38. M. Grassl, "Bounds on the minimum distance of quantum codes", online table, https://www.codetables.de/ (consulted 25 and 28 December 2026; site opened again 29 December 2026).
39. S.-H. Lee, L. H. English and S. D. Bartlett, "Efficient Post-Selection for General Quantum LDPC Codes", npj Quantum Information 12, 96 (2026), arXiv:2510.05795. https://arxiv.org/abs/2510.05795
40. H. Xie, N. Yoshioka, K. Tsubouchi and Y. Li, "Simple, Efficient, and Generic Post-Selection Decoding for qLDPC Codes", Phys. Rev. Lett. 137, 110601 (2026), arXiv:2601.17757. https://arxiv.org/abs/2601.17757
41. T. Haug, A. Canabarro and L. Aolita, "Machine-learned syndrome post-selection for reliable quantum error correction", arXiv:2607.19563 (2026). https://arxiv.org/abs/2607.19563
42. B. W. Reichardt, D. Aasen and R. Chao, "Fire and ice: Partially fault-tolerant quantum computing with selective state filtering", arXiv:2605.15344 (2026). https://arxiv.org/abs/2605.15344
43. S. J. Evered, M. Xu, S. H. Li, A. A. Geim et al. (12 authors, last M. D. Lukin), "High-fidelity entangling gates and nonlocal circuits with neutral atoms", arXiv:2604.25987 (2026). https://arxiv.org/abs/2604.25987
44. T. Lee, "QHOME-RETROFIT: A Branch-Resolved Diagnostic Framework for Logical-State Maintenance in Published Quantum Error-Correction Experiments", Zenodo preprint (2026), https://doi.org/10.5281/zenodo.21054166 (all versions; record 10.5281/zenodo.21054167).
45. M. W. Perry Walshe, "Syndrome-Consistency Gating for Quantum Error Correction: Decoder-Independent Hardware Validation Across IBM and Rigetti", Zenodo preprint (2026), https://doi.org/10.5281/zenodo.19037293 (all versions; record 10.5281/zenodo.19047999).
46. J. M. Lorenz, T. Monz, J. Eisert, D. Reitzner et al. (14 authors), "Systematic benchmarking of quantum computers: status and recommendations", arXiv:2503.04905 (2025). https://arxiv.org/abs/2503.04905
47. A. Hashim, L. B. Nguyen, N. Goss, B. Marinelli et al. (19 authors, last R. Blume-Kohout), "A Practical Introduction to Benchmarking and Characterization of Quantum Computers", PRX Quantum 6, 030202 (2025), arXiv:2408.12064. https://arxiv.org/abs/2408.12064
48. A. C. Hoyt, C. Wu, S. Kan, S. Garner et al. (11 authors, last S. Stein), "Decoder Model Compatibility Provides Information beyond the Logical Gap under Drifting and Correlated Quantum Noise", arXiv:2609.29018 (2026). https://arxiv.org/abs/2609.29018
49. A. H. Myerson, D. J. Szwer, S. C. Webster, D. T. C. Allcock et al. (10 authors, last D. M. Lucas), "High-fidelity readout of trapped-ion qubits", Phys. Rev. Lett. 100, 200502 (2008), arXiv:0802.1684. https://arxiv.org/abs/0802.1684 (cited in the bundled guides as PubMed 18518518).
50. C. Mordini, A. Ricci Vasquez, Y. Motohashi, M. Müller et al. (9 authors, last J. P. Home), "Multi-zone trapped-ion qubit control in an integrated photonics QCCD device", arXiv:2401.18056 (2024); Phys. Rev. X 15, 011040 (2025). https://arxiv.org/abs/2401.18056
51. R. Bowler, J. Gaebler, Y. Lin, T. R. Tan et al. (9 authors, last D. J. Wineland), "Coherent Diabatic Ion Transport and Separation in a Multi-Zone Trap Array", Phys. Rev. Lett. 109, 080502 (2012), arXiv:1206.0780. https://arxiv.org/abs/1206.0780
52. M. Valentini, M. W. van Mourik, F. Butt, J. Wahl et al. (15 authors, last P. Schindler), "Demonstration of two-dimensional connectivity for a scalable error-corrected ion-trap quantum processor architecture", arXiv:2406.02406 (2024). https://arxiv.org/abs/2406.02406
53. R. J. Epstein, S. Seidelin, D. Leibfried, J. H. Wesenberg et al. (16 authors, last D. J. Wineland), "Simplified motional heating rate measurements of trapped ions", Phys. Rev. A 76, 033411 (2007), arXiv:0707.1528. https://arxiv.org/abs/0707.1528
54. A. E. Webb, S. C. Webster, S. Collingbourne, D. Bretaud et al. (8 authors, last W. K. Hensinger), "Resilient entanglement gates for trapped ions", Phys. Rev. Lett. 121, 180501 (2018), arXiv:1805.07351. https://arxiv.org/abs/1805.07351
55. S. Saner, O. Băzăvan, M. Minder, P. Drmota, D. J. Webb, G. Araneda, R. Srinivas and D. M. Lucas, "Breaking the Entangling Gate Speed Limit for Trapped-Ion Qubits Using a Phase-Stable Standing Wave", Phys. Rev. Lett. 131, 220601 (2023). https://pubmed.ncbi.nlm.nih.gov/38101375/ (abstract record; the journal version is paywalled and was not read).
