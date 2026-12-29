# Job B — physical check and reported readings

Both F1 and F2 hold for the recorded frame under the conventions below. A wrong digit alone cannot change an ion's physical state. The data gates deposit a by-product fixed by the *actual* link outcomes. A wrong report means the controller removes or tracks the *wrong* by-product. Raw helper parity for that row is unchanged by the bad messenger report. Subsequent **frame-adjusted** values change when the discrepancy anticommutes with a later check. A wrong helper report reverses only its row's recorded value.

## What ran

From this directory run `python -B .\circuit.py`, with Python 3.7 or newer, assertions enabled. Only the Python standard library and the supplied P3 order are used. The program sets BelowNormal on Windows and writes `channel.csv`. It ran in a single thread. No original program, result, or external source entered this calculation.

| Test across all 13 checks | Cases | Result |
|---|---:|---|
| Single messenger flip | 104 | 104 unchanged own parities and correct suffix errors |
| Single helper flip | 65 | 65 reversed own parities with no data discrepancy |
| Single messenger flip on a repeated row | 208 | 208 disagreements |
| Single helper flip on a repeated row | 65 | 65 reversed own parities with no data discrepancy |
| One flipped messenger in each copy of the same link | 208 | 208 agreements, all with the same suffix as a single-copy error |

The repeated tests treat each row in turn as repeated to verify the mechanism, independent of any schedule. There are 650 fault placements. The first two rows cover all 169 basic readings. Identical pair members are distinct placements.

## Circuit conventions and derivation

Helpers begin in |+⟩. Each messenger pair begins in (|00⟩+|11⟩)/√2. Helpers control CNOTs on their own messengers, which are read in Z. Each helper controls its well's unsigned tensor product of X, Y and Z factors, then is measured in X. The stored check sign is applied to the reported parity. These are conventions consistent with the order's description of the joint state and by-product. Preparation states, gate phases, measurement bases and physical feed-forward circuitry were not fully specified there. Repetition uses fresh pairs on the same helpers before data contacts. We test classical report inversions with no change to gate execution. Hardware is untested.

Write Pⱼ for the well operator at path position j, P for their product. Measuring the messengers projects adjacent helper bits onto a fixed XOR sⱼ. This leaves the five helpers in (|b⟩+|complement b⟩)/√2, with b₀=0 and bⱼ₊₁=bⱼ XOR sⱼ. Rechecking the same parities gives the same signs in this ideal circuit while each new pair's individual bits remain random.

Define B(s)=∏ Pⱼ^bⱼ. The two branches apply B(s) and B(s)P. For X readout bits h of parity m, the unnormalized data output is proportional to

    (−1)^(h·b) B(s) [I+(−1)^m P] |ψ⟩.

Thus m measures the unsigned P and the signed check bit is m XOR the stored minus bit. The factor in front of B(s) is a global phase. The recorded correction is B(s_reported), so the residual in the controller's frame is B(s_reported) B(s_actual). Flipping link c inverts bⱼ exactly for j>c, leaving the product of those Pⱼ. Choosing the complementary branch changes this by P only, a phase after projection. A single flipped helper report changes m alone. Two flipped bits in one messenger pair leave its XOR unchanged. Matching bad signs in both copies pass the equality test. A flip cannot retrospectively change earlier check results. For later checks we assume the listed serial order of data contacts and use the recorded frame when interpreting the values.

## Independent simulation check

The simulator uses signed binary stabilizer rows with powers of i and affine signs. It acts on 48 data ions maximally entangled with 48 untouched references, five helpers and eight or sixteen messengers. The reference ions are a mathematical device. The resulting conditional state specifies the complete operation on arbitrary inputs by the state–channel correspondence. For each measurement with two possible outcomes a fresh binary variable tracks both branches. Deterministic readings are solved from the stabilizers. Every branch on this input has the same probability. There are 8,192 branches per ordinary check and 131,072 per repeated check. For a particular input some branches may have zero weight.

The simulator checks the true parity against P on data and P-transpose on references. After an honest correction the joint data/reference stabilizers match an ideal projection. Each reported inversion is applied to the corresponding individual outcome. With no physical feedback it is equivalent to apply this change to the stored bit after the circuit. A binary linear solve recovers both possible data-only Pauli discrepancies from the changed stabilizer signs (rank 95 in 96 columns), **before** comparing with the proposed suffix. Both solutions must differ by P. All resulting later check reversals are checked against the actual difference in the two recorded frames.

In `channel.csv`, M1.0.0 means copy 1, step 0, messenger 0. H0 means helper at path position 0. A and B are equivalent solutions displayed as well 0 through 5 in physical order. For a helper flip they are identity and the measured check. The final column lists all checks that would reverse **if later**. Intersect it with the actual suffix of a schedule. Disagreements immediately hold and have no selected correction.

