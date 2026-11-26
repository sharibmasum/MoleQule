# VQE Ansatz Comparison: Full H2 + LiH Bond-Length Scan

Extends quantum/ANSATZ_COMPARISON.md (MOLEQ-14, H2 only, one bond length) to the full bond-length scan for both molecules (MOLEQ-29). Chemical accuracy bar: **1.6 mHa**.

## H2

| Ansatz | Qubits | Params | Gates | 2Q gates | Depth | Pass rate | Avg error (mHa) | Avg iters |
|---|---|---|---|---|---|---|---|---|
| ansatz_1_su2_reps2 | 4 | 24 | 31 | 6 | 11 | 25/30 | 0.981 | 58.3 |
| ansatz_2_su2_linear_reps3 | 4 | 32 | 43 | 9 | 16 | 30/30 | 0.000 | 59.0 |

## LiH

| Ansatz | Qubits | Params | Gates | 2Q gates | Depth | Pass rate | Avg error (mHa) | Avg iters |
|---|---|---|---|---|---|---|---|---|
| ansatz_1_su2_reps2 | 12 | 72 | 100 | 22 | 19 | 0/27 | 21.853 | 126.4 |
| ansatz_2_su2_linear_reps3 | 12 | 96 | 133 | 33 | 24 | 0/27 | 18.242 | 194.5 |

## Does "ansatz_1 converges faster" still hold at 12 qubits?

**Yes, the ranking holds.** `ansatz_1_su2_reps2` converges in fewer iterations on average than `ansatz_2_su2_linear_reps3` on both H2 (4 qubits) and LiH (12 qubits). It also has fewer parameters and a shallower circuit in both cases, so the ranking is consistent with circuit cost, not just a coincidence of this ansatz pair.

**Neither ansatz reaches chemical accuracy on LiH** (best observed error 3.57 mHa, vs the 1.6 mHa bar, across 27 (bond length, seed) runs each). MOLEQ-28 found the same expressibility ceiling testing circuit depth 2-6 and every efficient_su2 entanglement pattern, and switched that script's ansatz to UCCSD instead (quantum/data/vqe_bond_scan_results.json). This script keeps comparing the original two efficient_su2 ansatzes against each other, as MOLEQ-29 asks, on convergence speed and circuit cost -- not against the 1.6 mHa bar, which this ansatz family cannot clear on LiH regardless of which of the two is picked. Reported honestly rather than hidden, per MOLEQ-28/30's gotchas.
