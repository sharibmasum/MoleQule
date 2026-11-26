# VQE Optimizer & Restart Strategy Comparison

Comparison of `COBYLA` vs `L-BFGS-B` across H2 bond lengths and LiH (chemical accuracy bar: **1.6 mHa**).

| Benchmark | Qubits | Optimizer | Pass Rate | Avg Error (mHa) | Max Error (mHa) | Avg Evals | Avg Time (s) |
|---|---|---|---|---|---|---|---|
| H2_0.50A | 4 | COBYLA | 3/3 | 0.710 | 1.189 | 2000 | 111.7 |
| H2_0.50A | 4 | L-BFGS-B | 3/3 | 0.000 | 0.000 | 1308 | 68.5 |
| H2_0.735A_eq | 4 | COBYLA | 3/3 | 0.001 | 0.003 | 2000 | 125.6 |
| H2_0.735A_eq | 4 | L-BFGS-B | 3/3 | 0.000 | 0.000 | 1375 | 74.2 |
| H2_1.50A | 4 | COBYLA | 3/3 | 0.000 | 0.000 | 639 | 111.4 |
| H2_1.50A | 4 | L-BFGS-B | 3/3 | 0.000 | 0.000 | 1300 | 65.6 |
| H2_2.50A_dissoc | 4 | COBYLA | 0/3 | 2.188 | 2.188 | 977 | 138.7 |
| H2_2.50A_dissoc | 4 | L-BFGS-B | 2/3 | 0.729 | 2.188 | 2092 | 81.3 |
| LiH_1.60A_eq | 12 | COBYLA | 0/2 | 245.165 | 271.208 | 150 | 22.4 |
| LiH_1.60A_eq | 12 | L-BFGS-B | 0/2 | 20.460 | 20.460 | 3283 | 359.8 |
| LiH_2.50A_stretch | 12 | COBYLA | 0/2 | 239.441 | 264.721 | 150 | 18.2 |
| LiH_2.50A_stretch | 12 | L-BFGS-B | 0/2 | 52.850 | 52.850 | 2401 | 347.4 |

## Points Failing Chemical Accuracy (1.6 mHa)

- **H2_2.50A_dissoc (COBYLA)**: 0/3 seeds passed (max error: 2.188 mHa).
- **H2_2.50A_dissoc (L-BFGS-B)**: 2/3 seeds passed (max error: 2.188 mHa).
- **LiH_1.60A_eq (COBYLA)**: 0/2 seeds passed (max error: 271.208 mHa).
- **LiH_1.60A_eq (L-BFGS-B)**: 0/2 seeds passed (max error: 20.460 mHa).
- **LiH_2.50A_stretch (COBYLA)**: 0/2 seeds passed (max error: 264.721 mHa).
- **LiH_2.50A_stretch (L-BFGS-B)**: 0/2 seeds passed (max error: 52.850 mHa).

## Takeaways

- **L-BFGS-B vs COBYLA:** `L-BFGS-B` is substantially more accurate and faster in wall-clock time on the noiseless statevector landscapes tested here. Across `H2_0.50A`, `H2_0.735A_eq`, and `H2_1.50A`, `L-BFGS-B` achieved `0.000 mHa` error on all seeds in `65.6s–74.2s` average time, whereas `COBYLA` took `111.4s–125.6s` on average and hit the `2000`-evaluation cap on `H2_0.50A` and `H2_0.735A_eq`. Near dissociation (`H2_2.50A_dissoc`), `COBYLA` failed `0/3` seeds (`2.188 mHa` error) while `L-BFGS-B` succeeded on `2/3` seeds (`0.729 mHa` average error). On 12-qubit `LiH` (`1.60A_eq` and `2.50A_stretch`), neither optimizer reached chemical accuracy under the capped runtime budget, but `L-BFGS-B` got much closer (`20.460 mHa` and `52.850 mHa` average errors) than `COBYLA` (`245.165 mHa` and `239.441 mHa` average errors, which terminated early at the 150-iteration cap in `18.2s–22.4s`).

- **Restart Strategy Notes:** For 4-qubit H2, `n_starts=16` with the default narrow/wide restart mix (`narrow_every=4`) was sufficient for `L-BFGS-B` across compressed, equilibrium, and `1.50A` geometries, though `H2_2.50A_dissoc` still showed occasional local-minimum trapping (1/3 seeds for `L-BFGS-B`, 3/3 seeds for `COBYLA`), indicating that stretched bond lengths benefit from additional restarts or a chemistry-aware ansatz (`efficient_su2` explores unphysical states). For 12-qubit LiH, runs were capped at `n_starts=4`, `maxiter=150`, and 2 seeds (`[42, 100]`) to keep single-core `StatevectorEstimator` runtimes practical (~347s–360s per seed for `L-BFGS-B`), leaving chemical accuracy on LiH out of reach without further restarts/iterations or active-space/qubit reduction. Finally, `python -m quantum.run_pipeline` was verified across all 20 H2 seeds (`0`–`19`), with every seed matching the FCI reference (`-1.13730604 Ha`) to within `~10^-11` to `10^-9` Ha (`<< 1.6e-3` Ha), confirming zero regression.