# VQE Ansatz Comparison

| Ansatz | Avg error (mHa) | Avg iterations |
|---|---|---|
| ansatz_1_su2_reps2 | 3.870e-07 | 1333 |
| ansatz_2_su2_linear_reps3 | 1.009e-06 | 2156 |

Both ansatzes converge to within chemical accuracy (1.6 mHa), with errors near the simulator's numerical floor (~1e-7 mHa), so accuracy does not distinguish them. **ansatz_1_su2_reps2** converges in fewer iterations on average (~1.6x fewer than the other ansatz) -- expected, since it has fewer variational parameters/entangling layers to optimize over. **ansatz_1_su2_reps2** had the lower average error, though both are far below the 1.6 mHa bar and the difference is not meaningful at this precision.
