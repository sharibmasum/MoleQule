# ADAPT-VQE fallback (`AA-02`, PRD FR-33)

Built because Gate P2-3 triggered for H₄ and H₆ (see `docs/strong-correlation-benchmark.md`). Accuracy claims here are simulator results vs. exact FCI at 1.6 mHa, **not** hardware advantage (PRD §3).

## What it is
- `quantum/adapt_vqe.py` — `run_adapt_vqe(qubit_op, n_orbitals, n_electrons, grad_tol, max_operators)`.
- **Pool:** UCCSD's own single/double excitations (`UCCSD(...).operators`, Jordan-Wigner): 26 operators for H₄, 117 for H₆. Each is Hermitian, applied as `exp(-iθA)`.
- **Loop:** measure `dE/dθ` of every pool operator at the current state (`-2 Im<Aψ|Hψ>`), append the largest-|gradient| one (repeats allowed), re-optimize *all* amplitudes with L-BFGS-B, repeat. Stops when the pool gradient norm < `grad_tol` (1e-4 Ha) or at `max_operators` (120). Both stop reasons are saved as `stop_reason`.
- **Simulation:** noiseless exact statevector in sparse numpy (same numerical model as `StatevectorEstimator`) with an adjoint-method gradient, so cost grows with the operator list instead of re-synthesizing circuits. Deterministic: no seeds. FCI is never used by the algorithm.
- **Driver:** `python -m quantum.scripts.run_adapt_scan [--molecules H6] [--resume]` re-runs only the UCCSD-flagged H₄/H₆ points from `vqe_bond_scan_results.json` and writes `quantum/data/adapt_vqe_scan_results.json` (rows carry `ansatz: "adapt_vqe"`, `uccsd_error_ha`, `n_operators`, `stop_reason`, per-iteration energy history). The UCCSD scan file is untouched.
- **Report:** `generate_comparison_report` adds `adapt_vqe_energy_ha / _error_mha / _converged / _n_operators` per point (null where not re-run) and `max_adapt_vqe_error_mha` per molecule, next to the unchanged UCCSD fields, plus a green ADAPT series on the PNGs.

## Results (8 flagged points, tolerance 1.6 mHa vs. exact FCI)

| Molecule | Å | UCCSD error (mHa) | ADAPT-VQE error (mHa) | Operators | Stop | Within 1.6 mHa |
|---|---:|---:|---:|---:|---|---|
| H₆ | 2.0 | 12.321 | 1.394 | 120 | cap | yes |
| H₆ | 1.8 | 9.759 | 0.884 | 120 | cap | yes |
| H₆ | 1.5 | 4.739 | 0.247 | 120 | cap | yes |
| H₄ | 2.0 | 3.220 | 3.220 | 10 | gradient | no |
| H₄ | 1.5 | 3.168 | 3.168 | 10 | gradient | no |
| H₄ | 1.2 | 1.857 | 1.857 | 10 | gradient | no |
| H₄ | 0.8 | 2.048 | 2.048 | 10 | gradient | no |
| H₄ | 0.6 | 20.803 | 20.803 | 10 | gradient | no |

## Gotchas
- **H₆:** all three points end under 1.6 mHa, but only because they ran to the 120-operator cap, not because the gradient criterion fired. 120 operators is more than UCCSD's 117 parameters, and each point took 19–23 min. Gain in accuracy, not in circuit size.
- **H₄: ADAPT-VQE does not help.** It reproduces the UCCSD error to every digit at all five flagged points and stops after 10 operators with pool gradients ≈ 0. The Hartree-Fock reference of square H₄ is a symmetry-protected stationary point that the symmetry-preserving pool cannot leave (cf. arXiv:2207.03063, PRD §15). A diagnostic of the *same UCCSD ansatz* with 16 random restarts reaches ≈ 0 mHa at 0.6 and 0.8 Å, so the exact state is reachable; it is the HF start that traps both ansätze. Flagged, not hidden: `converged: false` stays on these rows.
- Sanity checks: reaches exact FCI on H₂ (1 operator) and 0.011 mHa on LiH (35 operators). Tests: `tests/test_adapt_vqe.py` (adjoint and pool gradients vs. finite differences, H₂ convergence, cap reporting).
