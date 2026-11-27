# Strong-Correlation Benchmark (Phase 2)

Covers PRD FR-31, FR-32, FR-34 (`KO-01`, `SN-01`, `SN-02`, `AA-01`).

> **Honest-framing contract (PRD §3, NFR-05):** Phase 2 measures **algorithm accuracy** (`|VQE − FCI|` vs. `|CCSD(T) − FCI|`, in mHa against the 1.6 mHa chemical-accuracy bar) on a noiseless classical simulator (`StatevectorEstimator`). Every molecule here has a small FCI Hilbert space (`N_det` ≈ 36 for H₄, ≈ 400 for H₆) where exact FCI is trivial; these results do **not** claim quantum hardware advantage.

## Geometries and shared grids (`KO-01`)

The H₄ and H₆ classical and VQE scans use **STO-3G** (`charge=0`, `spin=0`) and the shared grids below. Every point is calculated from a single converged, internally stable restricted Hartree-Fock run (`chem.chemistry._run_hf`) shared between `build_hamiltonian()` and `classical_references()`.

| Molecule | `geometry_kind` | Qubits (JW) | Geometry | Grid (Angstrom) | Default length |
|---|---|---|---|---|---|
| H₄ | `square` | 8 | Square in xy-plane; `bond_length` is the side length | 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5 | 1.0 |
| H₆ | `linear_chain` | 12 | Linear chain along x-axis; `bond_length` is adjacent-H spacing | 0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0 | 1.0 |

The grids are defined in `chem.chemistry.SCAN_LENGTHS` and reused by `chem/run_classical_scan.py` and `quantum/scan_config.py`. Existing H₂/LiH grids and saved baseline rows remain unchanged (`NFR-01`).

- **Square H₄ ($D_{4h}$) RHF stability:** Square H₄ has a degenerate HOMO/LUMO ($e_u$) that can trap plain `scf.RHF` on a higher-energy saddle point. `_run_hf()` checks internal RHF stability (`mf.stability(internal=True, external=False)`) and follows any instability with `mf.newton()` so both classical and VQE scans stay on a single smooth RHF branch.
- **Classical flagging (`NFR-02`):** `chem/data/classical_scan_results.json` preserves existing H₂/LiH entries byte-for-byte and adds H₄/H₆ entries with HF, CCSD(T), FCI, `geometry_kind`, `ccsd_t_converged`, and `energy_ordering_ok`. Points where non-variational CCSD(T) undershoots FCI (or where CCSD fails to converge, storing `null`) are flagged rather than dropped.

## Initial H₄/H₆ UCCSD VQE scan (`SN-01`)

The existing UCCSD pipeline (`python -m quantum.scripts.run_scan --molecules H4 H6`) was run at every point in the shared grids against the **1.6 mHa** chemical-accuracy bar relative to exact FCI. All results, including misses (`converged: false`), are retained in `quantum/data/vqe_bond_scan_results.json` with `geometry_kind` and `ansatz: "uccsd"` recorded per point (PRD §9.1).

| Molecule | Qubits | UCCSD params | Passing points | Flagged points | Flagged lengths (Angstrom) | Max VQE error (mHa) |
|---|---:|---:|---:|---:|---|---:|
| H₄ | 8 | 26 | 2/7 | 5/7 | 0.6, 0.8, 1.2, 1.5, 2.0 | 20.803 |
| H₆ | 12 | 117 | 4/7 | 3/7 | 1.5, 1.8, 2.0 | 12.321 |

Measured maximum VQE errors against exact FCI are **20.803 mHa** for H₄ (at 0.6 Å) and **12.321 mHa** for H₆ (at 2.0 Å). These misses are data, not reasons to remove rows. The next step (`SN-02` → `AA-01`, Gate P2-3) compares these errors side by side with CCSD(T) and evaluates UCCSD's failure rate against the team's pre-set threshold to decide whether to trigger the ADAPT-VQE fallback (`AA-02`).
