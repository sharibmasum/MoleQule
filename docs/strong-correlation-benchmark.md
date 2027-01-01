# Strong-Correlation Benchmark (Phase 2)

Covers PRD FR-31, FR-32, FR-34 (`KO-01`, `SN-01`, `SN-02`, `AA-01`).

> **Honest-framing contract (PRD §3, NFR-05):** Phase 2 measures **algorithm accuracy** (`|VQE − FCI|` vs. `|CCSD(T) − FCI|`, in mHa against the 1.6 mHa chemical-accuracy bar) on a noiseless classical simulator (`StatevectorEstimator`). Every molecule here has a small FCI Hilbert space (`N_det` ≈ 36 for H₄, ≈ 400 for H₆) where exact FCI is trivial; these results do **not** claim quantum hardware advantage.

## Geometries and shared grids (`KO-01`)

The H₄ and H₆ classical and VQE scans use **STO-3G** (`charge=0`, `spin=0`) and the shared grids below. Every point is calculated from a single converged, internally stable restricted Hartree-Fock run (`chem.chemistry._run_hf`) shared between `build_hamiltonian()` and `classical_references()`.

| Molecule | `geometry_kind` | Qubits (JW) | Geometry | Grid (Angstrom) | Default length |
|---|---|---|---|---|---|
| H₄ | `square` | 8 | Square in xy-plane; `bond_length` is the side length | 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5 | 1.0 |
| H₆ | `linear_chain` | 12 | Linear chain along x-axis; `bond_length` is adjacent-H spacing | 0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0 | 1.0 |

| N₂ (stretch, `KO-02`) | `diatomic` | 20 | N–N along z; `bond_length` is the bond length | 0.9, 1.0, 1.098, 1.3, 1.6, 2.0, 2.5, 3.0 | 1.098 |

N₂'s grid runs from the experimental equilibrium (1.098 Å) out to a clearly stretched 3.0 Å, where single-reference CCSD(T) is expected to degrade (FR-31). `N_det` for N₂/STO-3G is C(10,7)² = 14,400, still trivial for exact FCI. N₂'s classical scan is complete (below); its VQE scan is not -- see "N₂: classical-only" below.

The grids are defined in `chem.chemistry.SCAN_LENGTHS` and reused by `chem/run_classical_scan.py` and `quantum/scan_config.py`. H₂ and LiH were first scanned on different classical and VQE grids. Since `MOLEQ-58` both use the union of the two (H₂: 12 points, 0.4–2.5 Å; LiH: 11 points, 0.8–3.0 Å), filled in by computing only the missing points. Every row saved before that is unchanged (`NFR-01`, enforced by `tests/test_nfr01_baseline.py`). To fill in points added to a grid, run `python -m chem.run_classical_scan` with no arguments and `python -m quantum.scripts.run_scan --resume`; neither recomputes a saved row. `vqe_ansatz_scan_results.json` was not extended and still covers the original VQE grid. LiH @ 3.0 Å is flagged `energy_ordering_ok: false`: CCSD(T) is 0.014 mHa below exact FCI there.

- **Square H₄ ($D_{4h}$) RHF stability:** Square H₄ has a degenerate HOMO/LUMO ($e_u$) that can trap plain `scf.RHF` on a higher-energy saddle point. `_run_hf()` checks internal RHF stability (`mf.stability(internal=True, external=False)`) and follows any instability with `mf.newton()` so both classical and VQE scans stay on a single smooth RHF branch.
- **Classical flagging (`NFR-02`):** `chem/data/classical_scan_results.json` preserves existing H₂/LiH entries byte-for-byte and adds H₄/H₆ entries with HF, CCSD(T), FCI, `geometry_kind`, `ccsd_t_converged`, and `energy_ordering_ok`. Points where non-variational CCSD(T) undershoots FCI (or where CCSD fails to converge, storing `null`) are flagged rather than dropped.

## Classical cost measurements (`KO-03`, NFR-06)

`chem/data/classical_costs.json` holds measured wall-clock, peak memory and `N_det` for HF / CCSD(T) / FCI. H₂ and LiH were measured first; H₄/H₆ (and N₂, if run) are added with:

```bash
python -m chem.cost_instrumentation                    # H4, H6
python -m chem.cost_instrumentation --molecules N2     # stretch
```

- **Merge, don't overwrite.** Only the molecules named are added or replaced; every other entry stays byte-for-byte (`NFR-01`). Entries added later carry their own `machine` block.
- **Same HF as the scans.** HF uses `chem.chemistry._run_hf` (converged, stability-checked), so the CCSD(T)/FCI costs belong to the same reference as the benchmark energies. This matters for square H₄. The `HF` timing therefore includes the stability check (and the Newton re-solve when it triggers), unlike the plain-RHF timing in the original H₂/LiH rows.
- **Compare timings only within one `machine` block.** Different machines/thread counts are not comparable. On Windows there is no `resource` module, so peak memory falls back to `tracemalloc` (misses PySCF's C allocations) and the script warns. Run under WSL/Linux/macOS for memory figures comparable to the existing rows.
- The claim these numbers back is only "FCI is cheap at these sizes" (PRD §3): they show algorithm accuracy was measured on a classical simulator, **not** quantum hardware advantage.

## Initial H₄/H₆ UCCSD VQE scan (`SN-01`)

The existing UCCSD pipeline (`python -m quantum.scripts.run_scan --molecules H4 H6`) was run at every point in the shared grids against the **1.6 mHa** chemical-accuracy bar relative to exact FCI. All results, including misses (`converged: false`), are retained in `quantum/data/vqe_bond_scan_results.json` with `geometry_kind` and `ansatz: "uccsd"` recorded per point (PRD §9.1).

| Molecule | Qubits | UCCSD params | Passing points | Flagged points | Flagged lengths (Angstrom) | Max VQE error (mHa) |
|---|---:|---:|---:|---:|---|---:|
| H₄ | 8 | 26 | 2/7 | 5/7 | 0.6, 0.8, 1.2, 1.5, 2.0 | 20.803 |
| H₆ | 12 | 117 | 4/7 | 3/7 | 1.5, 1.8, 2.0 | 12.321 |

Measured maximum VQE errors against exact FCI are **20.803 mHa** for H₄ (at 0.6 Å) and **12.321 mHa** for H₆ (at 2.0 Å). These misses are data, not reasons to remove rows. The next step (`SN-02` → `AA-01`, Gate P2-3) compares these errors side by side with CCSD(T) and evaluates UCCSD's failure rate against the team's pre-set threshold to decide whether to trigger the ADAPT-VQE fallback (`AA-02`).

## CCSD(T)-vs-VQE comparison (`SN-02`)

Regenerate the report and four static error plots from the saved scans:

```bash
python -m quantum.scripts.generate_comparison_report
```

The generator reads only `chem/data/classical_scan_results.json`,
`quantum/data/vqe_bond_scan_results.json`, and (when present)
`chem/data/classical_costs.json`. It joins rows by molecule and bond length
rounded to six decimal places, checks the classical and VQE FCI energies agree
within `1e-8 Ha` on every matched point, and compares only overlapping H₂/LiH
lengths. The H₄/H₆ grids must match exactly, so a missing point fails the run
rather than disappearing silently. A missing CCSD(T) energy stays in the point
report with a null error and `ccsd_t_converged: false`.

The JSON is written to `quantum/data/comparison_report.json`; each per-molecule
PNG plots absolute VQE and CCSD(T) errors against exact FCI in mHa, marks the
1.6 mHa chemical-accuracy threshold, distinguishes unconverged VQE points, and
prints the FCI reference and honest-framing note on the figure. The report's
`gap_observed` is true for H₄/H₆ only when at least one matched point has a
CCSD(T)-minus-VQE absolute-error difference greater than 1.6 mHa. H₂/LiH remain
explicitly false as the PRD §3 calibration baseline. The maximum-gap bond length
is null when no such gap is observed.

| Molecule | Matched points | Max `|CCSD(T) − FCI|` (mHa) | Max `|VQE − FCI|` (mHa) | Gap observed | Max-gap length (Å) | `N_det` |
|---|---:|---:|---:|---|---:|---:|
| H₂ | 12 | 0.000158 | 3.61 × 10⁻⁸ | false (calibration) | — | 4 |
| LiH | 11 | 0.01437 | 0.08957 | false (calibration) | — | 225 |
| H₄ | 7 | 19.812 | 20.803 | true | 2.0 | 36 |
| H₆ | 7 | 129.512 | 12.321 | true | 2.0 | 400 |

The H₂/LiH scans show no meaningful gap: both methods are well within the
1.6 mHa threshold on the matched points. For H₄ the largest gap is at 2.0 Å;
CCSD(T)'s error is 19.648 mHa there versus VQE's 3.220 mHa. For H₆ the largest
gap is at 2.0 Å; CCSD(T)'s error is 129.512 mHa versus VQE's 12.321 mHa. These
are simulator accuracy comparisons, not evidence that VQE is more accurate at
every geometry: for example, H₄'s largest VQE error is 20.803 mHa at 0.6 Å.

The available classical-cost JSON contains measured determinant counts and FCI
timings for H₂/LiH only. H₄/H₆ determinant dimensions (36/400) are computed
from their saved qubit counts and neutral hydrogen electron counts; no missing
timings are invented. FCI is still solved directly in these small spaces. This
benchmark demonstrates algorithm accuracy on a classical simulator, **not
quantum hardware advantage**: exact FCI is cheap at these system sizes.

## Gate P2-3 trigger rule for ADAPT-VQE (`AA-01`)

**Rule (set 2026-11-28 by the team lead, Sharib Masum):** ADAPT-VQE (`AA-02`) is built for a molecule if UCCSD misses chemical accuracy (1.6 mHa vs. exact FCI) on **any point in the stretched half of that molecule's scan grid**. The stretched half is the three longest lengths of the 7-point grid (H₄: 1.5, 2.0, 2.5 Å; H₆: 1.5, 1.8, 2.0 Å).

**Not set in advance.** PRD §11 asks for the threshold to be fixed before the scan runs. It was not: no threshold existed when SN-01/SN-02 produced their numbers, and this rule was agreed on 2026-11-28 *after* the H₄/H₆ results (8 of 14 points flagged) were already visible. It is recorded here with that date and is not backdated; the commit that adds this section is the timestamp, and it precedes the check below.

### Gate P2-3 check result (`AA-01`, run 2026-11-28)

Checked against `quantum/data/comparison_report.json` (SN-02, 1.6 mHa vs. exact FCI):

| Molecule | Stretched-half points (Å) | UCCSD misses in that half | ADAPT-VQE triggered |
|---|---|---|---|
| H₄ | 1.5, 2.0, 2.5 | 1.5 (3.168 mHa), 2.0 (3.220 mHa); 2.5 passes (1.213 mHa) | **yes** |
| H₆ | 1.5, 1.8, 2.0 | 1.5 (4.739 mHa), 1.8 (9.759 mHa), 2.0 (12.321 mHa) | **yes** |

Both molecules trigger, so `AA-02` builds ADAPT-VQE for both and re-runs only the flagged points.

**Equilibrium-region H₄ misses (0.6 and 0.8 Å) are an optimizer-start artifact, not a UCCSD expressivity limit.** The scan's single deterministic start (all-zero amplitudes) stops after 14–15 iterations at 20.803 mHa (0.6 Å) and 2.048 mHa (0.8 Å). A 16-restart run (`run_vqe`, seed 42) of the same UCCSD ansatz reaches ~0.000 mHa at both. This is a diagnostic only: `vqe_bond_scan_results.json` is unchanged and the two points stay flagged, as scanned. It does not affect the trigger (the rule only looks at the stretched half), but it means H₄'s UCCSD misses are not all evidence of strong correlation, and ADAPT-VQE results at H₄ should be read against this.

### ADAPT-VQE re-run of the flagged points (`AA-02`, 2026-11-28)

Details, settings and gotchas: `docs/adapt-vqe.md`. H₆: ADAPT-VQE reaches 1.394 / 0.884 / 0.247 mHa at 2.0 / 1.8 / 1.5 Å (UCCSD 12.321 / 9.759 / 4.739), but only at the 120-operator cap. H₄: no change at any of the 5 flagged points (HF-start symmetry trap), so H₄ stays flagged under both ansätze.

## N₂: classical-only (`SN-03`/`KO-02`, stretch, Gate P2-4)

**Classical scan: complete.** `python -m chem.run_classical_scan` (all 8 grid points, same `_run_hf`-shared pattern as H₄/H₆) gives a textbook catastrophic CCSD(T) breakdown approaching dissociation -- exactly what PRD §16's literature predicts and what this benchmark exists to show:

| Bond length (Å) | `|CCSD(T) − FCI|` (mHa) | Note |
|---:|---:|---|
| 0.9 | 0.658 | |
| 1.0 | 1.217 | |
| 1.098 (equilibrium) | 2.176 | |
| 1.3 | 6.057 | |
| 1.6 | −74.738 | **undershoots FCI** (non-variational CCSD(T) has no floor); `energy_ordering_ok: false` |
| 2.0 | 203.994 | |
| 2.5 | not converged | CCSD fails to converge; `ccsd_t_energy_ha: null`, flagged, not dropped |
| 3.0 | not converged | same |

**VQE scan: measured-infeasible, not merely unrun.** N₂'s 20 qubits give UCCSD 609 parameters over a 2,951-term Pauli Hamiltonian. Measured on this benchmark's machine: a single noiseless `StatevectorEstimator` energy evaluation at the HF start took **~120 s** -- one evaluation, not one optimizer iteration. ADAPT-VQE (`AA-02`'s fallback) does not help: its operator pool for N₂ is the same 609-operator single/double-excitation space, and a single pool-gradient evaluation (needed before choosing *each* operator to add) measured **~16 s**; growing to even 2 operators took 103 s. H₆ (12 qubits, 117-operator pool) already needed the full 120-operator cap and 19–23 minutes *per point* to reach chemical accuracy under ADAPT-VQE -- N₂'s pool is 5× larger over a state space 2²⁰/2¹² ≈ 256× bigger, so a full 8-point scan under either ansatz is days of compute, not an afternoon.

This is exactly the risk the PRD already names and pre-approves a response to (§2 Stretch, §10 Risks): *"N₂ (20 qubits) pushes past what the current VQE pipeline can optimize in reasonable wall-clock time... N₂ is additive, not load-bearing for Phase 2's core claim."* Per that guidance, N₂'s VQE scan is not attempted here. Two pivots remain open as a **team decision**, not made unilaterally in this change: an active-space/frozen-core N₂ (fewer than 20 qubits -- changes the PRD's locked molecule definition) or accepting N₂ as classical-only permanently. Gate P2-4 (stretch) does not pass; Gate P2-1/P2-2/P2-3, which do not depend on N₂, are unaffected.

**In the comparison report:** `generate_comparison_report.py` carries N₂ through `quantum/data/comparison_report.json` with the same fields as every VQE-benchmarked molecule -- `vqe_*`/`adapt_vqe_*` are `null`, and `gap_observed: null` (not `false`: a real "no gap" calibration result, like H₂/LiH, means VQE was *compared and found accurate*; N₂ was never compared at all, and collapsing that distinction to `false` would misstate what was measured). The honest-framing `note` states the measured numbers above, not a vague "not run yet."
