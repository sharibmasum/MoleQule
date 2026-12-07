# Testing (LM-01 · MOLEQ-36 · PRD FR-30)

Run `pytest` from the repo root (SETUP.md §6). CI runs the same command on every PR (`docs/ci.md`).

## What covers what

| File | Covers |
|---|---|
| `tests/test_chemistry.py` | Classical pipeline: `build_molecule`, `classical_references`, `build_hamiltonian` |
| `tests/test_cost_instrumentation.py` | Subprocess time/memory measurement (KO-03) |
| `tests/test_vqe.py` | `run_vqe` and the ansatz builders (LM-01) |
| `tests/test_run_scan.py` | Scan scripts' resume/flagging bookkeeping (LM-01) |
| `tests/test_adapt_vqe.py` | ADAPT-VQE fallback (AA-02) |
| `tests/test_viz_*.py` | Dashboard data layer and views (EP-5) |

## `test_vqe.py` (real optimizer, small molecules)

Runs on H2 (4 qubits, 3 UCCSD parameters), except for one H4 point, so it stays quick.

- **Ansatz builders:** HF-occupied-qubit ordering for H2/LiH/H4/H6; open-shell input rejected; both builders give exactly the HF energy at zero parameters; UCCSD size matches every molecule in the committed scan (NFR-01 regression guard); UCCSD is pre-transpiled to basis gates (otherwise `StatevectorEstimator` is ~100x slower).
- **`run_vqe`:** bad optimizer rejected; reproduces the committed H2 @ 0.735 Å row (energy and evaluation count); analytic gradient reaches the same minimum as finite differences in fewer evaluations; seeded restarts are reproducible; more restarts are never worse; `x0` ignores `seed`; `n_workers=2` gives the same answer as `n_workers=1`.
- **Stalled optimizer (acceptance 1):** UCCSD on square H4 @ 0.6 Å from `x0 = 0` stops after ~15 evaluations ~20.8 mHa above FCI, because RHF is a symmetry-protected stationary point there (MOLEQ-46). The test reproduces the committed row and checks it's judged `converged: false`. This is a real stall, not a mock.

## `test_run_scan.py` (fake optimizer, bookkeeping only)

Hamiltonian, ansatz and `run_vqe` are monkeypatched, so these tests check only which points run and what gets saved.

- Converged points are saved sorted with every field, including MOLEQ-56's `energy_trace_ha` (one entry per evaluation, ending at `final_energy`) and the top-level `circuit_cost`. The atomic-write temp file is cleaned up.
- **A stalled point is flagged, not dropped (NFR-02):** row kept with `converged: false`, its energy and its iteration count. `main()` exits 1 when anything is flagged.
- **`--resume` (acceptance 2):** already-saved points are not re-run, rewritten or duplicated; other molecules' rows are kept; lengths match after rounding to 6 decimals. A run without `--resume` replaces points instead of appending.
- H4/H6 rows record `geometry_kind` and `ansatz` (PRD §9.1).
- `run_ansatz_scan.py` saves one run per seed in `COMPARE_SEEDS`, flags a stalled seed, and saves `circuit_cost`.

## Gotchas

- `test_vqe.py` compares against `quantum/data/vqe_bond_scan_results.json`. If the scan is re-run with different settings, regenerate the data and expect these tests to need the new numbers. They are regression tests on purpose.
- `test_parallel_workers_give_the_same_answer_as_sequential` shuts down `run_vqe`'s shared process pool afterwards, so later tests start clean.
