# Testing (`FR-30`, `LM-01`)

Run the whole suite from the repo root (not from inside `chem/` or `quantum/`):

```bash
pytest
```

Everything should pass. Run this before opening a pull request (`SETUP.md` §6,
`CLAUDE.md`). CI also runs it on every pull request and every push to `main`
(`.github/workflows/tests.yml`, see `docs/ci.md`). `pytest` is a required
check on `main`, so a red run blocks merging (`LM-02`, Gate H4).

## What's covered

| File | Covers |
|---|---|
| `tests/test_chemistry.py` | `build_molecule`, `build_hamiltonian`, `classical_references` (H2/LiH), replacing the old `chem/` `__main__` checks |
| `tests/test_cost_instrumentation.py` | `chem/cost_instrumentation.py`'s timing/memory harness and its merge-into-existing-file behavior (`merge_report`) |
| `tests/test_ansatz_builders.py` | `quantum/qubit_mapping.py`'s `build_hf_ansatz`/`build_uccsd_ansatz` (both equal the Hartree-Fock state at zero parameters, for every molecule) and `hf_occupied_qubits`; replaces the old `quantum/scripts/check_hf_state.py` and `check_h2_hamiltonian.py` manual scripts, extended from H2/LiH-only to every molecule in the scan |
| `tests/test_vqe.py` | `quantum/vqe.py`'s `run_vqe`: reaching chemical accuracy, the analytic vs. finite-difference gradient, deterministic reproducibility, `x0` ignoring `seed`, **a real stalled (not-converged) optimizer run** (square H4 @ 0.6 Å, reproducing the committed scan row), restarts finding an energy at least as low, and parallel workers matching the sequential result for the same seed |
| `tests/test_quantum_scan.py` | Shared scan grids/config (`scan_config.py`), `build_point` across molecules, and the saved `vqe_bond_scan_results.json`'s `energy_trace_ha`/`circuit_cost` fields (`MOLEQ-56`) |
| `tests/test_run_scan_resume.py` | `run_scan.py`'s own bookkeeping -- **a `--resume` run doesn't re-run or duplicate already-saved points**, a plain run recomputes everything, and a point missing chemical accuracy is flagged (`converged: false`), not dropped. Chemistry and VQE are faked here (deterministic, instant); the real pipeline is exercised by the files above |
| `tests/test_run_ansatz_scan.py` | `run_ansatz_scan.py`'s bookkeeping (no `--resume` exists there: it always recomputes) -- every seed's run is saved regardless of convergence, and `circuit_cost` is recorded once per molecule, not once per scanned point. Chemistry/VQE faked, same reasoning as `test_run_scan_resume.py` |
| `tests/test_adapt_vqe.py` | ADAPT-VQE's operator pool, adjoint/pool gradients vs. finite differences, convergence on H2, and that hitting the operator cap is reported, not hidden |
| `tests/test_comparison_report.py` | `generate_comparison_report.py`'s join of the classical/VQE/ADAPT-VQE scan files into the comparison report, including the required honest-framing `note` |
| `tests/test_nfr01_baseline.py` | PRD NFR-01: every saved H2/LiH row in `classical_scan_results.json` and `vqe_bond_scan_results.json` still matches its golden hash, `energy_trace_ha` included. New rows, molecules and metadata keys are allowed. For a documented bug fix, update the row's hash in the same PR and say why (`MOLEQ-63`) |
| `tests/test_viz_*.py` | The `viz/` dashboard's data layer and every view (see `docs/visualization.md`'s own Tests section) |

## Gotchas

- `tests/test_vqe.py` and `tests/test_ansatz_builders.py` run real (small, H2-sized -- plus one H4 point) PySCF/Qiskit calls -- no mocking, so they catch a genuine regression in the chemistry or circuit construction, not just in test plumbing. `tests/test_run_scan_resume.py` and `tests/test_run_ansatz_scan.py` are the opposite: they fake `build_point`/`run_vqe`/`circuit_cost` entirely, because their job is to test the scan scripts' own bookkeeping in isolation, not the chemistry.
- A "deliberately stalled" optimizer test needs a case that actually fails to converge in the iteration budget given, not a mock. UCCSD on H2 from the HF start under L-BFGS-B is too easy (one iteration's line search alone nearly reaches chemical accuracy); `test_vqe.py` instead reuses square H4 @ 0.6 Å, a real stall: its RHF state is a symmetry-protected stationary point for UCCSD (AA-02/MOLEQ-46), so the optimizer stops ~20.8 mHa above exact FCI.
- `tests/test_viz_molecule_circuit.py` needs `pylatexenc` (in `requirements.txt`) for Qiskit's circuit drawer, and `tests/test_viz_data.py`'s dashboard smoke test needs `streamlit`/`plotly` -- both `pytest.importorskip`'d, so the suite still passes without them, just with less coverage.
