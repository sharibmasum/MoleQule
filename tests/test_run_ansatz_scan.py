"""Regression tests for run_ansatz_scan.py's save/flagging bookkeeping (LM-01, MOLEQ-36).

Unlike run_scan.py/run_adapt_scan.py, this script has no --resume: it always
recomputes everything it's given. Chemistry/VQE are faked out here
(deterministic, instant), so these tests check only what's actually true:
every seed's run is saved regardless of convergence (NFR-02), and
circuit_cost is recorded once per molecule, not once per scanned point.
"""

import pytest

import quantum.scripts.run_ansatz_scan as run_ansatz_scan
from quantum.scan_config import COMPARE_SEEDS, TOL

MOLECULE = "Fake"
STALL_HA = 10 * TOL  # well above chemical accuracy


class _FakeAnsatz:
    num_parameters = 2


def _fake_build_point(molecule, length):
    return {"qubit_op": None, "e_nuc": 0.0, "exact": -1.0, "n_qubits": 4, "n_electrons": 2}


def _fake_build_ansatzes(n_qubits, n_electrons):
    return {"ansatz_1_su2_reps2": _FakeAnsatz(), "ansatz_2_su2_linear_reps3": _FakeAnsatz()}


def _fake_circuit_cost(ansatz):
    return {"n_qubits": 4, "n_parameters": 2, "gate_count": 1,
           "two_qubit_gate_count": 0, "depth": 1, "gate_breakdown": {}}


@pytest.fixture
def fakes(monkeypatch, tmp_path):
    def fake_run_vqe(qubit_op, ansatz, **kwargs):
        seed = kwargs["seed"]
        offset = STALL_HA if seed == COMPARE_SEEDS[0] else 0.0
        e_elec = -1.0 + offset
        return e_elec, [e_elec]

    monkeypatch.setattr(run_ansatz_scan, "ANSATZ_SCAN_RESULTS_PATH", tmp_path / "vqe_ansatz_scan_results.json")
    monkeypatch.setattr(run_ansatz_scan, "scan_order", lambda molecule: [1.0])
    monkeypatch.setattr(run_ansatz_scan, "build_point", _fake_build_point)
    monkeypatch.setattr(run_ansatz_scan, "build_ansatzes", _fake_build_ansatzes)
    monkeypatch.setattr(run_ansatz_scan, "circuit_cost", _fake_circuit_cost)
    monkeypatch.setattr(run_ansatz_scan, "run_vqe", fake_run_vqe)


def test_every_seed_is_saved_regardless_of_convergence(fakes):
    results = run_ansatz_scan.run_ansatz_scan([MOLECULE], n_workers=1)

    runs = results["molecules"][MOLECULE]["bond_lengths"]["1.0"]["ansatz_1_su2_reps2"]
    assert {r["seed"] for r in runs} == set(COMPARE_SEEDS)
    converged = {r["seed"]: r["converged"] for r in runs}
    assert converged[COMPARE_SEEDS[0]] is False  # flagged, not dropped
    assert all(converged[seed] is True for seed in COMPARE_SEEDS[1:])


def test_circuit_cost_is_recorded_once_per_molecule_not_per_point(fakes, monkeypatch):
    calls = []
    original = run_ansatz_scan.circuit_cost

    def counting_circuit_cost(ansatz):
        calls.append(ansatz)
        return original(ansatz)

    monkeypatch.setattr(run_ansatz_scan, "circuit_cost", counting_circuit_cost)
    monkeypatch.setattr(run_ansatz_scan, "scan_order", lambda molecule: [1.0, 2.0])  # 2 points

    results = run_ansatz_scan.run_ansatz_scan([MOLECULE], n_workers=1)

    assert len(calls) == 2  # once per ansatz (2 ansatzes), not once per point
    assert set(results["molecules"][MOLECULE]["circuit_cost"]) == {
        "ansatz_1_su2_reps2", "ansatz_2_su2_linear_reps3",
    }


def test_saved_results_round_trip_through_json(fakes):
    import json

    run_ansatz_scan.run_ansatz_scan([MOLECULE], n_workers=1)

    with open(run_ansatz_scan.ANSATZ_SCAN_RESULTS_PATH) as f:
        saved = json.load(f)
    assert saved["seeds"] == COMPARE_SEEDS
    assert "1.0" in saved["molecules"][MOLECULE]["bond_lengths"]
