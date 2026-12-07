"""Regression tests for run_scan.py's resume/flagging bookkeeping (LM-01, MOLEQ-36).

Chemistry and VQE are faked out (deterministic, instant) so these tests
exercise only run_scan()'s own logic: which points get (re)computed on a
plain run vs. a --resume run, and how a point's error decides `converged`.
A real quantum/chemistry call is already covered by tests/test_vqe.py,
tests/test_ansatz_builders.py and tests/test_quantum_scan.py.
"""

import json

import pytest

from quantum.scripts import run_scan

MOLECULE = "Fake"
# (length -> (exact, answer)): answer is returned directly as run_vqe's energy,
# and e_nuc is 0, so final_energy == answer and error == abs(answer - exact).
POINTS = {
    2.0: {"exact": -2.0, "answer": -2.0 + 0.02},     # error 20 mHa: FLAGGED
    1.0: {"exact": -1.0, "answer": -1.0 + 0.0001},   # error 0.1 mHa: converged
}


class _FakeAnsatz:
    num_parameters = 2


def _fake_build_point(molecule, length):
    assert molecule == MOLECULE
    info = POINTS[length]
    return {
        "qubit_op": info["answer"],  # smuggled through to _fake_run_vqe, see module docstring
        "e_nuc": 0.0,
        "exact": info["exact"],
        "n_qubits": 4,
        "n_orbitals": 2,
        "n_electrons": 2,
        "geometry_kind": "diatomic",
    }


def _fake_build_uccsd_ansatz(n_orbitals, n_electrons):
    return _FakeAnsatz()


def _fake_circuit_cost(ansatz):
    return {"n_qubits": 4, "n_parameters": 2, "gate_count": 1,
           "two_qubit_gate_count": 0, "depth": 1, "gate_breakdown": {}}


@pytest.fixture
def fakes(monkeypatch, tmp_path):
    calls = []

    def fake_run_vqe(qubit_op, ansatz, **kwargs):
        calls.append(qubit_op)
        return qubit_op, [qubit_op]  # (energy, history)

    monkeypatch.setattr(run_scan, "SCAN_RESULTS_PATH", tmp_path / "vqe_bond_scan_results.json")
    monkeypatch.setattr(run_scan, "scan_order", lambda molecule: [2.0, 1.0])
    monkeypatch.setattr(run_scan, "build_point", _fake_build_point)
    monkeypatch.setattr(run_scan, "build_uccsd_ansatz", _fake_build_uccsd_ansatz)
    monkeypatch.setattr(run_scan, "circuit_cost", _fake_circuit_cost)
    monkeypatch.setattr(run_scan, "run_vqe", fake_run_vqe)
    return calls


def test_a_full_run_computes_every_point_and_flags_the_bad_one(fakes):
    results = run_scan.run_scan([MOLECULE], resume=False)

    assert len(fakes) == 2  # both points computed
    by_length = {r["bond_length_angstrom"]: r for r in results["points"]}
    assert by_length[1.0]["converged"] is True
    assert by_length[2.0]["converged"] is False  # FLAGGED, not dropped (NFR-02)
    assert len(results["points"]) == 2  # no duplicates


def test_resume_skips_already_saved_points_without_recomputing(fakes):
    """LM-01 acceptance criterion: --resume must not re-run or duplicate
    already-saved points."""
    first = run_scan.run_scan([MOLECULE], resume=False)
    assert len(fakes) == 2
    fakes.clear()

    second = run_scan.run_scan([MOLECULE], resume=True)

    assert fakes == []  # nothing was recomputed
    assert len(second["points"]) == 2  # no duplicate rows
    assert second["points"] == first["points"]  # identical saved content


def test_without_resume_a_second_run_recomputes_everything(fakes):
    run_scan.run_scan([MOLECULE], resume=False)
    fakes.clear()

    run_scan.run_scan([MOLECULE], resume=False)

    assert len(fakes) == 2  # confirms the fixture's default (resume=False) really recomputes,
                           # so the resume=True skip above is resume's doing, not a fluke


def test_resume_only_recomputes_points_missing_from_the_saved_file(fakes, monkeypatch):
    monkeypatch.setattr(run_scan, "scan_order", lambda molecule: [2.0])
    run_scan.run_scan([MOLECULE], resume=False)  # saves only the 2.0 A point
    fakes.clear()
    monkeypatch.setattr(run_scan, "scan_order", lambda molecule: [2.0, 1.0])

    results = run_scan.run_scan([MOLECULE], resume=True)

    assert fakes == [POINTS[1.0]["answer"]]  # only the missing point was computed
    assert {r["bond_length_angstrom"] for r in results["points"]} == {1.0, 2.0}


def test_results_file_round_trips_through_json(fakes):
    run_scan.run_scan([MOLECULE], resume=False)

    with open(run_scan.SCAN_RESULTS_PATH) as f:
        saved = json.load(f)
    assert {r["bond_length_angstrom"] for r in saved["points"]} == {1.0, 2.0}
    assert saved["circuit_cost"][MOLECULE] == _fake_circuit_cost(None)
