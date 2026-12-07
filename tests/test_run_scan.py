"""LM-01 (PRD FR-30): resume and flagging logic of the scan scripts.

The expensive parts (Hamiltonian, ansatz, optimizer) are replaced with fakes,
so these tests check only the bookkeeping: which points run, what gets saved,
and how a stalled optimizer result is flagged (PRD NFR-02). The real optimizer
paths are covered in test_vqe.py.
"""

import json
import sys
from types import SimpleNamespace

import pytest

import quantum.scripts.run_ansatz_scan as run_ansatz_scan
import quantum.scripts.run_scan as run_scan
from quantum.scan_config import TOL

EXACT = -1.0
E_NUC = 0.5
STALL_HA = 10 * TOL  # a stalled optimizer: 16 mHa above FCI


class FakeOptimizer:
    """Stands in for run_vqe. Returns FCI exactly, except at `stall_at` lengths."""

    def __init__(self, stall_at=()):
        self.stall_at = set(stall_at)
        self.calls = []

    def __call__(self, qubit_op, ansatz, **kwargs):
        self.calls.append(qubit_op["length"])
        offset = STALL_HA if qubit_op["length"] in self.stall_at else 0.0
        e_elec = EXACT - E_NUC + offset
        return e_elec, [e_elec + 0.1, e_elec + 0.01, e_elec]  # 3 energy evaluations


def _fake_point(molecule, length):
    return {"qubit_op": {"length": length}, "e_nuc": E_NUC, "exact": EXACT, "n_qubits": 4,
            "n_orbitals": 2, "n_electrons": 2,
            "geometry_kind": {"H4": "square", "H6": "linear_chain"}.get(molecule, "diatomic")}


@pytest.fixture
def scan(tmp_path, monkeypatch):
    """run_scan wired to a temp results file and a two-point grid."""
    results = tmp_path / "vqe_bond_scan_results.json"
    monkeypatch.setattr(run_scan, "SCAN_RESULTS_PATH", results)
    monkeypatch.setattr(run_scan, "build_point", _fake_point)
    monkeypatch.setattr(run_scan, "build_uccsd_ansatz", lambda n_orb, n_el: SimpleNamespace(num_parameters=3))
    monkeypatch.setattr(run_scan, "scan_order", lambda molecule: [2.0, 1.0])
    monkeypatch.setattr(run_scan, "circuit_cost", lambda circuit: {"n_qubits": 4})  # MOLEQ-56
    optimizer = FakeOptimizer()
    monkeypatch.setattr(run_scan, "run_vqe", optimizer)
    return SimpleNamespace(path=results, optimizer=optimizer)


def _rows(path):
    return json.loads(path.read_text())["points"]


def test_converged_points_are_saved_with_every_field(scan):
    run_scan.run_scan(["H2"], resume=False)
    rows = _rows(scan.path)
    assert [r["bond_length_angstrom"] for r in rows] == [1.0, 2.0]  # saved sorted
    for r in rows:
        assert r["converged"] is True
        assert r["final_energy"] == pytest.approx(EXACT)
        assert r["iterations"] == 3
        assert r["n_parameters"] == 3
        # MOLEQ-56: per-evaluation total energy, nuclear repulsion added back
        assert len(r["energy_trace_ha"]) == r["iterations"]
        assert r["energy_trace_ha"][-1] == pytest.approx(r["final_energy"])
    assert json.loads(scan.path.read_text())["circuit_cost"] == {"H2": {"n_qubits": 4}}
    assert not scan.path.with_suffix(".tmp").exists()  # atomic write cleaned up


def test_stalled_optimizer_point_is_flagged_not_dropped(scan, monkeypatch):
    stalled = FakeOptimizer(stall_at={2.0})
    monkeypatch.setattr(run_scan, "run_vqe", stalled)
    run_scan.run_scan(["H2"], resume=False)

    rows = {r["bond_length_angstrom"]: r for r in _rows(scan.path)}
    assert set(rows) == {1.0, 2.0}               # the bad point is still a row
    assert rows[2.0]["converged"] is False
    assert rows[2.0]["error_ha"] == pytest.approx(STALL_HA)
    assert rows[2.0]["final_energy"] == pytest.approx(EXACT + STALL_HA)  # energy kept
    assert rows[2.0]["iterations"] == 3          # iteration count kept
    assert rows[1.0]["converged"] is True


def test_main_exits_nonzero_when_anything_is_flagged(scan, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["run_scan", "--molecules", "H2"])
    assert run_scan.main() == 0
    monkeypatch.setattr(run_scan, "run_vqe", FakeOptimizer(stall_at={1.0}))
    assert run_scan.main() == 1


def test_resume_skips_saved_points_and_does_not_duplicate(scan):
    sentinel = {"molecule": "H2", "bond_length_angstrom": 2.0, "n_qubits": 4, "n_parameters": 3,
                "final_energy": -0.123, "exact_energy": EXACT, "error_ha": 0.877,
                "iterations": 99, "converged": False}
    other = dict(sentinel, molecule="LiH")
    scan.path.write_text(json.dumps({"tolerance_ha": TOL, "points": [sentinel, other]}))

    run_scan.run_scan(["H2"], resume=True)

    assert scan.optimizer.calls == [1.0]          # only the missing point ran
    rows = _rows(scan.path)
    keys = [(r["molecule"], r["bond_length_angstrom"]) for r in rows]
    assert len(keys) == len(set(keys)) == 3       # no duplicates
    saved = next(r for r in rows if r["molecule"] == "H2" and r["bond_length_angstrom"] == 2.0)
    assert saved == sentinel                      # the saved point was not re-run or touched
    assert other in rows                          # other molecules' rows are kept


def test_resume_matches_lengths_after_rounding(scan):
    """A saved 2.0000000001 is the same grid point as 2.0 (rounded to 6 decimals)."""
    row = {"molecule": "H2", "bond_length_angstrom": 2.0000000001, "final_energy": EXACT,
           "exact_energy": EXACT, "error_ha": 0.0, "iterations": 1, "converged": True}
    scan.path.write_text(json.dumps({"tolerance_ha": TOL, "points": [row]}))
    run_scan.run_scan(["H2"], resume=True)
    assert scan.optimizer.calls == [1.0]
    assert len(_rows(scan.path)) == 2


def test_rerun_without_resume_replaces_points_instead_of_appending(scan):
    run_scan.run_scan(["H2"], resume=False)
    run_scan.run_scan(["H2"], resume=False)
    assert scan.optimizer.calls == [2.0, 1.0, 2.0, 1.0]
    assert len(_rows(scan.path)) == 2


@pytest.mark.parametrize(("molecule", "kind"), [("H4", "square"), ("H6", "linear_chain")])
def test_strong_correlation_rows_record_geometry_and_ansatz(scan, molecule, kind):
    """PRD §9.1: every H4/H6 row states its geometry kind and which ansatz produced it."""
    run_scan.run_scan([molecule], resume=False)
    for r in _rows(scan.path):
        assert r["geometry_kind"] == kind
        assert r["ansatz"] == "uccsd"


def test_ansatz_scan_keeps_every_seed_and_flags_misses(tmp_path, monkeypatch):
    """run_ansatz_scan.py: each seed is its own saved run; a stalled seed is flagged."""
    monkeypatch.setattr(run_ansatz_scan, "ANSATZ_SCAN_RESULTS_PATH", tmp_path / "ansatz.json")
    monkeypatch.setattr(run_ansatz_scan, "build_point", _fake_point)
    monkeypatch.setattr(run_ansatz_scan, "scan_order", lambda molecule: [1.0])
    monkeypatch.setattr(run_ansatz_scan, "build_ansatzes",
                        lambda n_qubits, n_electrons: {"fake_ansatz": object()})
    monkeypatch.setattr(run_ansatz_scan, "circuit_cost", lambda circuit: {"n_qubits": 4})

    def seeded(qubit_op, ansatz, seed, **kwargs):  # seed 100 stalls
        e_elec = EXACT - E_NUC + (STALL_HA if seed == 100 else 0.0)
        return e_elec, [e_elec]

    monkeypatch.setattr(run_ansatz_scan, "run_vqe", seeded)
    results = run_ansatz_scan.run_ansatz_scan(["H2"], n_workers=1)

    runs = results["molecules"]["H2"]["bond_lengths"]["1.0"]["fake_ansatz"]
    assert [r["seed"] for r in runs] == run_ansatz_scan.COMPARE_SEEDS
    assert [r["converged"] for r in runs] == [s != 100 for s in run_ansatz_scan.COMPARE_SEEDS]
    assert results["molecules"]["H2"]["circuit_cost"] == {"fake_ansatz": {"n_qubits": 4}}
