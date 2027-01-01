"""Regression test for run_classical_scan.py's save-vs-overwrite bug (MOLEQ-43).

Before this fix, every preset other than H2/LiH was unconditionally
recomputed on every invocation, with no way to ask for just one molecule.
That silently re-ran H4/H6 whenever N2 (say) was added, and CCSD(T)
convergence at square H4 @ 2.5 A flipped between two such runs -- changing
an already-committed, gate-passing result with no warning.

chemistry.classical_references is faked out (deterministic, instant) so this
tests only the save/skip/force bookkeeping, not real PySCF chemistry (that's
tests/test_chemistry.py's job).
"""

import json

import pytest

from chem import run_classical_scan


class _FakeMolecule:
    def __init__(self, length):
        self.length = length


def _fake_bond_length_scan(preset, lengths):
    return [_FakeMolecule(length) for length in lengths]


def _fake_classical_references(molecule):
    # hf, ccsd_t, exact -- deterministic, keyed only off the bond length.
    return -1.0, -1.0 - 0.001, -1.0 - 0.0011


@pytest.fixture
def fakes(monkeypatch, tmp_path):
    monkeypatch.setattr(run_classical_scan, "OUTPUT_FILE", tmp_path / "classical_scan_results.json")
    monkeypatch.setattr(run_classical_scan, "SCAN_LENGTHS", {"H2": [0.7], "Fake": [1.0, 2.0]})
    monkeypatch.setattr(run_classical_scan, "bond_length_scan", _fake_bond_length_scan)
    monkeypatch.setattr(run_classical_scan, "classical_references", _fake_classical_references)


def test_a_preset_already_saved_is_kept_byte_for_byte_by_default(fakes):
    run_classical_scan.run_classical_scan()
    with open(run_classical_scan.OUTPUT_FILE) as f:
        first = json.load(f)

    # A second plain run must not touch anything already saved.
    run_classical_scan.run_classical_scan()
    with open(run_classical_scan.OUTPUT_FILE) as f:
        second = json.load(f)

    assert first == second


def test_force_molecules_recomputes_only_the_named_preset(monkeypatch, fakes):
    run_classical_scan.run_classical_scan()

    calls = []
    real_bond_length_scan = _fake_bond_length_scan

    def counting_bond_length_scan(preset, lengths):
        calls.append(preset)
        return real_bond_length_scan(preset, lengths)

    monkeypatch.setattr(run_classical_scan, "bond_length_scan", counting_bond_length_scan)
    run_classical_scan.run_classical_scan(force_molecules=["Fake"])

    assert calls == ["Fake"]  # H2 was not recomputed


def test_an_unnamed_preset_is_added_without_disturbing_a_saved_one(monkeypatch, fakes):
    monkeypatch.setattr(run_classical_scan, "SCAN_LENGTHS", {"H2": [0.7]})
    run_classical_scan.run_classical_scan()

    monkeypatch.setattr(run_classical_scan, "SCAN_LENGTHS", {"H2": [0.7], "Fake": [1.0]})
    results = run_classical_scan.run_classical_scan()

    assert set(results) == {"H2", "Fake"}
    assert len(results["H2"]) == 1
    assert len(results["Fake"]) == 1


def test_a_longer_grid_adds_only_the_missing_points(monkeypatch, fakes):
    monkeypatch.setattr(run_classical_scan, "SCAN_LENGTHS", {"H2": [0.7, 1.5]})
    saved = run_classical_scan.run_classical_scan()["H2"]

    monkeypatch.setattr(run_classical_scan, "SCAN_LENGTHS", {"H2": [0.7, 1.1, 1.5]})
    monkeypatch.setattr(run_classical_scan, "classical_references", lambda molecule: (-2.0, -2.1, -2.1))
    rows = run_classical_scan.run_classical_scan()["H2"]

    assert [row["bond_length_angstrom"] for row in rows] == [0.7, 1.1, 1.5]
    assert [rows[0], rows[2]] == saved  # MOLEQ-58, NFR-01: saved rows untouched
    assert rows[1]["hf_energy_ha"] == -2.0
