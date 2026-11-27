"""Regression tests for the shared VQE bond-length scan configuration."""

import json

import pytest

from chem.chemistry import SCAN_LENGTHS
from quantum.scan_config import BOND_LENGTHS, build_point, SCAN_RESULTS_PATH


def test_strong_correlation_lengths_match_classical_grid():
    assert BOND_LENGTHS["H4"] == SCAN_LENGTHS["H4"]
    assert BOND_LENGTHS["H6"] == SCAN_LENGTHS["H6"]


@pytest.mark.parametrize(
    ("molecule", "length", "n_qubits", "n_electrons"),
    [
        ("H4", 1.0, 8, 4),
        ("H6", 1.0, 12, 6),
    ],
)
def test_build_point_supports_strong_correlation_molecules(
    molecule, length, n_qubits, n_electrons
):
    point = build_point(molecule, length)

    assert point["n_qubits"] == n_qubits
    assert point["n_orbitals"] == n_qubits // 2
    assert point["n_electrons"] == n_electrons
    assert point["qubit_op"].num_qubits == n_qubits
    assert isinstance(point["exact"], float)


@pytest.mark.parametrize("molecule", ["H4", "H6"])
def test_saved_results_contain_every_strong_correlation_point(molecule):
    with open(SCAN_RESULTS_PATH) as f:
        results = json.load(f)

    rows = {
        round(row["bond_length_angstrom"], 6): row
        for row in results["points"]
        if row["molecule"] == molecule
    }
    assert set(rows) == {round(length, 6) for length in BOND_LENGTHS[molecule]}

    for row in rows.values():
        assert isinstance(row["converged"], bool)
        assert isinstance(row["final_energy"], float)
        assert isinstance(row["iterations"], int)
