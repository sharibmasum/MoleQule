"""Regression tests for the ansatz builders in quantum/qubit_mapping.py (LM-01, MOLEQ-36).

Formalizes and extends the old manual sanity checks
(quantum/scripts/check_hf_state.py, check_h2_hamiltonian.py), which printed
and asserted by hand and were never collected by pytest -- same reason
tests/test_chemistry.py replaced chem's old __main__ check scripts.
Both ansatz builders are size-agnostic (CLAUDE.md), so every check here
is parametrized across H2/LiH/H4/H6, not hardcoded to one molecule.
"""

import json

import numpy as np
import pytest
from qiskit.quantum_info import Statevector
from qiskit_nature.second_q.circuit.library import HartreeFock
from qiskit_nature.second_q.mappers import JordanWignerMapper

from chem.chemistry import build_hamiltonian, build_molecule, classical_references
from quantum.qubit_mapping import (
    DEFAULT_H2_PATH,
    build_hf_ansatz,
    build_uccsd_ansatz,
    hf_occupied_qubits,
    load_hamiltonian,
    map_to_qubits,
)
from quantum.scan_config import SCAN_RESULTS_PATH

TOL = 1e-8  # Ha; these are exact-state checks, not optimizer results
MOLECULES = ["H2", "LiH", "H4", "H6"]


@pytest.fixture(scope="module", params=MOLECULES)
def molecule_point(request):
    mol = build_molecule(request.param)
    ham = build_hamiltonian(mol)
    qubit_op, e_nuc = map_to_qubits(ham)
    hf_energy = classical_references(mol)[0]
    return {
        "name": request.param,
        "n_orbitals": ham["n_orbitals"],
        "n_electrons": ham["n_electrons"],
        "qubit_op": qubit_op,
        "e_nuc": e_nuc,
        "hf_energy": hf_energy,
    }


def test_qubit_count_is_twice_the_orbital_count(molecule_point):
    assert molecule_point["qubit_op"].num_qubits == 2 * molecule_point["n_orbitals"]


def test_hf_occupied_qubits_matches_qiskit_natures_own_hartree_fock(molecule_point):
    n, ne = molecule_point["n_orbitals"], molecule_point["n_electrons"]
    occupied = hf_occupied_qubits(n, ne)

    reference = HartreeFock(n, (ne // 2, ne // 2), JordanWignerMapper())
    ref_index = int(np.argmax(np.abs(Statevector(reference).data)))
    ref_occupied = [q for q in range(2 * n) if (ref_index >> q) & 1]

    assert occupied == ref_occupied


@pytest.mark.parametrize(("n_orbitals", "n_electrons", "expected"), [
    (2, 2, [0, 2]),              # H2
    (6, 4, [0, 1, 6, 7]),        # LiH
    (4, 4, [0, 1, 4, 5]),        # H4
    (6, 6, [0, 1, 2, 6, 7, 8]),  # H6
])
def test_hf_occupied_qubits_block_spin_ordering(n_orbitals, n_electrons, expected):
    # Explicit values pinned as a readable regression guard, alongside the
    # qiskit-nature cross-check above.
    assert hf_occupied_qubits(n_orbitals, n_electrons) == expected


def test_hf_occupied_qubits_rejects_open_shell_electron_counts():
    with pytest.raises(ValueError, match="closed-shell"):
        hf_occupied_qubits(4, 3)


def test_hf_occupied_qubits_rejects_more_electrons_than_orbitals():
    with pytest.raises(ValueError, match="more occupied orbitals"):
        hf_occupied_qubits(2, 6)


def test_build_hf_ansatz_at_zero_angles_is_the_hf_state(molecule_point):
    n, ne = molecule_point["n_orbitals"], molecule_point["n_electrons"]
    ansatz = build_hf_ansatz(n, ne)
    zero = ansatz.assign_parameters(np.zeros(ansatz.num_parameters))
    energy = Statevector(zero).expectation_value(molecule_point["qubit_op"]).real + molecule_point["e_nuc"]
    assert energy == pytest.approx(molecule_point["hf_energy"], abs=TOL)


def test_build_uccsd_ansatz_at_zero_amplitudes_is_the_hf_state(molecule_point):
    n, ne = molecule_point["n_orbitals"], molecule_point["n_electrons"]
    ansatz = build_uccsd_ansatz(n, ne)
    zero = ansatz.assign_parameters(np.zeros(ansatz.num_parameters))
    energy = Statevector(zero).expectation_value(molecule_point["qubit_op"]).real + molecule_point["e_nuc"]
    assert energy == pytest.approx(molecule_point["hf_energy"], abs=TOL)


def test_saved_h2_hamiltonian_lowest_eigenvalue_matches_sto3g_ground_state():
    # Formalizes quantum/scripts/check_h2_hamiltonian.py.
    h = load_hamiltonian(DEFAULT_H2_PATH)
    lowest = np.linalg.eigvalsh(h.to_matrix()).min()
    assert lowest == pytest.approx(-1.1373, abs=1e-3)


def test_uccsd_is_pretranspiled_to_basis_gates(molecule_point):
    # Un-transpiled UCCSD makes StatevectorEstimator ~100x slower (qubit_mapping.py).
    ansatz = build_uccsd_ansatz(molecule_point["n_orbitals"], molecule_point["n_electrons"])
    assert set(ansatz.count_ops()) <= {"rx", "ry", "rz", "cx", "x"}


def test_uccsd_builder_size_matches_every_saved_scan_molecule():
    # Size-agnostic builder (CLAUDE.md): qubits/parameters match what the
    # committed scan recorded for every molecule -- a regression guard on NFR-01.
    with open(SCAN_RESULTS_PATH) as f:
        saved_scan = json.load(f)

    seen = {}
    for row in saved_scan["points"]:
        seen.setdefault(row["molecule"], (row["n_qubits"], row["n_parameters"]))
    assert seen, "no saved scan rows"
    for molecule, (n_qubits, n_parameters) in seen.items():
        mol = build_molecule(molecule)
        ansatz = build_uccsd_ansatz(mol.nao, mol.nelectron)
        assert (ansatz.num_qubits, ansatz.num_parameters) == (n_qubits, n_parameters), molecule
