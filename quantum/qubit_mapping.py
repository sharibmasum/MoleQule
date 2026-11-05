"""Qubit-Hamiltonian helpers: map_to_qubits, load_tutorial_hamiltonian, save_hamiltonian, load_hamiltonian."""

import json
from pathlib import Path

from qiskit.quantum_info import SparsePauliOp
from qiskit_nature.second_q.hamiltonians import ElectronicEnergy
from qiskit_nature.second_q.mappers import JordanWignerMapper

DEFAULT_H2_PATH = Path(__file__).parent / "data" / "h2_hamiltonian.json"


def map_to_qubits(hamiltonian):
    """Map chemistry's build_hamiltonian() dict to a qubit Hamiltonian (Jordan-Wigner).

    Takes the dict with h1, h2 (MO basis, chemist notation) and e_nuc.
    Returns (qubit_op, e_nuc): a SparsePauliOp for the electronic part only,
    plus the nuclear repulsion constant, which the caller adds back to the
    energy. For H2 / STO-3G this is 4 qubits.
    """
    electronic = ElectronicEnergy.from_raw_integrals(hamiltonian["h1"], hamiltonian["h2"])
    qubit_op = JordanWignerMapper().map(electronic.second_q_op())
    return qubit_op, hamiltonian["e_nuc"]


def load_tutorial_hamiltonian():
    """Week-1 path, kept restorable: the saved IBM-tutorial H2 Hamiltonian."""
    return load_hamiltonian(DEFAULT_H2_PATH)

def save_hamiltonian(op: SparsePauliOp, path):
    data = [[label, c.real, c.imag] for label, c in op.to_list()]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(data, f, indent=2)


def load_hamiltonian(path) -> SparsePauliOp:
    with open(path) as f:
        data = json.load(f)
    return SparsePauliOp.from_list([(label, complex(re, im)) for label, re, im in data])