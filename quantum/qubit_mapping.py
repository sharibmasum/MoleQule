"""Qubit-Hamiltonian helpers: map_to_qubits, save_hamiltonian, load_hamiltonian."""

import json
from pathlib import Path

from qiskit.quantum_info import SparsePauliOp

DEFAULT_H2_PATH = Path(__file__).parent / "data" / "h2_hamiltonian.json"


def map_to_qubits(hamiltonian):
    """Convert a molecular Hamiltonian into a qubit Hamiltonian (e.g. Jordan-Wigner).

    TODO (later): derive this from a real PySCF Hamiltonian via Jordan-Wigner.
    For now it ignores `hamiltonian` and returns the saved tutorial H2 Hamiltonian.
    """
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