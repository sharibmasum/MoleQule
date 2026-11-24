"""Qubit-Hamiltonian helpers: map_to_qubits, HF-state / ansatz builders, tutorial loader, save/load."""

import json
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import efficient_su2
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit_nature.second_q.circuit.library import UCCSD, HartreeFock
from qiskit_nature.second_q.hamiltonians import ElectronicEnergy
from qiskit_nature.second_q.mappers import JordanWignerMapper

DEFAULT_H2_PATH = Path(__file__).parent / "data" / "h2_hamiltonian.json"


def map_to_qubits(hamiltonian):
    """Map chemistry's build_hamiltonian() dict to a qubit Hamiltonian (Jordan-Wigner).

    Takes the dict with h1, h2 (MO basis, chemist notation) and e_nuc.
    Returns (qubit_op, e_nuc): a SparsePauliOp for the electronic part only,
    plus the nuclear repulsion constant, which the caller adds back to the
    energy. Qubit count is 2 * n_orbitals (read it from qubit_op.num_qubits):
    4 for H2 / STO-3G, 12 for LiH / STO-3G.
    """
    electronic = ElectronicEnergy.from_raw_integrals(hamiltonian["h1"], hamiltonian["h2"])
    qubit_op = JordanWignerMapper().map(electronic.second_q_op())
    return qubit_op, hamiltonian["e_nuc"]


def hf_occupied_qubits(n_orbitals, n_electrons):
    """Qubit indices occupied in the Hartree-Fock state, under qiskit-nature's Jordan-Wigner.

    qiskit-nature uses block spin ordering: spin-up orbitals on qubits 0..n-1,
    spin-down on n..2n-1. A closed-shell molecule fills its lowest n_electrons/2
    orbitals in each block. H2 (n=2, 2e) -> [0, 2]; LiH (n=6, 4e) -> [0, 1, 6, 7].
    Checked against qiskit_nature.second_q.circuit.library.HartreeFock.
    """
    if n_electrons % 2:
        raise ValueError("only closed-shell (even electron count) molecules are supported")
    n_occ = n_electrons // 2
    if n_occ > n_orbitals:
        raise ValueError("more occupied orbitals than spatial orbitals")
    return list(range(n_occ)) + [n_orbitals + i for i in range(n_occ)]


def build_hf_ansatz(n_orbitals, n_electrons, reps=2, entanglement="reverse_linear"):
    """efficient_su2 ansatz on 2 * n_orbitals qubits that equals the HF state at all-zero angles.

    efficient_su2's CX entangling layers still act when every rotation angle is 0,
    so putting X gates directly on the HF-occupied qubits does NOT give the HF state
    at zero angles (the CX ladder scrambles the bitstring). Instead we start from
    the basis state that those CX layers map onto the HF bitstring, so
    ansatz(theta = 0) |0...0> = |HF> exactly.
    """
    n_qubits = 2 * n_orbitals
    variational = efficient_su2(n_qubits, reps=reps, entanglement=entanglement)

    hf = QuantumCircuit(n_qubits)
    hf.x(hf_occupied_qubits(n_orbitals, n_electrons))
    zero = variational.assign_parameters(np.zeros(variational.num_parameters))
    start = Statevector(hf).evolve(zero.inverse())   # CX-only circuit -> still a basis state
    index = int(np.argmax(np.abs(start.data)))
    start_qubits = [q for q in range(n_qubits) if (index >> q) & 1]

    ansatz = QuantumCircuit(n_qubits)
    if start_qubits:
        ansatz.x(start_qubits)
    ansatz.compose(variational, inplace=True)
    return ansatz


def build_uccsd_ansatz(n_orbitals, n_electrons):
    """UCCSD ansatz (HF reference + single/double excitations), pre-transpiled to basis gates.

    Unlike build_hf_ansatz's hardware-efficient efficient_su2 circuit, UCCSD is
    chemistry-motivated: at all-zero amplitudes it IS the HF state (qiskit-nature's
    own HartreeFock as the initial_state), and its excitation operators span the
    same single/double-excitation space that makes CCSD(T) essentially exact for
    H2 and LiH in STO-3G (see chem/data/classical_scan_results.json). That makes
    it reliably reach chemical accuracy from the HF start with zero random
    restarts, where efficient_su2 plateaus well short of it on LiH (MOLEQ-28).

    Transpiling to a fixed gate set once, here, matters a lot: StatevectorEstimator
    re-synthesizes UCCSD's unbound PauliEvolutionGate instructions from scratch on
    every call otherwise (~100x slower -- seconds per energy evaluation instead
    of milliseconds), which makes optimization impractically slow.
    """
    n_occ = n_electrons // 2
    mapper = JordanWignerMapper()
    ansatz = UCCSD(
        num_spatial_orbitals=n_orbitals,
        num_particles=(n_occ, n_occ),
        qubit_mapper=mapper,
        initial_state=HartreeFock(n_orbitals, (n_occ, n_occ), mapper),
    )
    return transpile(ansatz, basis_gates=["rx", "ry", "rz", "cx", "x"], optimization_level=1)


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