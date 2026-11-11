"""End to end: build_hamiltonian -> map_to_qubits -> run_vqe, checked against FCI."""

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import efficient_su2

from chem.chemistry import build_molecule, build_hamiltonian, classical_references
from quantum.qubit_mapping import map_to_qubits
from quantum.vqe import run_vqe

TOL = 1.6e-3  # chemical accuracy, Ha
SEEDS = list(range(20))
mol = build_molecule("H2")
qubit_op, e_nuc = map_to_qubits(build_hamiltonian(mol))
_, _, fci = classical_references(mol)
assert qubit_op.num_qubits == 4

# HF start state: with qiskit-nature's Jordan-Wigner ordering, the occupied
# orbital sits on qubits 0 (spin up) and 2 (spin down)
ansatz = QuantumCircuit(4)
ansatz.x([0, 2])
ansatz.compose(efficient_su2(4, reps=2), inplace=True)

worst = 0.0
for seed in SEEDS:
    e_elec, history = run_vqe(qubit_op, ansatz, optimizer="L-BFGS-B", seed=seed)
    total = e_elec + e_nuc  # add the nuclear repulsion constant back
    err = abs(total - fci)
    worst = max(worst, err)
    print(f"seed {seed}: total {total:.8f}  FCI {fci:.8f}  error {err:.2e}")

assert worst < TOL, f"worst error {worst:.2e} Ha is above {TOL}"
print("OK")