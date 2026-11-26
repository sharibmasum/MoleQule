"""End to end: build_hamiltonian -> map_to_qubits -> run_vqe, checked against FCI.

Run from the repo root:  python -m quantum.scripts.run_pipeline [H2]
Qubit count and HF start state come from the molecule, not hardcoded.
"""

import sys

from chem.chemistry import build_molecule, build_hamiltonian, classical_references
from quantum.qubit_mapping import build_hf_ansatz, map_to_qubits
from quantum.vqe import run_vqe

TOL = 1.6e-3  # chemical accuracy, Ha
SEEDS = list(range(20))

name = sys.argv[1] if len(sys.argv) > 1 else "H2"
mol = build_molecule(name)
ham = build_hamiltonian(mol)
qubit_op, e_nuc = map_to_qubits(ham)
_, _, fci = classical_references(mol)
print(f"{name}: {qubit_op.num_qubits} qubits")

ansatz = build_hf_ansatz(ham["n_orbitals"], ham["n_electrons"], reps=2)
assert ansatz.num_qubits == qubit_op.num_qubits

worst = 0.0
for seed in SEEDS:
    e_elec, history = run_vqe(qubit_op, ansatz, optimizer="L-BFGS-B", seed=seed)
    total = e_elec + e_nuc  # add the nuclear repulsion constant back
    err = abs(total - fci)
    worst = max(worst, err)
    print(f"seed {seed}: total {total:.8f}  FCI {fci:.8f}  error {err:.2e}")

assert worst < TOL, f"worst error {worst:.2e} Ha is above {TOL}"
print("OK")
