"""Compare two ansatzes on the same H2 Hamiltonian, optimizer, and seeds.

Runs both through the shared run_vqe() (quantum/vqe.py) so the comparison
exercises the real VQE loop rather than a reimplementation of it. Saves
final energy + convergence history for each (ansatz, seed) to a committed
JSON file; quantum/analyze_results.py turns that into the written summary.
"""

import json
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import efficient_su2

from chem.chemistry import build_molecule, build_hamiltonian, classical_references
from quantum.qubit_mapping import map_to_qubits
from quantum.vqe import run_vqe

TOL = 1.6e-3  # chemical accuracy, Ha
SEEDS = [42, 100, 2026]
RESULTS_PATH = Path(__file__).parent / "data" / "vqe_ansatz_comparison_results.json"

mol = build_molecule("H2")
qubit_op, e_nuc = map_to_qubits(build_hamiltonian(mol))
_, _, fci = classical_references(mol)
assert qubit_op.num_qubits == 4

# HF start state: with qiskit-nature's Jordan-Wigner ordering, the occupied
# orbital sits on qubits 0 (spin up) and 2 (spin down) -- same as run_pipeline.py
ansatzes = {
    "ansatz_1_su2_reps2": QuantumCircuit(4),
    "ansatz_2_su2_linear_reps3": QuantumCircuit(4),
}
ansatzes["ansatz_1_su2_reps2"].x([0, 2])
ansatzes["ansatz_1_su2_reps2"].compose(efficient_su2(4, reps=2), inplace=True)

ansatzes["ansatz_2_su2_linear_reps3"].x([0, 2])
ansatzes["ansatz_2_su2_linear_reps3"].compose(efficient_su2(4, reps=3, entanglement="linear"), inplace=True)

if __name__ == "__main__":
    all_results = {}
    worst = 0.0

    for name, ansatz in ansatzes.items():
        all_results[name] = []
        for seed in SEEDS:
            print(f"Running {name} with seed {seed}...")
            e_elec, history = run_vqe(qubit_op, ansatz, optimizer="L-BFGS-B", seed=seed)
            total = e_elec + e_nuc
            err = abs(total - fci)
            worst = max(worst, err)
            all_results[name].append({
                "seed": seed,
                "final_energy": total,
                "exact_energy": fci,
                "error_ha": err,
                "iterations": len(history),
                "history": history,
            })
            print(f"  total {total:.8f} Ha | FCI {fci:.8f} Ha | error {err:.2e} Ha | iters {len(history)}")

    assert worst < TOL, f"worst error {worst:.2e} Ha is above {TOL}"

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(RESULTS_PATH, "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"\nResults saved to {RESULTS_PATH}")
    print("OK")
