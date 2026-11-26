"""Compare two ansatzes on the same molecule's Hamiltonian, optimizer, and seeds.

Runs both through the shared run_vqe() (quantum/vqe.py) so the comparison
exercises the real VQE loop rather than a reimplementation of it. Saves
final energy + convergence history for each (ansatz, seed) to a committed
JSON file; quantum/scripts/analyze_results.py turns that into the written summary.

Run from the repo root:  python -m quantum.scripts.compare_ansatzes [H2|LiH]   (default H2)
Qubit count and HF start state come from the molecule (MOLEQ-27), not hardcoded.
"""

import json
import sys
from pathlib import Path

from chem.chemistry import build_molecule, build_hamiltonian, classical_references
from quantum.qubit_mapping import build_hf_ansatz, map_to_qubits
from quantum.vqe import run_vqe

TOL = 1.6e-3  # chemical accuracy, Ha
SEEDS = [42, 100, 2026]

MOLECULE = sys.argv[1] if len(sys.argv) > 1 else "H2"
DATA_DIR = Path(__file__).parent.parent / "data"
RESULTS_PATH = DATA_DIR / (
    "vqe_ansatz_comparison_results.json" if MOLECULE == "H2"
    else f"vqe_ansatz_comparison_results_{MOLECULE}.json"
)

mol = build_molecule(MOLECULE)
ham = build_hamiltonian(mol)
qubit_op, e_nuc = map_to_qubits(ham)
_, _, fci = classical_references(mol)
n_orbitals, n_electrons = ham["n_orbitals"], ham["n_electrons"]

# HF start state is built into each ansatz: all-zero angles = HF exactly,
# for any closed-shell molecule (see build_hf_ansatz in qubit_mapping.py)
ansatzes = {
    "ansatz_1_su2_reps2": build_hf_ansatz(n_orbitals, n_electrons, reps=2),
    "ansatz_2_su2_linear_reps3": build_hf_ansatz(n_orbitals, n_electrons, reps=3,
                                                 entanglement="linear"),
}
for ansatz in ansatzes.values():
    assert ansatz.num_qubits == qubit_op.num_qubits

if __name__ == "__main__":
    print(f"{MOLECULE}: {qubit_op.num_qubits} qubits, FCI {fci:.8f} Ha")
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
