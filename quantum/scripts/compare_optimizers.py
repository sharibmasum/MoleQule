"""Compare COBYLA vs L-BFGS-B and validate the restart strategy across H2 scan & LiH.

Run from repo root:
    python -m quantum.scripts.compare_optimizers
"""

import json
import time
from pathlib import Path

from qiskit import QuantumCircuit
from qiskit.circuit.library import efficient_su2

from chem.chemistry import build_hamiltonian, build_molecule, classical_references
from quantum.qubit_mapping import map_to_qubits
from quantum.vqe import run_vqe

TOL = 1.6e-3  # chemical accuracy (Ha)
SEEDS = [42, 100, 2026]
OPTIMIZERS = ["COBYLA", "L-BFGS-B"]
RESULTS_PATH = Path(__file__).parent.parent / "data" / "optimizer_comparison_results.json"

# Test suite: H2 equilibrium + compressed/stretched + LiH equilibrium/stretched
# LiH in STO-3G is 12 qubits, so we cap n_starts, maxiter, and seeds to keep
# single-core StatevectorEstimator runtime manageable.
BENCHMARKS = [
    {"label": "H2_0.50A", "preset": "H2", "bond_length": 0.50, "reps": 2, "n_starts": 16, "maxiter": 2000},
    {"label": "H2_0.735A_eq", "preset": "H2", "bond_length": 0.735, "reps": 2, "n_starts": 16, "maxiter": 2000},
    {"label": "H2_1.50A", "preset": "H2", "bond_length": 1.50, "reps": 2, "n_starts": 16, "maxiter": 2000},
    {"label": "H2_2.50A_dissoc", "preset": "H2", "bond_length": 2.50, "reps": 2, "n_starts": 16, "maxiter": 2000},
    {"label": "LiH_1.60A_eq", "preset": "LiH", "bond_length": 1.60, "reps": 1, "n_starts": 4, "maxiter": 150, "seeds": [42, 100]},
    {"label": "LiH_2.50A_stretch", "preset": "LiH", "bond_length": 2.50, "reps": 1, "n_starts": 4, "maxiter": 150, "seeds": [42, 100]},
]


def build_hf_ansatz(n_orbitals, n_electrons, reps=2):
    """Build HF initial state + efficient_su2 in Qiskit Nature's JW ordering."""
    n_qubits = 2 * n_orbitals
    n_occ = n_electrons // 2
    hf_qubits = list(range(n_occ)) + list(range(n_orbitals, n_orbitals + n_occ))

    qc = QuantumCircuit(n_qubits)
    qc.x(hf_qubits)
    qc.compose(efficient_su2(n_qubits, reps=reps), inplace=True)
    return qc


def save_results(results):
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)


def main():
    all_results = {}

    for case in BENCHMARKS:
        label = case["label"]
        seeds = case.get("seeds", SEEDS)
        maxiter = case.get("maxiter", 2000)

        print(f"\n=== {label} ({case['preset']} @ {case['bond_length']} A) ===")
        mol = build_molecule(case["preset"], bond_length=case["bond_length"])
        ham = build_hamiltonian(mol)
        qubit_op, e_nuc = map_to_qubits(ham)
        hf, _, fci = classical_references(mol)

        ansatz = build_hf_ansatz(ham["n_orbitals"], ham["n_electrons"], reps=case["reps"])
        all_results[label] = {
            "preset": case["preset"],
            "bond_length": case["bond_length"],
            "n_qubits": qubit_op.num_qubits,
            "n_params": ansatz.num_parameters,
            "n_starts": case["n_starts"],
            "maxiter": maxiter,
            "hf_energy": hf,
            "fci_energy": fci,
            "optimizers": {},
        }

        for opt in OPTIMIZERS:
            runs = []
            for seed in seeds:
                t0 = time.perf_counter()
                e_elec, history = run_vqe(
                    qubit_op,
                    ansatz,
                    optimizer=opt,
                    seed=seed,
                    n_starts=case["n_starts"],
                    maxiter=maxiter,
                )
                elapsed = time.perf_counter() - t0
                total = e_elec + e_nuc
                err = abs(total - fci)
                passed = err < TOL

                runs.append({
                    "seed": seed,
                    "final_energy": total,
                    "error_ha": err,
                    "error_mha": err * 1000.0,
                    "evals": len(history),
                    "elapsed_s": round(elapsed, 2),
                    "within_chem_acc": passed,
                })
                status = "PASS" if passed else "FAIL"
                print(
                    f"  [{opt:<8}] seed={seed:<4} | E={total:.6f} Ha | "
                    f"err={err*1000:7.3f} mHa | evals={len(history):<5} | "
                    f"{elapsed:5.1f}s | {status}"
                )

            all_results[label]["optimizers"][opt] = runs

        # Save after each benchmark so progress is never lost
        save_results(all_results)
        print(f"  -> Saved progress to {RESULTS_PATH}")

    print(f"\nAll benchmarks complete. Results saved to {RESULTS_PATH}")


if __name__ == "__main__":
    main()