import json
import numpy as np
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.circuit.library import efficient_su2
from qiskit.quantum_info import SparsePauliOp
from qiskit.primitives import StatevectorEstimator

def run_vqe_detailed(qubit_hamiltonian, ansatz, optimizer, seed, n_starts=16):
    rng = np.random.default_rng(seed)
    estimator = StatevectorEstimator()
    best_energy, best_history = None, None
    restart_logs = []

    for i in range(n_starts):
        history = []
        def energy(x):
            e = float(estimator.run([(ansatz, qubit_hamiltonian, x)]).result()[0].data.evs)
            history.append(e)
            return e

        init_scale = 0.1 if i % 4 == 0 else np.pi
        init_range_name = "narrow (0.1)" if i % 4 == 0 else "wide (pi)"
        x0 = rng.uniform(-init_scale, init_scale, ansatz.num_parameters)
        
        result = minimize(energy, x0, method=optimizer, options={"maxiter": 2000})
        
        restart_logs.append({
            "restart_index": i,
            "init_range": init_range_name,
            "final_energy": float(result.fun),
            "iterations": len(history),
            "history": history
        })

        if best_energy is None or result.fun < best_energy:
            best_energy, best_history = float(result.fun), history

    return best_energy, best_history, restart_logs

if __name__ == "__main__":
    labels = ['IIII','IIIZ','IZII','IIZI','ZIII','IZIZ','IIZZ','ZIIZ','IZZI','ZZII','ZIZI','YYYY','XXYY','YYXX','XXXX']
    coeffs = [-0.09820182,-0.1740751,-0.1740751,0.2242933,0.2242933,0.16891402,0.1210099,0.16631441,0.16631441,0.1210099,0.17504456,0.04530451,0.04530451,0.04530451,0.04530451]
    H = SparsePauliOp(labels, coeffs=coeffs)
    exact = np.linalg.eigvalsh(H.to_matrix()).min()

    # Define both ansatzes
    ansatzes = {
        "ansatz_1_su2_reps2": QuantumCircuit(4),
        "ansatz_2_su2_linear_reps3": QuantumCircuit(4)
    }
    ansatzes["ansatz_1_su2_reps2"].x([1, 3])
    ansatzes["ansatz_1_su2_reps2"].compose(efficient_su2(4, reps=2), inplace=True)

    ansatzes["ansatz_2_su2_linear_reps3"].x([1, 3])
    ansatzes["ansatz_2_su2_linear_reps3"].compose(efficient_su2(4, reps=3, entanglement='linear'), inplace=True)

    seeds = [42, 100, 2026]
    all_results = {}

    for name, ansatz in ansatzes.items():
        all_results[name] = []
        for seed in seeds:
            print(f"Running {name} with seed {seed}...")
            energy, history, restarts = run_vqe_detailed(H, ansatz, optimizer="L-BFGS-B", seed=seed)
            error = abs(energy - exact)
            all_results[name].append({
                "seed": seed,
                "best_energy": energy,
                "exact_energy": exact,
                "error_ha": error,
                "total_evaluations": sum(r["iterations"] for r in restarts),
                "restarts": restarts
            })

    # Save to a committed results file
    with open("vqe_ansatz_comparison_results.json", "w") as f:
        json.dump(all_results, f, indent=2)
    print("Results saved to vqe_ansatz_comparison_results.json")