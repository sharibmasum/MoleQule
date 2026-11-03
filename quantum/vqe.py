"""qunautm computing is awesome ."""


import numpy as np 
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.circuit.library import efficient_su2
from qiskit.quantum_info import SparsePauliOp
from qiskit.primitives import StatevectorEstimator

def map_to_qubits(hamiltonian):
    """Convert a molecular Hamiltonian into a qubit Hamiltonian (e.g. Jordan-Wigner).

    TODO: implement using ashdiaspjdaosipdnaosdnasdaso-nature or PySCF + Qiskit operators
    """
    raise NotImplementedError


def run_vqe(qubit_hamiltonian, ansatz, optimizer, seed, n_starts=5):
    """Run VQE on `qubit_hamiltonian` and return (energy, convergence_history)."""
    rng = np.random.default_rng(seed)
    estimator = StatevectorEstimator()  # simulator
    best_energy, best_history = None, None

    for _ in range(n_starts):
        history = []

        def energy(x):
            e = float(estimator.run([(ansatz, qubit_hamiltonian, x)]).result()[0].data.evs)
            history.append(e)
            return e

        x0 = rng.uniform(-np.pi, np.pi, ansatz.num_parameters)
        result = minimize(energy, x0, method=optimizer, options={"maxiter": 2000})
        if best_energy is None or result.fun < best_energy:
            best_energy, best_history = float(result.fun), history

    return best_energy, best_history    

if __name__ == "__main__":
    # Saved H2 Hamiltonian from the IBM tutorial (0.735 A, 4 qubits, Jordan-Wigner)
    labels = ['IIII','IIIZ','IZII','IIZI','ZIII','IZIZ','IIZZ','ZIIZ','IZZI','ZZII','ZIZI','YYYY','XXYY','YYXX','XXXX']
    coeffs = [-0.09820182,-0.1740751,-0.1740751,0.2242933,0.2242933,0.16891402,0.1210099,0.16631441,0.16631441,0.1210099,0.17504456,0.04530451,0.04530451,0.04530451,0.04530451]
    H = SparsePauliOp(labels, coeffs=coeffs)

    # Ansatz: Hartree-Fock starting state, then adjustable gates
    ansatz = QuantumCircuit(4)
    ansatz.x([1, 3])
    ansatz.compose(efficient_su2(4, reps=2), inplace=True)

    energy, history = run_vqe(H, ansatz, optimizer="L-BFGS-B", seed=42)
    exact = np.linalg.eigvalsh(H.to_matrix()).min()
    print(f"VQE energy  : {energy:.6f} Ha")
    print(f"Exact energy: {exact:.6f} Ha")
    print(f"Error       : {abs(energy - exact):.2e}")
    print(f"Iterations  : {len(history)}")

   
