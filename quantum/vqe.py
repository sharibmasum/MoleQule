"""VQE runner supporting L-BFGS-B and COBYLA with configurable multi-start restarts."""

import numpy as np
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.circuit.library import efficient_su2
from qiskit.quantum_info import SparsePauliOp
from qiskit.primitives import StatevectorEstimator

SUPPORTED_OPTIMIZERS = ("L-BFGS-B", "COBYLA")


def run_vqe(
    qubit_hamiltonian,
    ansatz,
    optimizer="L-BFGS-B",
    seed=42,
    n_starts=16,
    narrow_every=4,
    narrow_scale=0.1,
    maxiter=2000,
):
    """Run VQE on `qubit_hamiltonian` and return (energy, convergence_history).

    Restarts mix initial parameters sampled close to zero (near the
    ansatz's HF reference state) with ones sampled over the full
    [-pi, pi] range. Default is 1 narrow : 3 wide (narrow_every=4).
    """
    if optimizer not in SUPPORTED_OPTIMIZERS:
        raise ValueError(
            f"Unsupported optimizer '{optimizer}'. Choose from {SUPPORTED_OPTIMIZERS}."
        )

    rng = np.random.default_rng(seed)
    estimator = StatevectorEstimator()
    best_energy, best_history = None, None

    for i in range(n_starts):
        history = []

        def energy(x):
            e = float(estimator.run([(ansatz, qubit_hamiltonian, x)]).result()[0].data.evs)
            history.append(e)
            return e

        use_narrow = (narrow_every > 0) and (i % narrow_every == 0)
        init_scale = narrow_scale if use_narrow else np.pi
        x0 = rng.uniform(-init_scale, init_scale, ansatz.num_parameters)

        result = minimize(
            energy,
            x0,
            method=optimizer,
            options={"maxiter": maxiter},
        )
        if best_energy is None or result.fun < best_energy:
            best_energy, best_history = float(result.fun), history

    return best_energy, best_history