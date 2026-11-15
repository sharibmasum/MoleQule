"""qunautm computing is awesome ."""


import multiprocessing as mp
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np 
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.circuit.library import efficient_su2
from qiskit.quantum_info import SparsePauliOp
from qiskit.primitives import StatevectorEstimator


def _run_one_restart(qubit_hamiltonian, ansatz, optimizer, x0):
    """One independent VQE restart from `x0`: returns (final energy, convergence history).

    Lives at module level so worker processes can import and run it.
    """
    estimator = StatevectorEstimator()  # simulator
    history = []

    def energy(x):
        e = float(estimator.run([(ansatz, qubit_hamiltonian, x)]).result()[0].data.evs)
        history.append(e)
        return e

    result = minimize(energy, x0, method=optimizer, options={"maxiter": 2000})
    return float(result.fun), history


_POOL = None
_POOL_SIZE = 0


def _get_pool(n_workers):
    """One worker pool, reused across run_vqe() calls (starting workers re-imports qiskit, which is slow)."""
    global _POOL, _POOL_SIZE
    if _POOL is None or _POOL_SIZE != n_workers:
        if _POOL is not None:
            _POOL.shutdown()
        # One thread per worker: otherwise every worker's numpy also spawns
        # threads and the processes fight over the same cores.
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ.setdefault(var, "1")
        _POOL = ProcessPoolExecutor(max_workers=n_workers, mp_context=mp.get_context("spawn"))
        _POOL_SIZE = n_workers
    return _POOL


def run_vqe(qubit_hamiltonian, ansatz, optimizer, seed, n_starts=16, n_workers=1):
    """Run VQE on `qubit_hamiltonian` and return (energy, convergence_history).

    Restarts mix initial parameters sampled close to zero (near the
    ansatz's HF reference state) with ones sampled over the full
    [-pi, pi] range. Which range avoids this ansatz's local minima is
    Hamiltonian-dependent - one Hamiltonian lands near the HF energy
    with wide-only starts ~75% of the time, another does the opposite
    with narrow-only starts 100% of the time - so restarts mix both
    (1 narrow : 3 wide) rather than using a single fixed range.

    n_workers > 1 runs the restarts in parallel worker processes. The starting
    points are drawn up front in the same order as the sequential loop used to,
    and the best restart is picked in the same order, so the answer for a given
    seed does not depend on n_workers. n_workers=1 (the default) runs in this
    process; scripts that use n_workers > 1 must be started under
    `if __name__ == "__main__":`.
    """
    rng = np.random.default_rng(seed)
    starts = []
    for i in range(n_starts):
        init_scale = 0.1 if i % 4 == 0 else np.pi
        starts.append(rng.uniform(-init_scale, init_scale, ansatz.num_parameters))

    n_workers = max(1, min(n_workers, n_starts))
    if n_workers == 1:
        outcomes = [_run_one_restart(qubit_hamiltonian, ansatz, optimizer, x0) for x0 in starts]
    else:
        pool = _get_pool(n_workers)
        futures = [pool.submit(_run_one_restart, qubit_hamiltonian, ansatz, optimizer, x0)
                   for x0 in starts]
        outcomes = [f.result() for f in futures]

    best_energy, best_history = None, None
    for energy, history in outcomes:
        if best_energy is None or energy < best_energy:
            best_energy, best_history = energy, history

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