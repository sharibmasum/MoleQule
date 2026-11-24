"""VQE runner supporting L-BFGS-B and COBYLA with configurable multi-start restarts.

Supports an optional analytic (reverse-mode) gradient for L-BFGS-B, which is
dramatically cheaper than SciPy's default finite-difference gradient for
many-parameter ansatzes (one reverse sweep instead of ~2*n_params energy
evaluations per step). Also supports running restarts in parallel worker
processes, and a fixed single starting point (x0) for ansatzes like UCCSD
that are deterministic from the Hartree-Fock state and don't need restarts.
"""

import multiprocessing as mp
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from qiskit.primitives import StatevectorEstimator
from qiskit_algorithms.gradients import ReverseEstimatorGradient
from scipy.optimize import minimize

SUPPORTED_OPTIMIZERS = ("L-BFGS-B", "COBYLA")


def _run_one_restart(qubit_hamiltonian, ansatz, optimizer, x0, maxiter, use_analytic_gradient):
    """One independent VQE restart from `x0`: returns (final energy, convergence history).

    Lives at module level so worker processes can import and run it.
    """
    estimator = StatevectorEstimator()
    history = []

    def energy(x):
        e = float(estimator.run([(ansatz, qubit_hamiltonian, x)]).result()[0].data.evs)
        history.append(e)
        return e

    kwargs = {}
    if use_analytic_gradient and optimizer == "L-BFGS-B":
        gradient = ReverseEstimatorGradient()

        def jac(x):
            return np.array(gradient.run([ansatz], [qubit_hamiltonian], [x]).result().gradients[0])

        kwargs["jac"] = jac

    result = minimize(energy, x0, method=optimizer, options={"maxiter": maxiter}, **kwargs)
    return float(result.fun), history


_POOL = None
_POOL_SIZE = 0


def _get_pool(n_workers):
    """One worker pool, reused across run_vqe() calls (starting workers re-imports qiskit, which is slow)."""
    global _POOL, _POOL_SIZE
    if _POOL is None or _POOL_SIZE != n_workers:
        if _POOL is not None:
            _POOL.shutdown()
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ.setdefault(var, "1")
        _POOL = ProcessPoolExecutor(max_workers=n_workers, mp_context=mp.get_context("spawn"))
        _POOL_SIZE = n_workers
    return _POOL


def run_vqe(
    qubit_hamiltonian,
    ansatz,
    optimizer="L-BFGS-B",
    seed=42,
    n_starts=16,
    narrow_every=4,
    narrow_scale=0.1,
    maxiter=2000,
    n_workers=1,
    use_analytic_gradient=False,
    x0=None,
):
    """Run VQE on `qubit_hamiltonian` and return (energy, convergence_history).

    Restarts mix initial parameters sampled close to zero (near the ansatz's
    HF reference state) with ones sampled over the full [-pi, pi] range.
    Default is 1 narrow : 3 wide (narrow_every=4).

    Pass `x0` to run a single deterministic restart from that point instead
    (ignores seed/n_starts/narrow_*) -- for ansatzes like UCCSD that are
    HF-state-at-zero-angles and don't need random restarts.

    `use_analytic_gradient=True` uses a reverse-mode gradient for L-BFGS-B
    instead of SciPy's finite-difference default. Cheap for any number of
    parameters, but the ansatz must be transpiled to a fixed gate set first
    (an unbound PauliEvolutionGate-based circuit, e.g. from UCCSD, is
    re-synthesized on every evaluation otherwise, ~100x slower).

    `n_workers > 1` runs the restarts in parallel worker processes. The
    starting points are drawn up front in the same order the sequential loop
    uses, and the best restart is picked in the same order, so the answer for
    a given seed does not depend on n_workers. Scripts using n_workers > 1
    must be started under `if __name__ == "__main__":`.
    """
    if optimizer not in SUPPORTED_OPTIMIZERS:
        raise ValueError(f"Unsupported optimizer '{optimizer}'. Choose from {SUPPORTED_OPTIMIZERS}.")

    if x0 is not None:
        starts = [np.asarray(x0, dtype=float)]
    else:
        rng = np.random.default_rng(seed)
        starts = []
        for i in range(n_starts):
            use_narrow = (narrow_every > 0) and (i % narrow_every == 0)
            init_scale = narrow_scale if use_narrow else np.pi
            starts.append(rng.uniform(-init_scale, init_scale, ansatz.num_parameters))

    n_workers = max(1, min(n_workers, len(starts)))
    args = [(qubit_hamiltonian, ansatz, optimizer, x, maxiter, use_analytic_gradient) for x in starts]
    if n_workers == 1:
        outcomes = [_run_one_restart(*a) for a in args]
    else:
        pool = _get_pool(n_workers)
        futures = [pool.submit(_run_one_restart, *a) for a in args]
        outcomes = [f.result() for f in futures]

    best_energy, best_history = None, None
    for energy, history in outcomes:
        if best_energy is None or energy < best_energy:
            best_energy, best_history = energy, history

    return best_energy, best_history
