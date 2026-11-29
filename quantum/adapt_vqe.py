"""ADAPT-VQE (Grimsley et al., arXiv:1812.11173): grow the ansatz one operator at a time.

Fallback ansatz for strong correlation (PRD §3, FR-33, Gate P2-3). The operator
pool is the same single/double excitation space UCCSD draws from. Each ADAPT
iteration (1) measures the energy gradient of every pool operator at the current
state, (2) appends the operator with the largest |gradient|, and (3) re-optimizes
all amplitudes so far (L-BFGS-B, analytic gradient). It stops when the pool
gradient norm drops below `grad_tol`, or at `max_operators`.

The ansatz is |psi> = prod_k exp(-i theta_k A_k) |HF> (A_k Hermitian), simulated
as an exact noiseless statevector with sparse linear algebra -- the same
numerical model as StatevectorEstimator, but with an adjoint-method gradient so
a growing operator list stays cheap. FCI is NEVER used by the algorithm; callers
compare the result to FCI afterwards, exactly like the UCCSD scan.
"""

import numpy as np
from qiskit_nature.second_q.circuit.library import UCCSD
from qiskit_nature.second_q.mappers import JordanWignerMapper
from scipy.optimize import minimize
from scipy.sparse.linalg import expm_multiply

from quantum.qubit_mapping import hf_occupied_qubits


def build_excitation_pool(n_orbitals, n_electrons):
    """Hermitian generators A_k (sparse matrices) for every UCCSD single/double excitation.

    Taken from qiskit-nature's UCCSD so the pool is exactly UCCSD's excitation
    space under the same Jordan-Wigner mapping; the circuit is exp(-i theta A).
    Returns (matrices, excitation_list); excitation_list[k] = (occupied, virtual)
    spin-orbital indices for matrices[k].
    """
    n_occ = n_electrons // 2
    ucc = UCCSD(n_orbitals, (n_occ, n_occ), JordanWignerMapper())
    matrices = [op.to_matrix(sparse=True).tocsr() for op in ucc.operators]
    return matrices, list(ucc.excitation_list)


def hf_statevector(n_orbitals, n_electrons):
    """Computational-basis HF state, in qiskit's little-endian qubit order."""
    state = np.zeros(2 ** (2 * n_orbitals), dtype=complex)
    state[sum(1 << q for q in hf_occupied_qubits(n_orbitals, n_electrons))] = 1.0
    return state


def _evolve(amps, ops, psi0):
    """Return [psi_0, psi_1, ..., psi_n] with psi_k = exp(-i theta_k A_k) psi_{k-1}."""
    states = [psi0]
    for theta, a in zip(amps, ops):
        states.append(expm_multiply(-1j * theta * a, states[-1]))
    return states


def energy_and_gradient(amps, ops, h_matrix, psi0):
    """<H> and its exact gradient w.r.t. every amplitude (adjoint method)."""
    states = _evolve(amps, ops, psi0)
    psi = states[-1]
    lam = h_matrix @ psi
    energy = float(np.vdot(psi, lam).real)
    grad = np.zeros(len(ops))
    for k in range(len(ops) - 1, -1, -1):
        grad[k] = 2.0 * np.vdot(lam, -1j * (ops[k] @ states[k + 1])).real
        lam = expm_multiply(1j * amps[k] * ops[k], lam)
    return energy, grad


def pool_gradients(pool, h_matrix, psi):
    """dE/dtheta at theta=0 for appending each pool operator to |psi>: -2 Im <A psi | H psi>."""
    h_psi = h_matrix @ psi
    return np.array([-2.0 * np.vdot(a @ psi, h_psi).imag for a in pool])


def run_adapt_vqe(qubit_hamiltonian, n_orbitals, n_electrons, grad_tol=1e-4,
                  max_operators=60, maxiter=500):
    """Run ADAPT-VQE and return a result dict.

    `qubit_hamiltonian` is the electronic SparsePauliOp (nuclear repulsion is
    added back by the caller). Keys: `energy` (electronic, Ha), `n_operators`,
    `operators` (pool indices in the order chosen), `amplitudes`, `grad_norm`
    (final pool gradient norm), `stop_reason` ("gradient_tol" or "max_operators"),
    `history` (energy after each re-optimization), `n_evaluations` (total energy
    evaluations across all re-optimizations) and `pool_size`.
    """
    h_matrix = qubit_hamiltonian.to_matrix(sparse=True).tocsr()
    pool, _ = build_excitation_pool(n_orbitals, n_electrons)
    psi0 = hf_statevector(n_orbitals, n_electrons)

    chosen, amps = [], np.zeros(0)
    history, n_evals = [], 0
    energy = float(np.vdot(psi0, h_matrix @ psi0).real)
    history.append(energy)
    grad_norm, stop_reason = np.inf, "max_operators"

    while True:
        psi = _evolve(amps, [pool[k] for k in chosen], psi0)[-1]
        grads = pool_gradients(pool, h_matrix, psi)
        grad_norm = float(np.linalg.norm(grads))
        if grad_norm < grad_tol:
            stop_reason = "gradient_tol"
            break
        if len(chosen) >= max_operators:
            break
        chosen.append(int(np.argmax(np.abs(grads))))
        amps = np.append(amps, 0.0)
        ops = [pool[k] for k in chosen]

        def fun(x):
            e, g = energy_and_gradient(x, ops, h_matrix, psi0)
            return e, g

        res = minimize(fun, amps, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
        amps, energy = res.x, float(res.fun)
        n_evals += int(res.nfev)
        history.append(energy)

    return {
        "energy": energy,
        "n_operators": len(chosen),
        "operators": chosen,
        "amplitudes": [float(a) for a in amps],
        "grad_norm": grad_norm,
        "stop_reason": stop_reason,
        "history": history,
        "n_evaluations": n_evals,
        "pool_size": len(pool),
    }
