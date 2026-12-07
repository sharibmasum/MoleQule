"""Tests for the ADAPT-VQE fallback (quantum/adapt_vqe.py, MOLEQ-46)."""

import numpy as np
import pytest

from quantum.adapt_vqe import (
    build_excitation_pool,
    energy_and_gradient,
    hf_statevector,
    pool_gradients,
    run_adapt_vqe,
)
from quantum.scan_config import TOL, build_point


@pytest.fixture(scope="module")
def h2():
    return build_point("H2", 0.735)


def test_pool_matches_uccsd_excitation_space(h2):
    pool, excitations = build_excitation_pool(h2["n_orbitals"], h2["n_electrons"])
    assert len(pool) == len(excitations) == 3          # H2/STO-3G: 2 singles + 1 double
    for a in pool:
        assert abs(a - a.getH()).max() < 1e-12           # Hermitian generators: exp(-i theta A)


def test_hf_state_energy_matches_hartree_fock(h2):
    h = h2["qubit_op"].to_matrix(sparse=True)
    psi0 = hf_statevector(h2["n_orbitals"], h2["n_electrons"])
    hf_total = np.vdot(psi0, h @ psi0).real + h2["e_nuc"]
    assert hf_total > h2["exact"]                        # variational: HF is above FCI
    assert hf_total - h2["exact"] < 0.05                 # ...but only by the correlation energy


def test_adjoint_gradient_matches_finite_difference(h2):
    h = h2["qubit_op"].to_matrix(sparse=True).tocsr()
    pool, _ = build_excitation_pool(h2["n_orbitals"], h2["n_electrons"])
    psi0 = hf_statevector(h2["n_orbitals"], h2["n_electrons"])
    x = np.array([0.3, -0.2, 0.5])
    _, grad = energy_and_gradient(x, pool, h, psi0)
    step = 1e-6
    fd = [(energy_and_gradient(x + d, pool, h, psi0)[0] - energy_and_gradient(x - d, pool, h, psi0)[0])
          / (2 * step) for d in np.eye(3) * step]
    assert np.allclose(grad, fd, atol=1e-7)


def test_pool_gradient_matches_finite_difference(h2):
    h = h2["qubit_op"].to_matrix(sparse=True).tocsr()
    pool, _ = build_excitation_pool(h2["n_orbitals"], h2["n_electrons"])
    psi0 = hf_statevector(h2["n_orbitals"], h2["n_electrons"])
    step = 1e-6
    fd = [(energy_and_gradient(np.array([step]), [a], h, psi0)[0]
           - energy_and_gradient(np.array([-step]), [a], h, psi0)[0]) / (2 * step) for a in pool]
    assert np.allclose(pool_gradients(pool, h, psi0), fd, atol=1e-7)


def test_adapt_vqe_reaches_fci_on_h2(h2):
    r = run_adapt_vqe(h2["qubit_op"], h2["n_orbitals"], h2["n_electrons"])
    assert abs(r["energy"] + h2["e_nuc"] - h2["exact"]) < TOL
    assert r["stop_reason"] == "gradient_tol"
    assert r["history"] == sorted(r["history"], reverse=True)   # energy never rises as operators are added


def test_operator_cap_is_reported_not_hidden(h2):
    r = run_adapt_vqe(h2["qubit_op"], h2["n_orbitals"], h2["n_electrons"],
                      grad_tol=0.0, max_operators=2)
    assert r["n_operators"] == 2
    assert r["stop_reason"] == "max_operators"
