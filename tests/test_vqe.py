"""Regression tests for quantum/vqe.py (LM-01, MOLEQ-36).

Today only the classical pipeline (tests/test_chemistry.py) has coverage;
run_vqe itself -- restarts, the analytic gradient, and parallel workers --
has none. H2 is used throughout (one H4 point for the real stall case):
small enough that every case here runs in well under a second.
"""

import json

import numpy as np
import pytest

import quantum.vqe as vqe
from quantum.qubit_mapping import build_hf_ansatz, build_uccsd_ansatz
from quantum.scan_config import SCAN_RESULTS_PATH, TOL, build_point
from quantum.vqe import SUPPORTED_OPTIMIZERS, run_vqe


@pytest.fixture(scope="module")
def h2():
    return build_point("H2", 0.735)


@pytest.fixture(scope="module")
def saved_scan():
    with open(SCAN_RESULTS_PATH) as f:
        return json.load(f)


def _saved_row(saved_scan, molecule, length):
    return next(r for r in saved_scan["points"]
               if r["molecule"] == molecule and round(r["bond_length_angstrom"], 6) == round(length, 6))


@pytest.fixture
def worker_pool_cleanup():
    """Shuts down run_vqe's shared process pool afterwards, so later tests start clean."""
    yield
    if vqe._POOL is not None:
        vqe._POOL.shutdown()
        vqe._POOL, vqe._POOL_SIZE = None, 0


def test_supported_optimizers_are_l_bfgs_b_and_cobyla():
    assert SUPPORTED_OPTIMIZERS == ("L-BFGS-B", "COBYLA")


def test_unsupported_optimizer_is_rejected(h2):
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    with pytest.raises(ValueError, match="Unsupported optimizer"):
        run_vqe(h2["qubit_op"], ansatz, optimizer="not-a-real-optimizer",
               x0=np.zeros(ansatz.num_parameters))


def test_run_vqe_reaches_chemical_accuracy_on_h2_uccsd(h2):
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    x0 = np.zeros(ansatz.num_parameters)
    energy, history = run_vqe(h2["qubit_op"], ansatz, maxiter=1000,
                              use_analytic_gradient=True, x0=x0)
    total = energy + h2["e_nuc"]
    assert abs(total - h2["exact"]) < TOL
    assert len(history) > 0


def test_analytic_gradient_reaches_the_same_minimum_as_finite_difference(h2):
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    x0 = np.zeros(ansatz.num_parameters)
    analytic, _ = run_vqe(h2["qubit_op"], ansatz, maxiter=1000, use_analytic_gradient=True, x0=x0)
    default, _ = run_vqe(h2["qubit_op"], ansatz, maxiter=1000, use_analytic_gradient=False, x0=x0)
    assert analytic == pytest.approx(default, abs=1e-6)


def test_deterministic_x0_run_is_exactly_reproducible(h2):
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    x0 = np.zeros(ansatz.num_parameters)
    energy_a, history_a = run_vqe(h2["qubit_op"], ansatz, maxiter=1000,
                                  use_analytic_gradient=True, x0=x0)
    energy_b, history_b = run_vqe(h2["qubit_op"], ansatz, maxiter=1000,
                                  use_analytic_gradient=True, x0=x0)
    assert energy_a == energy_b
    assert history_a == history_b


def test_x0_runs_one_deterministic_restart_and_ignores_seed(h2):
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    x0 = np.zeros(ansatz.num_parameters)
    a = run_vqe(h2["qubit_op"], ansatz, x0=x0, seed=1, n_starts=8, use_analytic_gradient=True)
    b = run_vqe(h2["qubit_op"], ansatz, x0=x0, seed=99, n_starts=1, use_analytic_gradient=True)
    assert a == b


def test_a_deliberately_stalled_optimizer_run_is_caught(saved_scan):
    """LM-01 acceptance criterion: a stalled optimizer path must be caught by
    a test, not just observed manually in a scan's printed output.

    A real stall, not a mock: square H4's RHF state is a symmetry-protected
    stationary point for UCCSD (MOLEQ-46), so L-BFGS-B from x0=0 stops after
    a handful of evaluations ~20.8 mHa above exact FCI at 0.6 A. The test
    pins that this reproduces the committed scan row exactly (NFR-01) and is
    judged the same way run_scan.py judges it (NFR-02).
    """
    point = build_point("H4", 0.6)
    ansatz = build_uccsd_ansatz(point["n_orbitals"], point["n_electrons"])
    energy, history = run_vqe(point["qubit_op"], ansatz, optimizer="L-BFGS-B", maxiter=1000,
                              use_analytic_gradient=True, x0=np.zeros(ansatz.num_parameters))
    total = energy + point["e_nuc"]
    error = abs(total - point["exact"])

    saved = _saved_row(saved_scan, "H4", 0.6)
    assert saved["converged"] is False
    assert error >= TOL  # the stall is caught, not silently "converged"
    assert bool(error < TOL) == saved["converged"]
    assert total == pytest.approx(saved["final_energy"], abs=1e-6)
    assert len(history) < 50  # it stopped early: a stall, not a slow climb


def test_more_restarts_find_an_energy_at_least_as_low(h2):
    # The variational principle guarantees every candidate energy is >= exact;
    # exploring more starting points can only match or improve the best found.
    ansatz = build_hf_ansatz(h2["n_orbitals"], h2["n_electrons"], reps=1)
    one, _ = run_vqe(h2["qubit_op"], ansatz, seed=42, n_starts=1, maxiter=150)
    many, _ = run_vqe(h2["qubit_op"], ansatz, seed=42, n_starts=8, maxiter=150)
    assert many <= one + 1e-8


def test_parallel_workers_match_sequential_for_the_same_seed(h2, worker_pool_cleanup):
    # Documented guarantee (quantum/vqe.py): the result for a given seed does
    # not depend on n_workers.
    ansatz = build_hf_ansatz(h2["n_orbitals"], h2["n_electrons"], reps=1)
    sequential, _ = run_vqe(h2["qubit_op"], ansatz, seed=7, n_starts=4, n_workers=1, maxiter=150)
    parallel, _ = run_vqe(h2["qubit_op"], ansatz, seed=7, n_starts=4, n_workers=2, maxiter=150)
    assert sequential == pytest.approx(parallel, abs=1e-9)
