"""LM-01 (PRD FR-30): regression tests for the VQE pipeline -- run_vqe and the ansatz builders.

Everything runs on H2 (4 qubits, 3 UCCSD parameters) except one H4 point, so
the file stays quick. Scan-script resume/flagging lives in test_run_scan.py.
"""

import json

import numpy as np
import pytest
from qiskit.primitives import StatevectorEstimator

import quantum.vqe as vqe
from chem.chemistry import build_molecule, classical_references
from quantum.qubit_mapping import build_hf_ansatz, build_uccsd_ansatz, hf_occupied_qubits
from quantum.scan_config import SCAN_RESULTS_PATH, TOL, build_point
from quantum.vqe import run_vqe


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


def _energy(point, ansatz, params):
    """Total energy of `ansatz` at `params` (electronic + nuclear repulsion)."""
    evs = StatevectorEstimator().run([(ansatz, point["qubit_op"], params)]).result()[0].data.evs
    return float(evs) + point["e_nuc"]


# --- ansatz builders ----------------------------------------------------------------------

@pytest.mark.parametrize(("n_orbitals", "n_electrons", "expected"), [
    (2, 2, [0, 2]),           # H2
    (6, 4, [0, 1, 6, 7]),     # LiH
    (4, 4, [0, 1, 4, 5]),     # H4
    (6, 6, [0, 1, 2, 6, 7, 8]),  # H6
])
def test_hf_occupied_qubits_block_spin_ordering(n_orbitals, n_electrons, expected):
    assert hf_occupied_qubits(n_orbitals, n_electrons) == expected


@pytest.mark.parametrize(("n_orbitals", "n_electrons"), [(2, 3), (1, 4)])
def test_hf_occupied_qubits_rejects_open_shell_and_overfilled(n_orbitals, n_electrons):
    with pytest.raises(ValueError):
        hf_occupied_qubits(n_orbitals, n_electrons)


@pytest.mark.parametrize("length", [0.735, 2.0])
@pytest.mark.parametrize("builder", ["uccsd", "efficient_su2"])
def test_ansatz_at_zero_parameters_is_the_hartree_fock_state(builder, length):
    """Both builders promise ansatz(0) = |HF>, so the zero-parameter energy is the HF energy."""
    point = build_point("H2", length)
    hf, _, _ = classical_references(build_molecule("H2", bond_length=length))
    if builder == "uccsd":
        ansatz = build_uccsd_ansatz(point["n_orbitals"], point["n_electrons"])
    else:
        ansatz = build_hf_ansatz(point["n_orbitals"], point["n_electrons"], reps=2)
    assert _energy(point, ansatz, np.zeros(ansatz.num_parameters)) == pytest.approx(hf, abs=1e-8)


def test_uccsd_builder_size_matches_every_saved_scan_molecule(saved_scan):
    """Size-agnostic builder: qubits/parameters match what the committed scan recorded
    for every molecule (H2, LiH, H4, H6) -- a regression guard on NFR-01."""
    seen = {}
    for row in saved_scan["points"]:
        seen.setdefault(row["molecule"], (row["n_qubits"], row["n_parameters"]))
    assert seen, "no saved scan rows"
    for molecule, (n_qubits, n_parameters) in seen.items():
        mol = build_molecule(molecule)
        ansatz = build_uccsd_ansatz(mol.nao, mol.nelectron)
        assert (ansatz.num_qubits, ansatz.num_parameters) == (n_qubits, n_parameters), molecule


def test_uccsd_is_pretranspiled_to_basis_gates(h2):
    """Un-transpiled UCCSD makes StatevectorEstimator ~100x slower (see qubit_mapping.py)."""
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    assert set(ansatz.count_ops()) <= {"rx", "ry", "rz", "cx", "x"}


# --- run_vqe ------------------------------------------------------------------------------

def test_run_vqe_rejects_unknown_optimizer(h2):
    ansatz = build_hf_ansatz(h2["n_orbitals"], h2["n_electrons"])
    with pytest.raises(ValueError, match="Unsupported optimizer"):
        run_vqe(h2["qubit_op"], ansatz, optimizer="SPSA")


def test_uccsd_h2_reproduces_the_saved_scan_point(h2, saved_scan):
    """Same settings as run_scan.py: reaches chemical accuracy, matches the committed row."""
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    energy, history = run_vqe(h2["qubit_op"], ansatz, optimizer="L-BFGS-B", maxiter=1000,
                              use_analytic_gradient=True, x0=np.zeros(ansatz.num_parameters))
    total = energy + h2["e_nuc"]
    assert abs(total - h2["exact"]) < TOL
    saved = _saved_row(saved_scan, "H2", 0.735)
    assert total == pytest.approx(saved["final_energy"], abs=1e-8)
    assert len(history) == saved["iterations"]
    assert energy == pytest.approx(min(history), abs=1e-12)  # returned energy is the best evaluated


def test_analytic_gradient_reaches_the_same_minimum_as_finite_differences(h2):
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    x0 = np.zeros(ansatz.num_parameters)
    analytic, a_hist = run_vqe(h2["qubit_op"], ansatz, x0=x0, use_analytic_gradient=True)
    numeric, n_hist = run_vqe(h2["qubit_op"], ansatz, x0=x0, use_analytic_gradient=False)
    assert analytic == pytest.approx(numeric, abs=1e-7)
    assert len(a_hist) < len(n_hist)  # finite differences spend extra energy evaluations


def test_seeded_restarts_are_reproducible(h2):
    ansatz = build_hf_ansatz(h2["n_orbitals"], h2["n_electrons"])
    kwargs = dict(seed=7, n_starts=3, maxiter=40, use_analytic_gradient=True)
    first = run_vqe(h2["qubit_op"], ansatz, **kwargs)
    second = run_vqe(h2["qubit_op"], ansatz, **kwargs)
    assert first[0] == second[0]
    assert first[1] == second[1]


def test_more_restarts_never_return_a_worse_energy(h2):
    """Restart i is drawn identically regardless of n_starts, and the best restart wins."""
    ansatz = build_hf_ansatz(h2["n_orbitals"], h2["n_electrons"])
    one, _ = run_vqe(h2["qubit_op"], ansatz, seed=3, n_starts=1, maxiter=40, use_analytic_gradient=True)
    four, _ = run_vqe(h2["qubit_op"], ansatz, seed=3, n_starts=4, maxiter=40, use_analytic_gradient=True)
    assert four <= one + 1e-12


def test_x0_runs_one_deterministic_restart_and_ignores_seed(h2):
    ansatz = build_uccsd_ansatz(h2["n_orbitals"], h2["n_electrons"])
    x0 = np.zeros(ansatz.num_parameters)
    a = run_vqe(h2["qubit_op"], ansatz, x0=x0, seed=1, n_starts=8, use_analytic_gradient=True)
    b = run_vqe(h2["qubit_op"], ansatz, x0=x0, seed=99, n_starts=1, use_analytic_gradient=True)
    assert a == b


@pytest.fixture
def worker_pool_cleanup():
    yield
    if vqe._POOL is not None:
        vqe._POOL.shutdown()
        vqe._POOL, vqe._POOL_SIZE = None, 0


def test_parallel_workers_give_the_same_answer_as_sequential(h2, worker_pool_cleanup):
    """run_vqe promises the result for a seed does not depend on n_workers."""
    ansatz = build_hf_ansatz(h2["n_orbitals"], h2["n_electrons"])
    kwargs = dict(seed=11, n_starts=2, maxiter=30, use_analytic_gradient=True)
    serial, _ = run_vqe(h2["qubit_op"], ansatz, n_workers=1, **kwargs)
    parallel, _ = run_vqe(h2["qubit_op"], ansatz, n_workers=2, **kwargs)
    assert parallel == pytest.approx(serial, abs=1e-8)


# --- stalled optimizer --------------------------------------------------------------------

def test_stalled_uccsd_on_square_h4_misses_chemical_accuracy_and_is_flagged(saved_scan):
    """A real stall, not a mock: square H4's RHF state is a symmetry-protected stationary
    point for UCCSD (MOLEQ-46), so L-BFGS-B from x0 = 0 stops after a handful of
    evaluations ~20 mHa above FCI at 0.6 A. The test pins that the stall is
    reproduced exactly (NFR-01) and judged the way run_scan.py judges it (NFR-02)."""
    point = build_point("H4", 0.6)
    ansatz = build_uccsd_ansatz(point["n_orbitals"], point["n_electrons"])
    energy, history = run_vqe(point["qubit_op"], ansatz, optimizer="L-BFGS-B", maxiter=1000,
                              use_analytic_gradient=True, x0=np.zeros(ansatz.num_parameters))
    total = energy + point["e_nuc"]
    error = abs(total - point["exact"])

    saved = _saved_row(saved_scan, "H4", 0.6)
    assert saved["converged"] is False
    assert error >= TOL                          # the stall is caught, not silently "converged"
    assert bool(error < TOL) == saved["converged"]
    assert total == pytest.approx(saved["final_energy"], abs=1e-6)
    assert len(history) < 50                     # it stopped early: a stall, not a slow climb
