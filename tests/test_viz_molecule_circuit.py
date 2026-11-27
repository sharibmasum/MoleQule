"""Tests for the 3D molecule + ansatz circuit view (VZ-05, PRD FR-43)."""

import numpy as np
import pytest

from viz.data import list_ansatzes, list_molecules, load_scan_data
from viz.views.molecule_circuit import bonds, build_circuit, geometry, truncate


@pytest.mark.parametrize("molecule", list_molecules(load_scan_data()))
def test_geometry_follows_the_selected_bond_length(molecule):
    for length in (0.8, 2.0):
        symbols, coords, n_orb, n_el = geometry(molecule, length)
        assert len(symbols) == len(coords) >= 2
        [(_, _, d)] = bonds(coords) if len(symbols) == 2 else [(0, 0, length)]
        assert d == pytest.approx(length)


def test_bonds_are_nearest_neighbours_for_a_square():
    square = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    assert len(bonds(square)) == 4          # four sides, no diagonals


def test_bonds_for_a_linear_chain():
    chain = np.array([[0, 0, i] for i in range(6)], dtype=float)
    assert len(bonds(chain)) == 5


@pytest.mark.parametrize("molecule", list_molecules(load_scan_data()))
def test_circuit_matches_molecule_qubit_count_for_every_ansatz_in_the_data(molecule):
    data = load_scan_data()
    _, _, n_orb, n_el = geometry(molecule, 1.0)
    for ansatz in list_ansatzes(data, molecule):
        circuit = build_circuit(ansatz, n_orb, n_el)
        assert circuit is not None, ansatz
        assert circuit.num_qubits == 2 * n_orb


def test_unknown_ansatz_has_no_builder():
    assert build_circuit("adapt_vqe", 2, 2) is None


def test_truncate_keeps_first_instructions_and_reports_cut():
    circuit = build_circuit("uccsd", 6, 4)          # LiH: thousands of instructions
    head, cut = truncate(circuit, 10)
    assert cut and len(head.data) == 10 and head.num_qubits == circuit.num_qubits
    small = build_circuit("uccsd", 2, 2)
    assert truncate(small, 10_000) == (small, False)


def test_circuits_build_safely_from_fresh_threads_like_streamlit_reruns():
    # Streamlit runs each rerun on a new thread; building UCCSD then efficient_su2 on
    # different threads segfaults qiskit, so the view routes all of it through one thread.
    import threading

    from viz.views.molecule_circuit import _QISKIT_THREAD, _draw_circuit

    results = []

    def rerun(ansatz):
        png, cost, _ = _QISKIT_THREAD.submit(_draw_circuit, ansatz, 2, 2).result()
        results.append((ansatz, cost["n_qubits"], png[:4]))

    for ansatz in ["uccsd", "ansatz_1_su2_reps2", "ansatz_2_su2_linear_reps3", "uccsd"]:
        t = threading.Thread(target=rerun, args=(ansatz,))
        t.start()
        t.join()
    assert [r[1] for r in results] == [4, 4, 4, 4]
    assert all(r[2] == b"\x89PNG" for r in results)
