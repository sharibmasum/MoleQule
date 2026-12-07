"""Tests for the optimizer-convergence & circuit-cost view (VZ-04)."""

from viz.data import convergence_points, convergence_runs, load_scan_data
from viz.views.convergence_cost import build_convergence_data


def test_convergence_points_cover_every_molecule_with_a_saved_run():
    data = load_scan_data()
    for molecule in ("H2", "LiH", "H4", "H6"):
        points = convergence_points(data, molecule)
        assert points, molecule
        assert points == sorted(points)


def test_convergence_runs_returns_both_ansatzes_where_adapt_vqe_was_run():
    # H6 @ 2.0 A is one of the points UCCSD missed and AA-02 re-ran under ADAPT-VQE.
    data = load_scan_data()
    runs = convergence_runs(data, "H6", 2.0)
    ansatzes = {run["ansatz"] for run in runs}
    assert ansatzes == {"uccsd", "adapt_vqe"}
    for run in runs:
        assert isinstance(run["energy_trace_ha"], list) and run["energy_trace_ha"]


def test_convergence_runs_returns_only_uccsd_where_it_converged():
    # H2 never needed ADAPT-VQE. Its rows don't repeat "ansatz" per point (it's
    # implicit in vqe_bond_scan's own top-level "ansatz"), so check through
    # build_convergence_data, which resolves that the same way scan_points() does.
    data = load_scan_data()
    assert convergence_runs(data, "H2", 0.735)[0].get("ansatz") is None
    convergence = build_convergence_data(data, "H2", 0.735)
    assert [run["ansatz"] for run in convergence["runs"]] == ["uccsd"]


def test_build_convergence_data_pairs_each_run_with_its_circuit_cost():
    data = load_scan_data()
    convergence = build_convergence_data(data, "H6", 2.0)
    by_ansatz = {run["ansatz"]: run for run in convergence["runs"]}

    uccsd_cost = by_ansatz["uccsd"]["cost"]
    assert uccsd_cost["n_qubits"] == 12
    assert uccsd_cost == data.vqe_bond_scan["circuit_cost"]["H6"]

    # ADAPT-VQE has no fixed circuit_cost(); its own point data carries the
    # grown-operator count instead, and build_convergence_data must not invent one.
    assert by_ansatz["adapt_vqe"]["cost"] is None
    assert by_ansatz["adapt_vqe"]["run"]["n_operators"] > 0


def test_build_convergence_data_handles_a_point_with_no_saved_runs():
    data = load_scan_data()
    convergence = build_convergence_data(data, "H2", 999.0)
    assert convergence["runs"] == []
