"""Tests for the potential-energy-curve view's data prep (VZ-02, PRD FR-40)."""

from viz.data import list_ansatzes, list_molecules, load_scan_data, scan_points
from viz.views.pes import axis_label, pes_series


def _point(bl, classical=None, runs=()):
    return {"bond_length_angstrom": bl, "classical": classical, "vqe_runs": list(runs)}


def _run(e, converged):
    return {"final_energy": e, "error_ha": 0.0 if converged else 0.01, "converged": converged}


def test_flagged_vqe_points_are_plotted_not_dropped():
    points = [_point(0.5, runs=[_run(-1.0, True)]), _point(1.0, runs=[_run(-1.1, False)])]
    s = pes_series(points)
    assert s["vqe"] == ([0.5], [-1.0])
    assert s["vqe_flagged"] == ([1.0], [-1.1])


def test_best_seed_decides_flag():
    # several seeds at one point: the lowest-energy run is the one plotted
    points = [_point(1.0, runs=[_run(-1.0, False), _run(-1.2, True)])]
    s = pes_series(points)
    assert s["vqe"] == ([1.0], [-1.2]) and s["vqe_flagged"] == ([], [])


def test_classical_curves_skip_points_without_classical_data():
    row = {"hf_energy_ha": -1.0, "ccsd_t_energy_ha": -1.1, "exact_energy_ha": -1.1}
    s = pes_series([_point(0.5, classical=row), _point(0.6, runs=[_run(-1.0, True)])])
    assert s["classical"]["HF"] == ([0.5], [-1.0])


def test_axis_label_uses_ring_side_length_for_square_geometry():
    assert axis_label([_point(1.0, classical={"geometry_kind": "square"})]) == "ring-side length (Å)"
    assert axis_label([_point(1.0, classical={})]) == "bond length (Å)"


def test_every_real_molecule_and_ansatz_produces_a_curve():
    data = load_scan_data()
    for molecule in list_molecules(data):
        assert pes_series(scan_points(data, molecule))["classical"]["FCI (exact, reference)"][0]
        for ansatz in list_ansatzes(data, molecule):
            s = pes_series(scan_points(data, molecule, ansatz))
            assert s["vqe"][0] or s["vqe_flagged"][0]
