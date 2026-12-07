"""Tests for the saved-scan comparison report."""

import json

import pytest

import quantum.scripts.generate_comparison_report as comparison_report


@pytest.fixture
def generated_report(tmp_path_factory, monkeypatch):
    input_paths = (
        comparison_report.CLASSICAL_SCAN_PATH,
        comparison_report.VQE_SCAN_PATH,
    )
    original_bytes = {path: path.read_bytes() for path in input_paths}
    output_dir = tmp_path_factory.mktemp("comparison-report")
    monkeypatch.setattr(comparison_report, "_plot_molecule", lambda *args: None)
    report, report_path = comparison_report.generate_report(output_dir)

    assert {path: path.read_bytes() for path in input_paths} == original_bytes
    assert json.loads(report_path.read_text(encoding="utf-8")) == report
    return report


def test_summary_includes_all_calibration_and_benchmark_molecules(generated_report):
    summaries = {row["molecule"]: row for row in generated_report["summary"]}
    # N2 (MOLEQ-43) is classical-only: a real molecule in the report, on top
    # of the VQE-benchmarked set in comparison_report.MOLECULES.
    assert set(summaries) == set(comparison_report.MOLECULES) | set(
        comparison_report.CLASSICAL_ONLY_MOLECULES
    )
    assert summaries["H2"]["gap_observed"] is False
    assert summaries["LiH"]["gap_observed"] is False
    assert all(row["note"].strip() for row in summaries.values())
    assert all(isinstance(row["n_det_fci"], int) for row in summaries.values())


@pytest.mark.parametrize("molecule", ["H4", "H6"])
def test_strong_correlation_points_are_not_dropped(generated_report, molecule):
    report_lengths = {
        round(row["bond_length_angstrom"], 6)
        for row in generated_report["points"]
        if row["molecule"] == molecule
    }
    classical_data = json.loads(
        comparison_report.CLASSICAL_SCAN_PATH.read_text(encoding="utf-8")
    )
    vqe_data = json.loads(comparison_report.VQE_SCAN_PATH.read_text(encoding="utf-8"))
    expected_classical = {
        round(row["bond_length_angstrom"], 6) for row in classical_data[molecule]
    }
    expected_vqe = {
        round(row["bond_length_angstrom"], 6)
        for row in vqe_data["points"]
        if row["molecule"] == molecule
    }

    assert expected_classical == expected_vqe
    assert len(report_lengths) == 7
    assert report_lengths == expected_classical


def test_h2_and_lih_compare_only_overlapping_bond_lengths(generated_report):
    classical_data = json.loads(
        comparison_report.CLASSICAL_SCAN_PATH.read_text(encoding="utf-8")
    )
    vqe_data = json.loads(comparison_report.VQE_SCAN_PATH.read_text(encoding="utf-8"))
    for molecule in ("H2", "LiH"):
        classical_lengths = {
            round(row["bond_length_angstrom"], 6)
            for row in classical_data[molecule]
        }
        vqe_lengths = {
            round(row["bond_length_angstrom"], 6)
            for row in vqe_data["points"]
            if row["molecule"] == molecule
        }
        report_lengths = {
            round(row["bond_length_angstrom"], 6)
            for row in generated_report["points"]
            if row["molecule"] == molecule
        }
        assert report_lengths == classical_lengths & vqe_lengths


def test_unavailable_ccsd_t_result_remains_in_comparison(generated_report):
    row = next(
        row
        for row in generated_report["points"]
        if row["molecule"] == "H4" and row["bond_length_angstrom"] == 2.5
    )
    assert row["ccsd_t_energy_ha"] is None
    assert row["ccsd_t_error_mha"] is None
    assert row["ccsd_t_converged"] is False


# --- MOLEQ-43: N2, classical-only (no VQE: measured-infeasible, not unrun) ------


def test_n2_appears_in_the_report_with_the_same_fields_as_every_other_molecule(generated_report):
    n2_points = [row for row in generated_report["points"] if row["molecule"] == "N2"]
    other_points = [row for row in generated_report["points"] if row["molecule"] != "N2"]
    assert n2_points  # N2's classical scan is committed; it must appear
    assert set(n2_points[0]) == set(other_points[0])
    for row in n2_points:
        assert row["vqe_energy_ha"] is None
        assert row["vqe_error_mha"] is None
        assert row["vqe_converged"] is None
        assert row["adapt_vqe_energy_ha"] is None


def test_n2_summary_states_gap_observed_is_unknown_not_false(generated_report):
    # N2 never ran VQE at all -- gap_observed must not collapse to the same
    # False a real "no gap found" calibration result (H2/LiH) reports.
    summary = next(row for row in generated_report["summary"] if row["molecule"] == "N2")
    assert summary["gap_observed"] is None
    assert summary["max_vqe_error_mha"] is None
    assert summary["max_ccsd_t_error_mha"] is not None  # classical data is real
    assert "measured-infeasible" in summary["note"]
    assert "N2" not in comparison_report.MOLECULES  # it's classical-only, not VQE-benchmarked


def test_n2_ccsd_t_breakdown_at_stretched_bonds_is_flagged_not_dropped(generated_report):
    # N2's whole point: CCSD(T) is reported to fail at bond-breaking distances.
    # The two longest points shouldn't quietly disappear from the report.
    n2_points = {
        row["bond_length_angstrom"]: row
        for row in generated_report["points"]
        if row["molecule"] == "N2"
    }
    assert n2_points[2.5]["ccsd_t_converged"] is False
    assert n2_points[2.5]["ccsd_t_energy_ha"] is None
    assert n2_points[1.6]["energy_ordering_ok"] is False  # CCSD(T) undershoots FCI here


def test_classical_only_molecules_do_not_need_a_vqe_scan_file(tmp_path, monkeypatch):
    # build_report must not require VQE data to exist at all for N2.
    classical_data = {"N2": [
        {"molecule": "N2", "geometry_kind": "diatomic", "bond_length_angstrom": 1.1,
         "hf_energy_ha": -107.5, "ccsd_t_energy_ha": -107.6, "exact_energy_ha": -107.65,
         "ccsd_t_converged": True, "energy_ordering_ok": True},
    ]}
    vqe_data = {"points": []}
    monkeypatch.setattr(comparison_report, "MOLECULES", ())
    report = comparison_report.build_report(classical_data, vqe_data)
    assert [row["molecule"] for row in report["points"]] == ["N2"]
    assert report["summary"][0]["gap_observed"] is None
