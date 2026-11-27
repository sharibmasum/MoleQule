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
    assert set(summaries) == set(comparison_report.MOLECULES)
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
