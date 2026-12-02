"""Tests for the comparison-report accuracy-gap view (VZ-03)."""

from types import SimpleNamespace

from viz.data import load_scan_data
from viz.views.accuracy_gap import build_accuracy_gap_data


def test_accuracy_gap_data_preserves_calibration_summary_rows():
    data = load_scan_data()

    for molecule in ("H2", "LiH"):
        result = build_accuracy_gap_data(data, molecule)
        assert result["summary_row"]["gap_observed"] is False
        assert result["summary_row"]["note"]

    assert {row["molecule"] for row in result["summary"]} >= {
        "H2", "LiH", "H4", "H6",
    }


def test_accuracy_gap_data_retains_flagged_and_missing_ccsd_t_points():
    data = load_scan_data()

    for molecule in ("H4", "H6"):
        result = build_accuracy_gap_data(data, molecule)
        expected_points = [
            point for point in data.comparison_report["points"]
            if point["molecule"] == molecule
        ]
        assert result["points"] == expected_points
        assert any(point["vqe_converged"] is False for point in result["points"])

    h4_points = build_accuracy_gap_data(data, "H4")["points"]
    assert any(point["ccsd_t_error_mha"] is None for point in h4_points)


def test_accuracy_gap_data_uses_ring_side_axis_for_square_geometry():
    result = build_accuracy_gap_data(load_scan_data(), "H4")

    assert result["axis_label"] == "Ring-side length (Å)"


def test_accuracy_gap_data_handles_missing_and_empty_reports():
    for data in (SimpleNamespace(), SimpleNamespace(comparison_report={})):
        result = build_accuracy_gap_data(data, "unknown")
        assert result["summary"] == []
        assert result["summary_row"] is None
        assert result["points"] == []
        assert result["tolerance_mha"] is None
