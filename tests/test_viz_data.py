"""Tests for viz/data.py (VZ-01, PRD FR-39, section 9.3)."""

import json

import pytest

from viz.data import (
    ANSATZ_SCAN_PATH,
    CLASSICAL_SCAN_PATH,
    COMPARISON_REPORT_PATH,
    REPO_ROOT,
    VQE_BOND_SCAN_PATH,
    circuit_cost,
    list_ansatzes,
    list_molecules,
    load_scan_data,
    scan_points,
    tolerance_ha,
)


def test_load_scan_data_discovers_saved_molecules():
    data = load_scan_data()
    classical = json.loads(CLASSICAL_SCAN_PATH.read_text(encoding="utf-8"))
    vqe_bond_scan = json.loads(VQE_BOND_SCAN_PATH.read_text(encoding="utf-8"))
    ansatz_scan = json.loads(ANSATZ_SCAN_PATH.read_text(encoding="utf-8"))
    comparison_report = json.loads(COMPARISON_REPORT_PATH.read_text(encoding="utf-8"))

    expected_molecules = set(classical)
    expected_molecules.update(row["molecule"] for row in vqe_bond_scan["points"])
    expected_molecules.update(ansatz_scan.get("molecules", {}))
    expected_molecules.update(row["molecule"] for row in comparison_report.get("points", []))
    expected_molecules.update(row["molecule"] for row in comparison_report.get("summary", []))

    assert set(list_molecules(data)) == expected_molecules
    for molecule in expected_molecules:
        expected_ansatzes = set()
        for row in vqe_bond_scan.get("points", []):
            if row["molecule"] == molecule:
                expected_ansatzes.add(
                    row.get("ansatz", vqe_bond_scan.get("ansatz", "vqe_bond_scan"))
                )
        molecule_data = ansatz_scan.get("molecules", {}).get(molecule, {})
        for runs_by_ansatz in molecule_data.get("bond_lengths", {}).values():
            expected_ansatzes.update(runs_by_ansatz)
        expected_ansatzes.update(
            row["ansatz"] for row in comparison_report.get("points", [])
            if row["molecule"] == molecule and row.get("ansatz")
        )
        assert set(list_ansatzes(data, molecule)) == expected_ansatzes
    assert tolerance_ha(data) == 1.6e-3


def test_new_molecule_rows_in_json_become_selectable_without_code_changes(tmp_path):
    classical_path = tmp_path / "classical_scan_results.json"
    vqe_path = tmp_path / "vqe_bond_scan_results.json"
    ansatz_path = tmp_path / "vqe_ansatz_scan_results.json"
    comparison_path = tmp_path / "comparison_report.json"

    classical_path.write_text(
        json.dumps(
            {
                "H2": [
                    {
                        "bond_length_angstrom": 0.735,
                        "hf_energy_ha": -1.117,
                        "ccsd_t_energy_ha": -1.1373,
                        "exact_energy_ha": -1.1373,
                    }
                ],
                "N2": [
                    {
                        "bond_length_angstrom": 1.1,
                        "hf_energy_ha": -107.5,
                        "ccsd_t_energy_ha": -107.65,
                        "exact_energy_ha": -107.66,
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    vqe_path.write_text(
        json.dumps(
            {
                "tolerance_ha": 0.0016,
                "ansatz": "uccsd",
                "points": [
                    {
                        "molecule": "N2",
                        "bond_length_angstrom": 1.1,
                        "final_energy": -107.655,
                        "exact_energy": -107.66,
                        "error_ha": 0.005,
                        "iterations": 42,
                        "converged": False,
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    ansatz_path.write_text(
        json.dumps(
            {
                "molecules": {
                    "N2": {
                        "bond_lengths": {
                            "1.1": {
                                "uccsd": [
                                    {
                                        "final_energy": -107.654,
                                        "error_ha": 0.006,
                                        "iterations": 35,
                                        "converged": False,
                                    }
                                ]
                            }
                        }
                    }
                }
            }
        ),
        encoding="utf-8",
    )
    comparison_path.write_text(json.dumps({}), encoding="utf-8")

    data = load_scan_data(
        classical_path=classical_path,
        vqe_bond_scan_path=vqe_path,
        ansatz_scan_path=ansatz_path,
        comparison_report_path=comparison_path,
    )

    assert list_molecules(data) == ["H2", "N2"]
    assert list_ansatzes(data, "N2") == ["uccsd"]
    assert data.sources["comparison_report"] == comparison_path

    points = scan_points(data, "N2", ansatz="uccsd")
    assert len(points) == 1
    assert points[0]["bond_length_angstrom"] == 1.1
    assert points[0]["classical"]["exact_energy_ha"] == -107.66
    assert [run["final_energy"] for run in points[0]["vqe_runs"]] == [-107.655, -107.654]
    assert all(run["converged"] is False for run in points[0]["vqe_runs"])


def test_missing_scan_files_load_as_empty(tmp_path):
    paths = [tmp_path / f"{name}.json" for name in ("classical", "vqe", "ansatz", "report", "adapt")]
    data = load_scan_data(*paths)

    assert list_molecules(data) == []
    assert data.comparison_report == {}
    assert data.adapt_vqe_scan == {}
    assert all(path is None for path in data.sources.values())


def test_app_runs_on_every_molecule_and_view():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from viz.views import VIEWS

    at = AppTest.from_file(str(REPO_ROOT / "viz" / "app.py"), default_timeout=300).run()
    assert not at.exception
    for molecule in list_molecules(load_scan_data()):
        at.sidebar.selectbox[0].set_value(molecule).run()
        for view in VIEWS:
            at.sidebar.radio[0].set_value(view).run()
            assert not at.exception, (molecule, view)


def test_overview_explains_every_blank_cell():
    # MOLEQ-58: no blank cell in the Overview table without a reason under it.
    pytest.importorskip("streamlit")
    from viz.views.overview import build_rows, explain_blanks

    data = load_scan_data()
    for molecule in list_molecules(data):
        for ansatz in list_ansatzes(data, molecule) or [None]:
            points = scan_points(data, molecule, ansatz)
            reasons = explain_blanks(points)
            for row in build_rows(points):
                length = f"{row['bond length (Å)']:g}"
                for column, method in (("FCI (Ha)", "FCI"), ("CCSD(T) (Ha)", "CCSD(T)"),
                                       ("VQE best (Ha)", "VQE")):
                    explained = any(
                        method in reason.split(":")[0]
                        and ("No VQE values" in reason
                             or length in reason.split(" at ")[1].split(" Å")[0].split(", "))
                        for reason in reasons
                    )
                    assert explained == (row[column] is None), (molecule, ansatz, length, column)


def test_overview_blank_reasons():
    pytest.importorskip("streamlit")
    from viz.views.overview import explain_blanks

    n2 = scan_points(load_scan_data(), "N2")
    assert explain_blanks(n2) == [
        "No VQE values: VQE has not been run for this molecule.",
        "No CCSD(T) at 2.5, 3 Å: CCSD(T) did not converge.",
    ]
    classical = {"ccsd_t_energy_ha": -1.0}
    assert explain_blanks([
        {"bond_length_angstrom": 1.0, "classical": classical, "vqe_runs": [{}]},
        {"bond_length_angstrom": 1.3, "classical": None, "vqe_runs": [{}]},
        {"bond_length_angstrom": 1.4, "classical": classical, "vqe_runs": []},
    ]) == [
        "No HF, CCSD(T) or FCI at 1.3 Å: not on the classical scan's grid.",
        "No VQE at 1.4 Å: not on this VQE scan's grid.",
    ]


def test_circuit_cost_returns_none_when_absent():
    data = load_scan_data()
    assert circuit_cost(data, "H2", "efficient_su2_not_a_real_name") is None
    assert circuit_cost(data, "N2", "uccsd") is None  # no saved UCCSD scan for N2 yet


def test_circuit_cost_falls_back_to_the_bond_scans_own_uccsd_entry():
    # MOLEQ-56: run_scan.py now saves a top-level circuit_cost per molecule.
    data = load_scan_data()
    cost = circuit_cost(data, "H2", "uccsd")
    assert cost is not None
    assert cost["n_qubits"] == 4
    assert cost == data.vqe_bond_scan["circuit_cost"]["H2"]
