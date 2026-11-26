"""Tests for the dashboard data layer (VZ-01, PRD FR-39).

The data layer must discover molecules from the scan JSON (no hardcoded list)
and pick up a new molecule's rows with no code change.
"""

import json
import shutil

import pytest

from viz.data import (ANSATZ_SCAN_PATH, CLASSICAL_SCAN_PATH, REPO_ROOT, VQE_BOND_SCAN_PATH,
                      list_ansatzes, list_molecules, load_scan_data, scan_points)


def _copy_data(tmp_path):
    paths = {}
    for name, src in [("classical", CLASSICAL_SCAN_PATH), ("vqe", VQE_BOND_SCAN_PATH),
                      ("ansatz", ANSATZ_SCAN_PATH)]:
        dst = tmp_path / src.name
        shutil.copy(src, dst)
        paths[name] = dst
    return paths


def _load(paths):
    return load_scan_data(paths["classical"], paths["vqe"], paths["ansatz"])


def test_lists_every_molecule_in_the_scan_files():
    data = load_scan_data()
    with open(CLASSICAL_SCAN_PATH) as f:
        expected = set(json.load(f))
    with open(VQE_BOND_SCAN_PATH) as f:
        expected |= {p["molecule"] for p in json.load(f)["points"]}
    assert expected and set(list_molecules(data)) == expected | set(
        load_scan_data().ansatz_scan.get("molecules", {}))


def test_new_molecule_rows_become_selectable_without_code_change(tmp_path):
    paths = _copy_data(tmp_path)
    classical = json.loads(paths["classical"].read_text())
    classical["H4"] = [{"bond_length_angstrom": 1.0, "hf_energy_ha": -2.0,
                        "ccsd_t_energy_ha": -2.1, "exact_energy_ha": -2.1,
                        "energy_ordering_ok": True}]
    paths["classical"].write_text(json.dumps(classical))
    vqe = json.loads(paths["vqe"].read_text())
    vqe["points"].append({"molecule": "H4", "bond_length_angstrom": 1.0, "n_qubits": 8,
                          "n_parameters": 26, "final_energy": -2.1, "exact_energy": -2.1,
                          "error_ha": 0.0, "iterations": 10, "converged": True})
    paths["vqe"].write_text(json.dumps(vqe))

    data = _load(paths)
    assert "H4" in list_molecules(data)
    ansatz = list_ansatzes(data, "H4")[0]
    [point] = scan_points(data, "H4", ansatz)
    assert point["classical"]["hf_energy_ha"] == -2.0
    assert point["vqe_runs"][0]["n_qubits"] == 8


def test_classical_and_vqe_rows_join_on_bond_length():
    data = load_scan_data()
    for molecule in list_molecules(data):
        for ansatz in list_ansatzes(data, molecule):
            for p in scan_points(data, molecule, ansatz):
                for run in p["vqe_runs"]:
                    if "bond_length_angstrom" in run:
                        assert run["bond_length_angstrom"] == pytest.approx(p["bond_length_angstrom"])


def test_flagged_runs_are_kept(tmp_path):
    paths = _copy_data(tmp_path)
    vqe = json.loads(paths["vqe"].read_text())
    vqe["points"][0]["converged"] = False
    paths["vqe"].write_text(json.dumps(vqe))
    data = _load(paths)
    mol = vqe["points"][0]["molecule"]
    runs = [r for p in scan_points(data, mol, vqe["ansatz"]) for r in p["vqe_runs"]]
    assert any(r["converged"] is False for r in runs)


def test_missing_files_load_as_empty(tmp_path):
    data = load_scan_data(tmp_path / "a.json", tmp_path / "b.json", tmp_path / "c.json")
    assert list_molecules(data) == []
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
