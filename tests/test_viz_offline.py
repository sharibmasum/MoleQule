"""VZ-06 (MOLEQ-55, PRD FR-44, NFR-08): the dashboard runs from saved data alone.

Acceptance: "The offline bundle runs with network access and PySCF/Qiskit both
disabled, using only the precomputed JSON files." test_dashboard_runs_offline
checks exactly that, in a fresh process where viz/offline_guard.py blocks
PySCF/Qiskit imports and outbound network.
"""

import os
import subprocess
import sys

import numpy as np
import pytest

from viz import offline_assets
from viz.data import REPO_ROOT, circuit_cost, load_scan_data

REGENERATE = "regenerate it with `python -m viz.offline_assets`"
COST_KEYS = ("n_qubits", "n_parameters", "gate_count", "two_qubit_gate_count", "depth")


def test_saved_assets_cover_every_point_the_dashboard_can_show():
    missing_geo, missing_circ = offline_assets.missing_entries(load_scan_data())
    assert not missing_geo and not missing_circ, (
        f"viz/assets/molecule_circuit.json is out of date ({REGENERATE}). "
        f"Missing geometries: {missing_geo[:5]}; missing circuits: {missing_circ[:5]}")


def test_saved_circuit_costs_match_the_scans_own_circuit_cost():
    """The offline circuit figures are the same circuit_cost() output the scans saved (NFR-08)."""
    data = load_scan_data()
    checked = 0
    for molecule, by_ansatz in offline_assets.load_assets().get("circuits", {}).items():
        for ansatz, entry in by_ansatz.items():
            saved = circuit_cost(data, molecule, ansatz)
            if entry is None or saved is None:
                continue
            for key in COST_KEYS:
                assert entry["cost"][key] == saved[key], (molecule, ansatz, key)
            checked += 1
    assert checked > 0, f"no saved circuits to check ({REGENERATE})"


def test_saved_geometry_matches_a_live_build():
    pytest.importorskip("pyscf")
    from viz.views.molecule_circuit import geometry

    for molecule, by_length in offline_assets.load_assets().get("geometry", {}).items():
        for key, entry in sorted(by_length.items())[:2]:
            if "error" in entry:
                continue
            symbols, coords, n_orbitals, n_electrons = geometry(molecule, float(key))
            assert entry["symbols"] == list(symbols), (molecule, key)
            assert np.allclose(entry["coords"], coords, atol=1e-9), (molecule, key)
            assert (entry["n_orbitals"], entry["n_electrons"]) == (n_orbitals, n_electrons)


OFFLINE_SCRIPT = r'''
import sys

repo = sys.argv[1]
sys.path.insert(0, repo)
from viz.offline_guard import BLOCKED_PACKAGES, block_live_compute

block_live_compute()
for name in BLOCKED_PACKAGES:
    try:
        __import__(name)
    except ImportError:
        pass
    else:
        raise SystemExit(f"{name} imported despite the offline block")
import socket
try:
    socket.create_connection(("example.com", 443), timeout=2)
except OSError:
    pass
else:
    raise SystemExit("network connection succeeded despite the offline block")

from streamlit.testing.v1 import AppTest

from viz.data import list_ansatzes, list_molecules, load_scan_data, scan_points
from viz.views import VIEWS
from viz.views.molecule_circuit import render as molecule_circuit_view

data = load_scan_data()
at = AppTest.from_file(repo + "/viz/app.py", default_timeout=300).run()
assert not at.exception, at.exception
pages = points = 0
for molecule in list_molecules(data):
    at.sidebar.selectbox[0].set_value(molecule).run()
    for ansatz in list_ansatzes(data, molecule) or [None]:
        if ansatz is not None:
            at.sidebar.selectbox[1].set_value(ansatz).run()
        for view, render in VIEWS.items():
            at.sidebar.radio[0].set_value(view).run()
            assert not at.exception, (molecule, ansatz, view, [e.value for e in at.exception])
            pages += 1
            if render is molecule_circuit_view:
                slider = at.select_slider(key=f"geom_{molecule}")
                for p in scan_points(data, molecule, ansatz):
                    slider.set_value(p["bond_length_angstrom"]).run()
                    assert not at.exception, (molecule, ansatz, p["bond_length_angstrom"],
                                              [e.value for e in at.exception])
                    slider = at.select_slider(key=f"geom_{molecule}")
                    points += 1

leaked = sorted(m for m in sys.modules if m.split(".")[0] in BLOCKED_PACKAGES)
assert not leaked, leaked
print(f"OFFLINE_OK pages={pages} geometry_points={points}")
'''


def test_dashboard_runs_offline():
    """Every view x molecule x ansatz (and every 3D-view scan point) with PySCF, Qiskit
    and the network blocked. Runs in a subprocess so the block can't leak into other tests."""
    pytest.importorskip("streamlit")
    env = {**os.environ, "MOLEQULE_OFFLINE": "1", "MPLBACKEND": "Agg"}
    proc = subprocess.run([sys.executable, "-c", OFFLINE_SCRIPT, str(REPO_ROOT)],
                          env=env, capture_output=True, text=True, timeout=1200)
    output = (proc.stdout + proc.stderr)[-4000:]
    assert proc.returncode == 0 and "OFFLINE_OK" in proc.stdout, output
