"""MoleQule dashboard shell (VZ-01, PRD FR-39).

Run from the repo root:
    streamlit run viz/app.py --browser.gatherUsageStats false

Molecule and ansatz lists come from the scan JSON (viz/data.py), never a
hardcoded list. Views live in viz/views/ and are registered in VIEWS.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # repo root, for `import viz`

import streamlit as st

from viz.data import (ANSATZ_SCAN_PATH, CLASSICAL_SCAN_PATH, COMPARISON_REPORT_PATH,
                      VQE_BOND_SCAN_PATH, list_ansatzes, list_molecules, load_scan_data)
from viz.framing import FRAMING_NOTE
from viz.views import VIEWS


def _mtime(path):
    return path.stat().st_mtime if path.exists() else None


@st.cache_data
def _load(file_mtimes):
    # Cache key is the files' modification times, so re-running a scan script
    # (or adding a molecule's rows) shows up on the next page refresh.
    return load_scan_data()


st.set_page_config(page_title="MoleQule", layout="wide")
data = _load(tuple(_mtime(p) for p in (
    CLASSICAL_SCAN_PATH, VQE_BOND_SCAN_PATH, ANSATZ_SCAN_PATH, COMPARISON_REPORT_PATH,
)))

st.title("MoleQule")
st.info(FRAMING_NOTE)

molecules = list_molecules(data)
if not molecules:
    st.error("No scan results found. Run the classical / VQE scan scripts first (see docs/visualization.md).")
    st.stop()

with st.sidebar:
    molecule = st.selectbox("Molecule", molecules)
    ansatzes = list_ansatzes(data, molecule)
    ansatz = st.selectbox("Ansatz", ansatzes) if ansatzes else None
    if not ansatzes:
        st.caption("No VQE results for this molecule yet; classical references only.")
    view = st.radio("View", list(VIEWS))
    st.divider()
    st.caption("Data: " + ", ".join(
        f"{name} {'✓' if path else 'missing'}" for name, path in data.sources.items()))

VIEWS[view](data, molecule, ansatz)
