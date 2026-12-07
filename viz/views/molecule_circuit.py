"""VZ-05 · 3D molecule geometry + ansatz circuit viewer (PRD FR-43).

Left: the molecule's 3D geometry at the selected scan point. Right: the
ansatz circuit actually run for that molecule, built by the project's own
builders (quantum.qubit_mapping / quantum.scan_config), not a redrawn
approximation. Both read viz/bundle/geometry_circuit_cache.json first (the
VZ-06 offline CTS bundle, built by `python -m viz.export_bundle`) and fall
back to a live PySCF/Qiskit call -- chem.chemistry.build_molecule (geometry
only, no SCF) and this module's own circuit builders -- only for a point the
bundle doesn't have yet. Once the bundle is built for every saved scan point,
this is the one view in the dashboard that no longer needs either package
installed to run (PRD NFR-08).
"""

import io
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
import streamlit as st

from viz.data import scan_points

MAX_DRAWN_INSTRUCTIONS = 60  # bigger circuits (LiH UCCSD ~2,900 gates) show this many, labelled
ATOM_STYLE = {  # CPK-ish colour, marker size
    "H": ("#f1f3f5", 18), "Li": ("#b197fc", 30), "N": ("#4dabf7", 26),
}
DEFAULT_STYLE = ("#ff922b", 24)
BOND_TOLERANCE = 1.05  # bonds = atom pairs within 5% of the shortest interatomic distance

BUNDLE_DIR = Path(__file__).resolve().parents[1] / "bundle"
GEOMETRY_CIRCUIT_CACHE_PATH = BUNDLE_DIR / "geometry_circuit_cache.json"

_bundle_cache = None


def _load_bundle_cache():
    global _bundle_cache
    if _bundle_cache is None:
        if GEOMETRY_CIRCUIT_CACHE_PATH.exists():
            with open(GEOMETRY_CIRCUIT_CACHE_PATH, encoding="utf-8") as f:
                _bundle_cache = json.load(f)
        else:
            _bundle_cache = {"molecules": {}}
    return _bundle_cache


# --- pure helpers (no Streamlit; tested in tests/test_viz_molecule_circuit.py) -------------

def geometry(molecule, bond_length):
    """(symbols, coords in Angstrom, n_orbitals, n_electrons), from the offline
    bundle's cache if present, else a live chem.chemistry.build_molecule call."""
    cached = (
        _load_bundle_cache()["molecules"]
        .get(molecule, {})
        .get("bond_lengths", {})
        .get(f"{bond_length:g}")
    )
    if cached:
        return (cached["symbols"], np.array(cached["coords"]),
                cached["n_orbitals"], cached["n_electrons"])

    from chem.chemistry import build_molecule

    mol = build_molecule(molecule, bond_length=bond_length)
    symbols = [mol.atom_symbol(i) for i in range(mol.natm)]
    return symbols, mol.atom_coords(unit="Angstrom"), mol.nao, mol.nelectron


def bonds(coords):
    """Index pairs drawn as bonds: nearest neighbours (works for diatomics, H4 square, H6 chain)."""
    n = len(coords)
    pairs = [(i, j, float(np.linalg.norm(coords[i] - coords[j])))
             for i in range(n) for j in range(i + 1, n)]
    if not pairs:
        return []
    shortest = min(d for _, _, d in pairs)
    return [(i, j, d) for i, j, d in pairs if d <= shortest * BOND_TOLERANCE]


def build_circuit(ansatz, n_orbitals, n_electrons):
    """The exact circuit the scans run for `ansatz`, or None if no builder is registered."""
    from quantum.qubit_mapping import build_uccsd_ansatz
    from quantum.scan_config import build_ansatzes

    if ansatz == "uccsd":
        return build_uccsd_ansatz(n_orbitals, n_electrons)
    return build_ansatzes(2 * n_orbitals, n_electrons).get(ansatz)


def truncate(circuit, max_instructions=MAX_DRAWN_INSTRUCTIONS):
    """First `max_instructions` instructions of `circuit` (for drawing), and whether it was cut."""
    if len(circuit.data) <= max_instructions:
        return circuit, False
    head = circuit.copy_empty_like()
    for inst in circuit.data[:max_instructions]:
        head.append(inst)
    return head, True


# --- Streamlit view ---------------------------------------------------------------------

# Streamlit runs every rerun on a fresh thread, and building a qiskit-nature UCCSD
# circuit on one thread and then efficient_su2 on another segfaults the process
# (qiskit 2.6 / qiskit-nature 0.8). All circuit work goes through this one thread.
_QISKIT_THREAD = ThreadPoolExecutor(max_workers=1, thread_name_prefix="viz-qiskit")


@st.cache_data(show_spinner=False)
def _circuit_png(ansatz, n_orbitals, n_electrons):
    return _QISKIT_THREAD.submit(_draw_circuit, ansatz, n_orbitals, n_electrons).result()


def _cached_circuit_png(molecule, ansatz, n_orbitals, n_electrons):
    """Bundle cache first (no Qiskit call); live _circuit_png for anything not cached."""
    cached = _load_bundle_cache()["molecules"].get(molecule, {}).get("circuits", {}).get(ansatz)
    if cached:
        png_path = BUNDLE_DIR / cached["png_path"]
        if png_path.exists():
            return png_path.read_bytes(), cached["cost"], cached["truncated_from"]
    return _circuit_png(ansatz, n_orbitals, n_electrons)


def _draw_circuit(ansatz, n_orbitals, n_electrons):
    import matplotlib
    matplotlib.use("Agg")
    from quantum.scan_config import circuit_cost

    circuit = build_circuit(ansatz, n_orbitals, n_electrons)
    if circuit is None:
        return None, None, None
    drawn, cut = truncate(circuit)
    fig = drawn.draw("mpl", fold=30, style="iqp")
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    return buf.getvalue(), circuit_cost(circuit), (len(circuit.data) if cut else None)


def _molecule_figure(symbols, coords):
    fig = go.Figure()
    for i, j, d in bonds(coords):
        (x0, y0, z0), (x1, y1, z1) = coords[i], coords[j]
        fig.add_trace(go.Scatter3d(x=[x0, x1], y=[y0, y1], z=[z0, z1], mode="lines",
                                   line=dict(color="#868e96", width=8), hoverinfo="skip",
                                   showlegend=False))
        fig.add_trace(go.Scatter3d(x=[(x0 + x1) / 2], y=[(y0 + y1) / 2], z=[(z0 + z1) / 2],
                                   mode="text", text=[f"{d:.3f} Å"], showlegend=False,
                                   textfont=dict(color="#adb5bd")))
    for sym in dict.fromkeys(symbols):
        idx = [k for k, s in enumerate(symbols) if s == sym]
        colour, size = ATOM_STYLE.get(sym, DEFAULT_STYLE)
        fig.add_trace(go.Scatter3d(x=coords[idx, 0], y=coords[idx, 1], z=coords[idx, 2],
                                   mode="markers+text", text=[sym] * len(idx), name=sym,
                                   marker=dict(size=size, color=colour, line=dict(width=1)),
                                   textfont=dict(color="#212529")))
    centre = coords.mean(axis=0)
    half = max(1.0, float(np.abs(coords - centre).max()) * 1.3)
    axis = lambda c: dict(range=[c - half, c + half], showbackground=False,
                          showticklabels=False, title="", showgrid=False, zeroline=False)
    fig.update_layout(scene=dict(xaxis=axis(centre[0]), yaxis=axis(centre[1]), zaxis=axis(centre[2]),
                                 aspectmode="cube"),
                      height=460, margin=dict(l=0, r=0, t=10, b=0),
                      legend=dict(orientation="h"))
    return fig


def render(data, molecule, ansatz):
    points = scan_points(data, molecule, ansatz)
    if not points:
        st.warning(f"No scan points for {molecule}.")
        return
    grid = [p["bond_length_angstrom"] for p in points]
    selected = st.select_slider("Scan point: bond length (Å)", options=grid,
                                value=grid[len(grid) // 2], key=f"geom_{molecule}")

    try:
        symbols, coords, n_orbitals, n_electrons = geometry(molecule, selected)
    except (ValueError, KeyError) as exc:
        st.warning(f"No geometry builder for {molecule} in chem/chemistry.py yet ({exc}).")
        return

    left, right = st.columns([2, 3])
    with left:
        st.markdown(f"**{molecule} geometry** at {selected} Å")
        st.plotly_chart(_molecule_figure(symbols, coords), width="stretch")
        st.caption(f"{len(symbols)} atoms · STO-3G: {n_orbitals} spatial orbitals, "
                   f"{n_electrons} electrons → {2 * n_orbitals} qubits (Jordan-Wigner).")

    with right:
        if not ansatz:
            st.info("No VQE results for this molecule yet, so there's no ansatz circuit to show.")
            return
        st.markdown(f"**{ansatz} circuit** ({2 * n_orbitals} qubits)")
        with st.spinner("Building circuit…"):
            png, cost, total = _cached_circuit_png(molecule, ansatz, n_orbitals, n_electrons)
        if png is None:
            st.info(f"No circuit builder registered for '{ansatz}' in viz/views/molecule_circuit.py.")
            return
        st.image(png, width="stretch")
        if total:
            st.caption(f"Showing the first {MAX_DRAWN_INSTRUCTIONS} of {total:,} instructions.")
        st.caption("Same circuit at every bond length; only the optimized parameter values change.")
        cols = st.columns(4)
        cols[0].metric("qubits", cost["n_qubits"])
        cols[1].metric("parameters", cost["n_parameters"])
        cols[2].metric("gates (CX)", f"{cost['gate_count']:,} ({cost['two_qubit_gate_count']:,})")
        cols[3].metric("depth", f"{cost['depth']:,}")
