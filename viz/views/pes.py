"""VZ-02 · Potential-energy-curve view (PRD FR-40).

HF, CCSD(T), FCI and VQE energy vs bond length for the selected molecule and
ansatz, with a point selector over the scan grid. Every curve states what it
is measured against (NFR-03); VQE runs that missed chemical accuracy are
drawn as red X markers, never dropped (NFR-02).
"""

import plotly.graph_objects as go
import streamlit as st

from viz.data import scan_points, tolerance_ha

MHA = 1000.0
CLASSICAL_CURVES = [  # (label, field in the classical row, colour)
    ("HF", "hf_energy_ha", "#9e9e9e"),
    ("CCSD(T)", "ccsd_t_energy_ha", "#f4a261"),
    ("FCI (exact, reference)", "exact_energy_ha", "#e9ecef"),
]
AXIS_LABEL = {"square": "ring-side length (Å)"}  # by geometry_kind (PRD §9.1); default bond length


def axis_label(points):
    kinds = {p["classical"].get("geometry_kind") for p in points if p["classical"]}
    kinds |= {r.get("geometry_kind") for p in points for r in p["vqe_runs"]}
    kinds.discard(None)
    return AXIS_LABEL.get(kinds.pop(), "bond length (Å)") if len(kinds) == 1 else "bond length (Å)"


def best_run(runs):
    """Lowest-energy VQE run at a point (one run for UCCSD, one per seed otherwise)."""
    return min(runs, key=lambda r: r["final_energy"]) if runs else None


def pes_series(points):
    """Plot-ready series. Pure (no Streamlit), so it's testable and reusable by VZ-06.

    Returns {"classical": {label: (x, y)},
             "vqe": (x, y), "vqe_flagged": (x, y)}  # flagged = best run converged: false
    """
    out = {"classical": {}}
    for label, field, _ in CLASSICAL_CURVES:
        xy = [(p["bond_length_angstrom"], p["classical"][field])
              for p in points if p["classical"] and p["classical"].get(field) is not None]
        out["classical"][label] = tuple(map(list, zip(*xy))) if xy else ([], [])
    ok, flagged = [], []
    for p in points:
        best = best_run(p["vqe_runs"])
        if best is not None:
            (ok if best["converged"] else flagged).append((p["bond_length_angstrom"], best["final_energy"]))
    out["vqe"] = tuple(map(list, zip(*ok))) if ok else ([], [])
    out["vqe_flagged"] = tuple(map(list, zip(*flagged))) if flagged else ([], [])
    return out


def render(data, molecule, ansatz):
    points = scan_points(data, molecule, ansatz)
    if not points:
        st.warning(f"No scan points for {molecule}.")
        return
    tol = tolerance_ha(data, ansatz)
    series = pes_series(points)
    x_label = axis_label(points)

    grid = [p["bond_length_angstrom"] for p in points]
    with_classical = [p["bond_length_angstrom"] for p in points if p["classical"]] or grid
    selected = st.select_slider(f"Scan point: {x_label}", options=grid,
                                value=with_classical[len(with_classical) // 2])

    fig = go.Figure()
    for label, _, colour in CLASSICAL_CURVES:
        x, y = series["classical"][label]
        dash = "dot" if label.startswith("FCI") else None
        fig.add_trace(go.Scatter(x=x, y=y, name=label, mode="lines+markers",
                                 line=dict(color=colour, dash=dash)))
    if ansatz:
        x, y = series["vqe"]
        fig.add_trace(go.Scatter(x=x, y=y, name=f"VQE ({ansatz}), within tolerance",
                                 mode="markers", marker=dict(color="#2a9d8f", size=10)))
        x, y = series["vqe_flagged"]
        if x:
            fig.add_trace(go.Scatter(x=x, y=y, name="VQE missed chemical accuracy (flagged)",
                                     mode="markers", marker=dict(color="#e63946", size=12, symbol="x")))
    fig.add_vline(x=selected, line_dash="dash", line_color="#6c757d")
    fig.update_layout(xaxis_title=x_label, yaxis_title="energy (Ha)", height=520,
                      legend=dict(orientation="h", y=-0.2), margin=dict(t=30))
    st.plotly_chart(fig, width="stretch")

    st.caption(
        "Reference: exact FCI in the same STO-3G basis, from the same Hartree-Fock run as HF and CCSD(T). "
        + (f"VQE judged against chemical accuracy ({tol * MHA:.1f} mHa from FCI); "
           "red X = best run missed it (kept, not dropped)." if tol is not None else ""))

    p = next(p for p in points if p["bond_length_angstrom"] == selected)
    c, best = p["classical"] or {}, best_run(p["vqe_runs"])
    fci = c.get("exact_energy_ha")
    cols = st.columns(4)
    for col, (label, field, _) in zip(cols, CLASSICAL_CURVES):
        val = c.get(field)
        delta = None if val is None or fci is None or field == "exact_energy_ha" else f"{(val - fci) * MHA:+.3f} mHa vs FCI"
        col.metric(label.split(" ")[0], "—" if val is None else f"{val:.6f} Ha", delta, delta_color="off")
    if best is None:
        cols[3].metric("VQE", "—", "no VQE run at this point", delta_color="off")
    else:
        status = "within tolerance" if best["converged"] else "missed chemical accuracy"
        cols[3].metric("VQE", f"{best['final_energy']:.6f} Ha",
                       f"{best['error_ha'] * MHA:.3g} mHa vs FCI · {status}", delta_color="off")
