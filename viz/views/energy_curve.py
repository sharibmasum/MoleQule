"""Potential-energy curves for the selected molecule and ansatz."""

from viz.data import scan_points, tolerance_ha

CLASSICAL_ENERGIES = {
    "HF": "hf_energy_ha",
    "CCSD(T)": "ccsd_t_energy_ha",
    "Exact FCI": "exact_energy_ha",
}


def build_curve_data(data, molecule, ansatz):
    """Prepare saved classical and VQE rows for plotting without recomputing them."""
    points = scan_points(data, molecule, ansatz)
    geometry_kind = next(
        (
            row.get("geometry_kind")
            for row in data.classical.get(molecule, [])
            if row.get("geometry_kind")
        ),
        None,
    )
    if geometry_kind is None:
        geometry_kind = next(
            (
                row.get("geometry_kind")
                for row in data.vqe_bond_scan.get("points", [])
                if row.get("molecule") == molecule and row.get("geometry_kind")
            ),
            None,
        )

    classical = {
        method: [
            (point["classical"] or {}).get(field)
            for point in points
        ]
        for method, field in CLASSICAL_ENERGIES.items()
    }
    vqe_best = []
    vqe_runs = []
    for point in points:
        runs = point["vqe_runs"]
        if not runs:
            continue
        best = min(runs, key=lambda run: run["final_energy"])
        vqe_best.append((point["bond_length_angstrom"], best["final_energy"]))
        for run in runs:
            vqe_runs.append({
                "bond_length_angstrom": point["bond_length_angstrom"],
                "final_energy": run["final_energy"],
                "error_ha": run.get("error_ha"),
                "iterations": run.get("iterations"),
                "seed": run.get("seed"),
                "converged": run.get("converged", False),
            })

    return {
        "points": points,
        "axis_label": "Ring-side length (Å)" if geometry_kind == "square" else "Bond length (Å)",
        "classical": classical,
        "vqe_best": vqe_best,
        "vqe_runs": vqe_runs,
        "tolerance_ha": tolerance_ha(data, ansatz),
    }


def render(data, molecule, ansatz):
    import plotly.graph_objects as go
    import streamlit as st

    curves = build_curve_data(data, molecule, ansatz)
    points = curves["points"]
    st.subheader(f"{molecule} · potential-energy curve")
    if not points:
        st.info("No scan points are available for this molecule yet.")
        return

    lengths = [point["bond_length_angstrom"] for point in points]
    if len(lengths) == 1:
        selected_length = lengths[0]
    else:
        selected_length = st.select_slider(
            "Scan point",
            options=lengths,
            value=lengths[0],
            format_func=lambda length: f"{length:g} Å",
        )

    tolerance = curves["tolerance_ha"]
    if tolerance is None:
        st.warning("The scan JSON does not record a chemical-accuracy tolerance.")
    else:
        st.caption(
            f"Chemical-accuracy tolerance: {tolerance * 1000:.1f} mHa. "
            "VQE errors and convergence are measured against the exact FCI "
            "reference saved for the same scan point."
        )

    fig = go.Figure()
    for method, energies in curves["classical"].items():
        if any(energy is not None for energy in energies):
            fig.add_trace(go.Scatter(
                x=lengths,
                y=energies,
                mode="lines+markers",
                name=method,
                connectgaps=False,
            ))

    if curves["vqe_best"]:
        fig.add_trace(go.Scatter(
            x=[point[0] for point in curves["vqe_best"]],
            y=[point[1] for point in curves["vqe_best"]],
            mode="lines",
            name="VQE lowest-energy line",
            connectgaps=False,
            line={"color": "#6f42c1", "width": 2},
        ))

    for converged, label, color, symbol in (
        (True, "VQE runs · converged", "#6f42c1", "circle"),
        (False, "VQE runs · flagged", "#d62728", "x"),
    ):
        runs = [run for run in curves["vqe_runs"] if run["converged"] is converged]
        if not runs:
            continue
        hover = []
        for run in runs:
            status = "converged" if run["converged"] else "not converged"
            details = [
                f"Bond length: {run['bond_length_angstrom']:g} Å",
                f"VQE energy: {run['final_energy']:.10f} Ha",
                f"Status: {status}",
            ]
            if run["error_ha"] is not None:
                details.append(f"Error vs FCI: {run['error_ha'] * 1000:.3f} mHa")
            if run["iterations"] is not None:
                details.append(f"Iterations: {run['iterations']}")
            if run["seed"] is not None:
                details.append(f"Seed: {run['seed']}")
            hover.append("<br>".join(details))
        fig.add_trace(go.Scatter(
            x=[run["bond_length_angstrom"] for run in runs],
            y=[run["final_energy"] for run in runs],
            mode="markers",
            name=label,
            marker={"color": color, "symbol": symbol, "size": 9},
            text=hover,
            hovertemplate="%{text}<extra></extra>",
        ))

    fig.add_vline(x=selected_length, line_dash="dash", line_color="gray")
    fig.update_layout(
        xaxis_title=curves["axis_label"],
        yaxis_title="Energy (Ha)",
        legend_title="Method",
        hovermode="closest",
    )
    st.plotly_chart(fig, width="stretch")

    selected = next(
        point for point in points
        if point["bond_length_angstrom"] == selected_length
    )
    classical = selected["classical"] or {}
    energy_rows = [
        {"Method": method, "Energy (Ha)": classical.get(field), "Status": ""}
        for method, field in CLASSICAL_ENERGIES.items()
    ]
    for run in selected["vqe_runs"]:
        energy_rows.append({
            "Method": "VQE" + (f" · seed {run['seed']}" if run.get("seed") is not None else ""),
            "Energy (Ha)": run["final_energy"],
            "Status": "converged" if run.get("converged") else "flagged: not converged",
        })
    fci_ref = classical.get("exact_energy_ha")
    if fci_ref is None and selected["vqe_runs"]:
        fci_ref = selected["vqe_runs"][0].get("exact_energy")
    fci_text = f"{fci_ref:.6f} Ha" if isinstance(fci_ref, (int, float)) else "not available"
    st.caption(f"Selected point: {selected_length:g} Å · Exact FCI reference: {fci_text}.")
    st.dataframe(energy_rows, width="stretch", hide_index=True)
    if any(not run.get("converged") for run in selected["vqe_runs"]):
        st.warning("This point includes a VQE run flagged as not converged; it remains shown on the curve.")
