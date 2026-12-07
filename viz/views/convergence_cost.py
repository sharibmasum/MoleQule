"""VZ-04 · Optimizer-convergence & circuit-cost view (PRD FR-42).

Plots the VQE optimizer's iteration-by-iteration energy trace next to
circuit_cost()'s gate/depth/qubit figures for the same run, so the audience
can see *why* a bigger molecule costs more, not just that it does. UCCSD and
(where it was re-run) ADAPT-VQE are shown side by side for the same point
(PRD §5.3) -- this is the whole reason MOLEQ-56 saved energy_trace_ha and a
per-molecule circuit_cost next to the main bond scan.
"""

from viz.data import circuit_cost, convergence_points, convergence_runs

ANSATZ_LABELS = {"uccsd": "UCCSD", "adapt_vqe": "ADAPT-VQE"}
ANSATZ_COLORS = {"uccsd": "#6f42c1", "adapt_vqe": "#2f9e44"}


def build_convergence_data(data, molecule, bond_length):
    """Saved runs at (molecule, bond_length), paired with each one's circuit cost.

    Returns {"runs": [{"ansatz", "label", "color", "trace", "run", "cost"}]}.
    `cost` is UCCSD's saved circuit_cost() dict, or, for ADAPT-VQE (whose
    circuit grows per point and isn't saved as a fixed circuit_cost), the
    run's own saved operator-count fields -- never recomputed here (NFR-08).
    """
    runs = convergence_runs(data, molecule, bond_length)
    prepared = []
    for run in runs:
        ansatz = run.get("ansatz") or data.vqe_bond_scan.get("ansatz", "uccsd")
        prepared.append({
            "ansatz": ansatz,
            "label": ANSATZ_LABELS.get(ansatz, ansatz),
            "color": ANSATZ_COLORS.get(ansatz, "#495057"),
            "trace": run.get("energy_trace_ha") or [],
            "run": run,
            "cost": circuit_cost(data, molecule, ansatz),
        })
    return {"runs": prepared}


def render(data, molecule, ansatz):
    import plotly.graph_objects as go
    import streamlit as st

    st.subheader(f"{molecule} · optimizer convergence & circuit cost")

    lengths = convergence_points(data, molecule)
    if not lengths:
        st.info("No saved VQE run (UCCSD or ADAPT-VQE) is available for this molecule yet.")
        return

    selected_length = (
        lengths[0] if len(lengths) == 1
        else st.select_slider("Scan point", options=lengths, value=lengths[0],
                              format_func=lambda length: f"{length:g} Å")
    )

    convergence = build_convergence_data(data, molecule, selected_length)
    runs = convergence["runs"]
    if not runs:
        st.info("No saved optimizer run has an energy trace at this point.")
        return

    fig = go.Figure()
    for run in runs:
        trace = run["trace"]
        if not trace:
            continue
        exact = run["run"].get("exact_energy")
        fig.add_trace(go.Scatter(
            x=list(range(1, len(trace) + 1)),
            y=trace,
            mode="lines+markers",
            name=run["label"] + ("" if run["run"].get("converged") else " (flagged)"),
            line={"color": run["color"], "width": 2,
                 "dash": "solid" if run["run"].get("converged") else "dot"},
            marker={"size": 5},
            hovertemplate="Evaluation %{x}<br>Energy: %{y:.8f} Ha<extra></extra>",
        ))
        if exact is not None and run is runs[0]:
            fig.add_hline(
                y=exact, line_dash="dash", line_color="gray",
                annotation_text="Exact FCI", annotation_position="bottom right",
            )
    fig.update_layout(
        xaxis_title="Energy evaluation (optimizer step)",
        yaxis_title="Total energy (Ha)",
        legend_title="Ansatz",
        hovermode="x unified",
    )
    st.plotly_chart(fig, width="stretch")

    st.caption(
        "Energy per optimizer evaluation (includes line-search steps, not just "
        "accepted steps), compared against the exact FCI reference for this point."
    )

    st.subheader("Circuit cost (same run, same point)")
    columns = st.columns(len(runs))
    for column, run in zip(columns, runs):
        with column.container(border=True):
            st.markdown(f"**{run['label']}**")
            status = "converged" if run["run"].get("converged") else "flagged: not converged"
            error = run["run"].get("error_ha")
            st.caption(f"{status}" + (f" · error {error * 1000:.3f} mHa" if error is not None else ""))
            cost = run["cost"]
            if cost:
                st.caption(f"Qubits: {cost['n_qubits']} · Parameters: {cost['n_parameters']}")
                st.caption(f"Gates: {cost['gate_count']} (CX: {cost['two_qubit_gate_count']})")
                st.caption(f"Depth: {cost['depth']}")
            elif run["ansatz"] == "adapt_vqe":
                st.caption(f"Qubits: {run['run'].get('n_qubits')}")
                st.caption(
                    f"Operators grown: {run['run'].get('n_operators')} "
                    f"of {run['run'].get('pool_size')} pool · stop: {run['run'].get('stop_reason')}"
                )
                st.caption(
                    "ADAPT-VQE's circuit grows per point, so it has no single fixed "
                    "circuit_cost() the way UCCSD does; shown here as operator count instead."
                )
            else:
                st.caption("No saved circuit_cost for this ansatz.")
