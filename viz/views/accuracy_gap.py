"""Comparison-report accuracy-gap view (PRD FR-41)."""


def build_accuracy_gap_data(data, molecule, ansatz=None):
    """Select saved report rows for one molecule without deriving new values."""
    report = getattr(data, "comparison_report", None) or {}
    summary = report.get("summary") or []
    points = report.get("points") or []
    molecule_points = [
        point
        for point in points
        if point.get("molecule") == molecule
        and (ansatz is None or point.get("ansatz") == ansatz)
    ]
    summary_row = next(
        (row for row in summary if row.get("molecule") == molecule),
        None,
    )
    geometry_kind = next(
        (point.get("geometry_kind") for point in molecule_points
         if point.get("geometry_kind")),
        None,
    )

    return {
        "summary": summary,
        "summary_row": summary_row,
        "points": molecule_points,
        "tolerance_mha": report.get("tolerance_mha"),
        "reference": report.get("reference"),
        "axis_label": (
            "Ring-side length (Å)"
            if geometry_kind == "square"
            else "Bond length (Å)"
        ),
    }


def _metric(value, suffix="", precision=3):
    if value is None:
        return "—"
    if isinstance(value, (int, float)):
        return f"{value:.{precision}g}{suffix}"
    return f"{value}{suffix}"


def render(data, molecule, ansatz):
    import plotly.graph_objects as go
    import streamlit as st

    view_data = build_accuracy_gap_data(data, molecule, ansatz)
    summary_row = view_data["summary_row"]
    heading, status_column = st.columns([3, 1])
    heading.subheader(f"{molecule} · Accuracy gap")

    if summary_row is None:
        status_column.badge("Report unavailable", color="gray")
        st.info("No comparison-report summary is available for this molecule.")
        if view_data["summary"]:
            st.subheader("Comparison summary")
            st.table([
                {
                    "Molecule": row.get("molecule"),
                    "gap_observed": row.get("gap_observed"),
                    "Note": row.get("note", ""),
                }
                for row in view_data["summary"]
            ])
        return

    gap_observed = summary_row.get("gap_observed")
    if gap_observed is True:
        status_column.badge("Gap observed", color="orange")
        status_column.caption("gap_observed: true")
    elif gap_observed is False:
        status_column.badge("Calibration baseline", color="blue")
        status_column.caption("gap_observed: false — calibration baseline")
    else:
        status_column.badge("gap_observed: unavailable", color="gray")

    columns = st.columns(4)
    metrics = (
        ("Max |CCSD(T) − FCI| (mHa)", summary_row.get("max_ccsd_t_error_mha"), ""),
        ("Max |VQE − FCI| (mHa)", summary_row.get("max_vqe_error_mha"), ""),
        (
            "Max-gap bond length (Å)",
            summary_row.get("bond_length_of_max_gap_angstrom"),
            " Å",
        ),
        ("FCI determinants (N_det)", summary_row.get("n_det_fci"), ""),
    )
    for column, (label, value, suffix) in zip(columns, metrics):
        with column.container(border=True):
            st.caption(label)
            st.markdown(f"#### {_metric(value, suffix)}")

    points = view_data["points"]
    tolerance = view_data["tolerance_mha"]
    if not points:
        st.info("No comparison-report points are available for this selection.")
    else:
        lengths = [point.get("bond_length_angstrom") for point in points]
        vqe_errors = [point.get("vqe_error_mha") for point in points]
        ccsd_t_errors = [point.get("ccsd_t_error_mha") for point in points]

        fig = go.Figure()
        fig.add_trace(go.Scatter(
            x=lengths,
            y=vqe_errors,
            mode="lines+markers",
            name="|VQE − FCI|",
            connectgaps=False,
            marker={"color": "#2457a7", "size": 8},
            line={"color": "#4c9aff", "width": 3},
            hovertemplate=(
                "Geometry length: %{x:.3f} Å<br>"
                "|VQE − FCI|: %{y:.4f} mHa<extra></extra>"
            ),
        ))
        fig.add_trace(go.Scatter(
            x=lengths,
            y=ccsd_t_errors,
            mode="lines+markers",
            name="|CCSD(T) − FCI|",
            connectgaps=False,
            marker={"color": "#ffb454", "size": 8},
            line={"color": "#ffb454", "width": 3},
            hovertemplate=(
                "Geometry length: %{x:.3f} Å<br>"
                "|CCSD(T) − FCI|: %{y:.4f} mHa<extra></extra>"
            ),
        ))

        flagged = [
            point for point in points
            if point.get("vqe_converged") is False
        ]
        if flagged:
            fig.add_trace(go.Scatter(
                x=[point.get("bond_length_angstrom") for point in flagged],
                y=[point.get("vqe_error_mha") for point in flagged],
                mode="markers",
                name="VQE not converged",
                marker={"color": "#c62828", "symbol": "x", "size": 12, "line": {"width": 2}},
                hovertemplate=(
                    "Bond length: %{x:g} Å<br>"
                    "|VQE − FCI|: %{y:.3f} mHa<br>"
                    "vqe_converged: false<extra></extra>"
                ),
            ))

        if isinstance(tolerance, (int, float)):
            fig.add_hrect(
                y0=0,
                y1=tolerance,
                fillcolor="rgba(46, 204, 113, 0.12)",
                line_width=0,
                layer="below",
            )
            fig.add_hline(
                y=tolerance,
                line_dash="dash",
                line_color="#337a3b",
                annotation_text=f"{tolerance:g} mHa chemical-accuracy threshold",
                annotation_position="top left",
            )

        unavailable_points = [
            point
            for point in points
            if point.get("ccsd_t_error_mha") is None
        ]
        for index, point in enumerate(unavailable_points):
            length = point.get("bond_length_angstrom")
            if isinstance(length, (int, float)):
                ccsd_status = (
                    "failed"
                    if point.get("ccsd_t_converged") is False
                    else "error unavailable"
                )
                fig.add_annotation(
                    x=0.99,
                    y=0.98 - index * 0.09,
                    xref="paper",
                    yref="paper",
                    xanchor="right",
                    yanchor="top",
                    text=f"CCSD(T) {ccsd_status}: {molecule} @ {length:g} Å",
                    showarrow=False,
                    bgcolor="rgba(25, 30, 40, 0.92)",
                    bordercolor="#ffb454",
                    borderwidth=1,
                    font={"color": "#ffffff"},
                )

        tolerance_text = (
            f"Chemical-accuracy tolerance: {tolerance:g} mHa."
            if isinstance(tolerance, (int, float))
            else "Chemical-accuracy tolerance is not recorded in this report."
        )
        reference = view_data["reference"] or "exact FCI"
        fig.update_layout(
            template="plotly_dark",
            height=380,
            margin={"t": 95, "b": 45},
            xaxis_title=view_data["axis_label"],
            yaxis_title="Absolute error vs exact FCI (mHa)",
            legend_title="Reference error",
            hovermode="x unified",
            title={
                "text": f"{molecule} · Errors against {reference} · {tolerance_text}",
                "x": 0.01,
                "xanchor": "left",
            },
            legend={
                "orientation": "h",
                "yanchor": "bottom",
                "y": 1.02,
                "xanchor": "left",
                "x": 0,
            },
        )
        st.plotly_chart(fig, width="stretch")

    note = summary_row.get("note")
    if note:
        with st.container(border=True):
            st.markdown("**Honest-framing note · comparison report**")
            st.write(note)
    else:
        st.warning("The comparison report has no honest-framing note for this molecule.")

    st.subheader("All-molecule comparison")
    summary = view_data["summary"]
    for start in range(0, len(summary), 4):
        rows = summary[start:start + 4]
        for column, row in zip(st.columns(4), rows):
            with column.container(border=True):
                st.markdown(f"**{row.get('molecule', 'Unknown')}**")
                if row.get("gap_observed") is True:
                    st.badge("Gap observed", color="orange")
                elif row.get("gap_observed") is False:
                    st.badge("Calibration baseline", color="blue")
                else:
                    st.badge("gap_observed: unavailable", color="gray")
                st.caption(
                    f"Max errors (mHa) · CCSD(T): "
                    f"{_metric(row.get('max_ccsd_t_error_mha'))} · "
                    f"VQE: {_metric(row.get('max_vqe_error_mha'))}"
                )
                st.caption(
                    f"Max-gap length: "
                    f"{_metric(row.get('bond_length_of_max_gap_angstrom'), ' Å')} · "
                    f"N_det: {_metric(row.get('n_det_fci'))}"
                )

    st.subheader("Report summary and notes")
    st.table([
        {
            "Molecule": row.get("molecule"),
            "gap_observed": row.get("gap_observed"),
            "Max |CCSD(T) − FCI| (mHa)": row.get("max_ccsd_t_error_mha"),
            "Max |VQE − FCI| (mHa)": row.get("max_vqe_error_mha"),
            "Max-gap length (Å)": row.get("bond_length_of_max_gap_angstrom"),
            "N_det": row.get("n_det_fci"),
            "Note": row.get("note", ""),
        }
        for row in view_data["summary"]
    ])
