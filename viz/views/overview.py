"""Overview: the raw joined scan rows for the selected molecule/ansatz.

Shows exactly what the data layer loaded, so it doubles as a check that a new
molecule's rows were picked up. Flagged (converged: false) runs stay visible.
A missing value shows as "—", and a caption says why (MOLEQ-58).
"""

import streamlit as st

from viz.data import scan_points, tolerance_ha

MHA = 1000.0
BLANK = "—"
NUMBER_COLUMNS = (
    "bond length (Å)", "HF (Ha)", "CCSD(T) (Ha)", "FCI (Ha)", "VQE best (Ha)",
    "|VQE − FCI| (mHa)", "|CCSD(T) − FCI| (mHa)",
)


def _best_run(runs):
    """Lowest-energy run at a point (several seeds for ansatz-scan ansatzes)."""
    return min(runs, key=lambda r: r["final_energy"]) if runs else None


def build_rows(points):
    """One table row per scan point; None where a value wasn't computed."""
    rows = []
    for p in points:
        c, best = p["classical"] or {}, _best_run(p["vqe_runs"])
        fci = c.get("exact_energy_ha")
        ccsd_t = c.get("ccsd_t_energy_ha")
        rows.append({
            "bond length (Å)": p["bond_length_angstrom"],
            "HF (Ha)": c.get("hf_energy_ha"),
            "CCSD(T) (Ha)": ccsd_t,
            "FCI (Ha)": fci,
            "VQE best (Ha)": best["final_energy"] if best else None,
            "|VQE − FCI| (mHa)": best["error_ha"] * MHA if best else None,
            "|CCSD(T) − FCI| (mHa)": abs(ccsd_t - fci) * MHA if None not in (ccsd_t, fci) else None,
            "runs converged": (f"{sum(r['converged'] for r in p['vqe_runs'])}/{len(p['vqe_runs'])}"
                               if p["vqe_runs"] else BLANK),
        })
    return rows


def explain_blanks(points):
    """One sentence per reason a cell is blank, listing the bond lengths it applies to."""
    def lengths(selected):
        return ", ".join(f"{p['bond_length_angstrom']:g}" for p in selected) + " Å"

    no_classical = [p for p in points if not p["classical"]]
    no_vqe = [p for p in points if not p["vqe_runs"]]
    no_ccsd_t = [p for p in points
                 if p["classical"] and p["classical"].get("ccsd_t_energy_ha") is None]

    reasons = []
    if no_classical:
        reasons.append(f"No HF, CCSD(T) or FCI at {lengths(no_classical)}: "
                       "not on the classical scan's grid.")
    if no_vqe and len(no_vqe) == len(points):
        reasons.append("No VQE values: VQE has not been run for this molecule.")
    elif no_vqe:
        reasons.append(f"No VQE at {lengths(no_vqe)}: not on this VQE scan's grid.")
    if no_ccsd_t:
        reasons.append(f"No CCSD(T) at {lengths(no_ccsd_t)}: CCSD(T) did not converge.")
    return reasons


def render(data, molecule, ansatz):
    points = scan_points(data, molecule, ansatz)
    tol = tolerance_ha(data, ansatz)
    st.subheader(f"{molecule} · {ansatz or 'classical only'}")
    if tol is not None:
        st.caption(f"Chemical-accuracy tolerance: {tol * MHA:.1f} mHa, measured against exact FCI.")

    # NumberColumn keeps an all-blank column (N2's VQE) right-aligned like the others.
    st.dataframe(build_rows(points), width="stretch", hide_index=True, placeholder=BLANK,
                 column_config={name: st.column_config.NumberColumn() for name in NUMBER_COLUMNS})
    reasons = explain_blanks(points)
    if reasons:
        st.caption(f"{BLANK} means no value. " + " ".join(reasons))

    flagged = [p["bond_length_angstrom"] for p in points
               if any(not r["converged"] for r in p["vqe_runs"])]
    if flagged:
        st.warning("Runs that missed chemical accuracy (kept, not dropped) at: "
                   + ", ".join(f"{b} Å" for b in flagged))
