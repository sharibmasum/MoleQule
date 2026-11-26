"""Overview: the raw joined scan rows for the selected molecule/ansatz.

Shows exactly what the data layer loaded, so it doubles as a check that a new
molecule's rows were picked up. Flagged (converged: false) runs stay visible.
"""

import streamlit as st

from viz.data import scan_points, tolerance_ha

MHA = 1000.0


def _best_run(runs):
    """Lowest-energy run at a point (several seeds for ansatz-scan ansatzes)."""
    return min(runs, key=lambda r: r["final_energy"]) if runs else None


def render(data, molecule, ansatz):
    points = scan_points(data, molecule, ansatz)
    tol = tolerance_ha(data, ansatz)
    st.subheader(f"{molecule} · {ansatz or 'classical only'}")
    if tol is not None:
        st.caption(f"Chemical-accuracy tolerance: {tol * MHA:.1f} mHa, measured against exact FCI.")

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
                               if p["vqe_runs"] else "—"),
        })
    st.dataframe(rows, width="stretch", hide_index=True)

    flagged = [p["bond_length_angstrom"] for p in points
               if any(not r["converged"] for r in p["vqe_runs"])]
    if flagged:
        st.warning("Runs that missed chemical accuracy (kept, not dropped) at: "
                   + ", ".join(f"{b} Å" for b in flagged))
