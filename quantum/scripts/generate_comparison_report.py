"""Generate the CCSD(T)-vs-VQE comparison report from saved scan results."""

import json
import math
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CLASSICAL_SCAN_PATH = ROOT / "chem" / "data" / "classical_scan_results.json"
VQE_SCAN_PATH = ROOT / "quantum" / "data" / "vqe_bond_scan_results.json"
CLASSICAL_COSTS_PATH = ROOT / "chem" / "data" / "classical_costs.json"
ADAPT_SCAN_PATH = ROOT / "quantum" / "data" / "adapt_vqe_scan_results.json"
REPORT_FILENAME = "comparison_report.json"
TOLERANCE_MHA = 1.6
FCI_ENERGY_TOLERANCE_HA = 1e-8
MOLECULES = ("H2", "LiH", "H4", "H6")
CALIBRATION_MOLECULES = {"H2", "LiH"}
# MOLEQ-43: N2's UCCSD VQE is measured-infeasible on available hardware (see
# _classical_only_note), not just unrun -- every point here is classical-only
# (CCSD(T)/FCI/HF), with vqe_* and adapt_vqe_* fields null, same schema as
# every other molecule (PRD §9.1/§9.2), never a separate report shape.
CLASSICAL_ONLY_MOLECULES = ("N2",)


def _read_json(path):
    with path.open(encoding="utf-8") as file:
        return json.load(file)


def _point_key(row):
    return row["molecule"], round(row["bond_length_angstrom"], 6)


def _index_rows(rows, source_name):
    indexed = {}
    for row in rows:
        key = _point_key(row)
        if key in indexed:
            raise ValueError(f"Duplicate {source_name} scan point: {key}")
        indexed[key] = row
    return indexed


def _n_det_fci(molecule, point, costs):
    cost_entry = costs.get("molecules", {}).get(molecule)
    if cost_entry and isinstance(cost_entry.get("n_det"), int):
        return cost_entry["n_det"]

    # Neutral H4/H6 have respectively two/three alpha and beta electrons.
    if molecule in {"H4", "H6"}:
        n_electrons = int(molecule[1:])
        n_orbitals = point["n_qubits"] // 2
        n_per_spin = n_electrons // 2
        return comb(n_orbitals, n_per_spin) ** 2
    return None


def _honest_framing_note(n_det, cost_entry):
    fci_timing = cost_entry.get("methods", {}).get("FCI", {}) if cost_entry else {}
    measured_seconds = fci_timing.get("wall_s_median")
    timing_text = (
        f", measured median FCI time {measured_seconds:.6g} s"
        if isinstance(measured_seconds, (int, float))
        else ""
    )
    return (
        f"FCI is solved directly in a {n_det}-determinant space (cheap at this size"
        f"{timing_text}); this demonstrates algorithm accuracy on a classical "
        "simulator, NOT quantum hardware advantage (PRD §3)."
    )


def _classical_only_note(n_det):
    return (
        f"Classical reference only (HF/CCSD(T)/FCI): N2's UCCSD VQE is measured-"
        "infeasible on current hardware, not merely unrun. 20 qubits / 609 UCCSD "
        "parameters / 2,951 Pauli terms; a single noiseless StatevectorEstimator "
        "energy evaluation measured ~120 s, and a single ADAPT-VQE pool-gradient "
        "evaluation over its 609-operator pool measured ~16 s -- full convergence "
        "at every one of 8 scan points would be days of compute (PRD §2/§10, "
        f"MOLEQ-43). FCI itself stays cheap ({n_det} determinants): this is a "
        "classical-method comparison (CCSD(T) vs. FCI), not a quantum result, "
        "and not a hardware-advantage claim (PRD §3)."
    )


def build_report(classical_data, vqe_data, costs=None, adapt_data=None):
    """Join saved scans and return the report; no chemistry or VQE is run here.

    `adapt_data` (optional, AA-02) holds the ADAPT-VQE re-runs of the points UCCSD
    flagged. It is reported next to UCCSD, never in place of it: every point keeps
    its UCCSD fields, and the `adapt_vqe_*` fields are null where ADAPT-VQE was
    not run.
    """
    costs = costs or {}
    adapt_by_key = _index_rows(adapt_data["points"], "ADAPT-VQE") if adapt_data else {}
    classical_rows = [
        {**row, "molecule": molecule}
        for molecule, rows in classical_data.items()
        for row in rows
    ]
    vqe_rows = vqe_data["points"]
    classical_by_key = _index_rows(classical_rows, "classical")
    vqe_by_key = _index_rows(vqe_rows, "VQE")

    for molecule in ("H4", "H6"):
        classical_keys = {key for key in classical_by_key if key[0] == molecule}
        vqe_keys = {key for key in vqe_by_key if key[0] == molecule}
        if classical_keys != vqe_keys:
            raise ValueError(
                f"{molecule} classical/VQE grids differ: "
                f"classical-only={sorted(classical_keys - vqe_keys)}, "
                f"VQE-only={sorted(vqe_keys - classical_keys)}"
            )

    matched_keys = sorted(
        key
        for key in classical_by_key.keys() & vqe_by_key.keys()
        if key[0] in MOLECULES
    )
    matched_molecules = {key[0] for key in matched_keys}
    missing_molecules = set(MOLECULES) - matched_molecules
    if missing_molecules:
        raise ValueError(f"Missing comparison data for: {sorted(missing_molecules)}")

    classical_only_keys = sorted(
        key for key in classical_by_key if key[0] in CLASSICAL_ONLY_MOLECULES
    )

    points = []
    for key in classical_only_keys:
        classical = classical_by_key[key]
        fci_classical = classical["exact_energy_ha"]
        ccsd_t_energy = classical.get("ccsd_t_energy_ha")
        ccsd_t_error = (
            abs(ccsd_t_energy - fci_classical) * 1000 if ccsd_t_energy is not None else None
        )
        cost_entry = costs.get("molecules", {}).get(key[0]) or {}
        n_qubits = 2 * cost_entry["n_orb"] if cost_entry.get("n_orb") is not None else None
        points.append(
            {
                "molecule": key[0],
                "geometry_kind": classical.get("geometry_kind", "diatomic"),
                "ansatz": None,
                "bond_length_angstrom": classical["bond_length_angstrom"],
                "n_qubits": n_qubits,
                "hf_energy_ha": classical["hf_energy_ha"],
                "ccsd_t_energy_ha": ccsd_t_energy,
                "exact_energy_ha": fci_classical,
                "vqe_energy_ha": None,
                "vqe_error_mha": None,
                "ccsd_t_error_mha": ccsd_t_error,
                "vqe_converged": None,
                "ccsd_t_converged": classical.get(
                    "ccsd_t_converged", ccsd_t_energy is not None
                ),
                "energy_ordering_ok": classical.get("energy_ordering_ok", False),
                "adapt_vqe_energy_ha": None,
                "adapt_vqe_error_mha": None,
                "adapt_vqe_converged": None,
                "adapt_vqe_n_operators": None,
            }
        )

    for key in matched_keys:
        classical = classical_by_key[key]
        vqe = vqe_by_key[key]
        fci_classical = classical["exact_energy_ha"]
        fci_vqe = vqe["exact_energy"]
        if not math.isclose(
            fci_classical,
            fci_vqe,
            rel_tol=0.0,
            abs_tol=FCI_ENERGY_TOLERANCE_HA,
        ):
            raise ValueError(
                f"FCI energies disagree for {key}: "
                f"classical={fci_classical}, VQE={fci_vqe}"
            )

        adapt = adapt_by_key.get(key)
        ccsd_t_energy = classical.get("ccsd_t_energy_ha")
        ccsd_t_error = (
            abs(ccsd_t_energy - fci_classical) * 1000
            if ccsd_t_energy is not None
            else None
        )
        points.append(
            {
                "molecule": key[0],
                "geometry_kind": classical.get(
                    "geometry_kind", vqe.get("geometry_kind", "diatomic")
                ),
                "ansatz": vqe.get("ansatz", "uccsd"),
                "bond_length_angstrom": classical["bond_length_angstrom"],
                "n_qubits": vqe["n_qubits"],
                "hf_energy_ha": classical["hf_energy_ha"],
                "ccsd_t_energy_ha": ccsd_t_energy,
                "exact_energy_ha": fci_classical,
                "vqe_energy_ha": vqe["final_energy"],
                "vqe_error_mha": abs(vqe["final_energy"] - fci_classical) * 1000,
                "ccsd_t_error_mha": ccsd_t_error,
                "vqe_converged": vqe["converged"],
                "ccsd_t_converged": classical.get(
                    "ccsd_t_converged", ccsd_t_energy is not None
                ),
                "energy_ordering_ok": classical.get("energy_ordering_ok", False),
                "adapt_vqe_energy_ha": adapt["final_energy"] if adapt else None,
                "adapt_vqe_error_mha": (
                    abs(adapt["final_energy"] - fci_classical) * 1000 if adapt else None
                ),
                "adapt_vqe_converged": adapt["converged"] if adapt else None,
                "adapt_vqe_n_operators": adapt["n_operators"] if adapt else None,
            }
        )

    summary = []
    for molecule in MOLECULES:
        molecule_points = [row for row in points if row["molecule"] == molecule]
        ccsd_t_points = [
            row for row in molecule_points if row["ccsd_t_error_mha"] is not None
        ]
        max_gap_point = max(
            ccsd_t_points,
            key=lambda row: row["ccsd_t_error_mha"] - row["vqe_error_mha"],
            default=None,
        )
        max_gap_mha = (
            max_gap_point["ccsd_t_error_mha"] - max_gap_point["vqe_error_mha"]
            if max_gap_point
            else None
        )
        gap_observed = (
            False
            if molecule in CALIBRATION_MOLECULES
            else max_gap_mha is not None and max_gap_mha > TOLERANCE_MHA
        )
        representative_point = molecule_points[0]
        cost_entry = costs.get("molecules", {}).get(molecule)
        n_det = _n_det_fci(molecule, representative_point, costs)
        adapt_errors = [
            row["adapt_vqe_error_mha"]
            for row in molecule_points
            if row["adapt_vqe_error_mha"] is not None
        ]

        summary.append(
            {
                "molecule": molecule,
                "gap_observed": gap_observed,
                "max_ccsd_t_error_mha": max(
                    (row["ccsd_t_error_mha"] for row in ccsd_t_points),
                    default=None,
                ),
                "max_vqe_error_mha": max(
                    row["vqe_error_mha"] for row in molecule_points
                ),
                "bond_length_of_max_gap_angstrom": (
                    max_gap_point["bond_length_angstrom"]
                    if gap_observed and max_gap_point
                    else None
                ),
                "n_det_fci": n_det,
                "max_adapt_vqe_error_mha": max(adapt_errors, default=None),
                "note": _honest_framing_note(n_det, cost_entry),
            }
        )

    for molecule in CLASSICAL_ONLY_MOLECULES:
        molecule_points = [row for row in points if row["molecule"] == molecule]
        if not molecule_points:
            continue  # N2's classical scan hasn't been run yet -- omit, don't crash
        ccsd_t_points = [
            row for row in molecule_points if row["ccsd_t_error_mha"] is not None
        ]
        cost_entry = costs.get("molecules", {}).get(molecule)
        n_det = _n_det_fci(molecule, molecule_points[0], costs)

        summary.append(
            {
                "molecule": molecule,
                "gap_observed": None,  # no VQE ran at all -- not "no gap", simply unknown
                "max_ccsd_t_error_mha": max(
                    (row["ccsd_t_error_mha"] for row in ccsd_t_points), default=None,
                ),
                "max_vqe_error_mha": None,
                "bond_length_of_max_gap_angstrom": None,
                "n_det_fci": n_det,
                "max_adapt_vqe_error_mha": None,
                "note": _classical_only_note(n_det),
            }
        )

    return {
        "tolerance_mha": TOLERANCE_MHA,
        "reference": "exact FCI",
        "points": points,
        "summary": summary,
    }


def _plot_molecule(molecule, points, summary, output_path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    molecule_points = sorted(
        (row for row in points if row["molecule"] == molecule),
        key=lambda row: row["bond_length_angstrom"],
    )
    lengths = [row["bond_length_angstrom"] for row in molecule_points]
    vqe_errors = [row["vqe_error_mha"] for row in molecule_points]
    ccsd_t_errors = [
        row["ccsd_t_error_mha"]
        if row["ccsd_t_error_mha"] is not None
        else float("nan")
        for row in molecule_points
    ]

    fig, axis = plt.subplots(figsize=(9, 5.5))
    axis.plot(lengths, vqe_errors, marker="o", label="|VQE - FCI|")
    axis.plot(lengths, ccsd_t_errors, marker="s", label="|CCSD(T) - FCI|")
    adapt_points = [row for row in molecule_points if row["adapt_vqe_error_mha"] is not None]
    if adapt_points:
        axis.plot(
            [row["bond_length_angstrom"] for row in adapt_points],
            [row["adapt_vqe_error_mha"] for row in adapt_points],
            marker="^",
            linestyle=":",
            color="tab:green",
            label="|ADAPT-VQE - FCI| (UCCSD-flagged points only)",
        )
    unconverged_points = [row for row in molecule_points if not row["vqe_converged"]]
    if unconverged_points:
        axis.scatter(
            [row["bond_length_angstrom"] for row in unconverged_points],
            [row["vqe_error_mha"] for row in unconverged_points],
            marker="x",
            color="tab:blue",
            zorder=3,
            label="VQE not converged",
        )
    for row in molecule_points:
        if row["ccsd_t_error_mha"] is None:
            axis.annotate(
                "CCSD(T) unavailable",
                (row["bond_length_angstrom"], 0),
                xytext=(0, 8),
                textcoords="offset points",
                ha="center",
                fontsize=8,
            )

    axis.axhline(
        TOLERANCE_MHA,
        color="tab:red",
        linestyle="--",
        label=f"Chemical accuracy ({TOLERANCE_MHA} mHa)",
    )
    axis.set(
        xlabel="Bond length / geometry parameter (Angstrom)",
        ylabel="Absolute energy error vs. exact FCI (mHa)",
        title=(
            f"{molecule}: VQE and CCSD(T) error vs. bond length\n"
            "Reference: exact FCI"
        ),
    )
    axis.set_ylim(bottom=0)
    axis.grid(alpha=0.25)
    axis.legend()
    fig.text(
        0.5,
        0.01,
        summary["note"],
        ha="center",
        va="bottom",
        wrap=True,
        fontsize=8,
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "white", "alpha": 0.9},
    )
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def generate_report(output_dir=None):
    output_dir = Path(output_dir) if output_dir else ROOT / "quantum" / "data"
    classical_data = _read_json(CLASSICAL_SCAN_PATH)
    vqe_data = _read_json(VQE_SCAN_PATH)
    costs = _read_json(CLASSICAL_COSTS_PATH) if CLASSICAL_COSTS_PATH.exists() else {}
    adapt_data = _read_json(ADAPT_SCAN_PATH) if ADAPT_SCAN_PATH.exists() else None
    report = build_report(classical_data, vqe_data, costs, adapt_data)

    output_dir.mkdir(parents=True, exist_ok=True)
    report_path = output_dir / REPORT_FILENAME
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    summary_by_molecule = {row["molecule"]: row for row in report["summary"]}
    for molecule in MOLECULES:
        _plot_molecule(
            molecule,
            report["points"],
            summary_by_molecule[molecule],
            output_dir / f"{molecule.lower()}_comparison.png",
        )
    return report, report_path


def main():
    report, report_path = generate_report()
    print(json.dumps(report["summary"], indent=2))
    print(f"\nComparison report written to {report_path}")
    print(f"Generated per-molecule plots in {report_path.parent}")


if __name__ == "__main__":
    main()
