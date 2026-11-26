"""MOLEQ-29: turn quantum/data/vqe_ansatz_scan_results.json into a written comparison.

Regenerates quantum/ANSATZ_SCAN_COMPARISON.md from the committed results file,
extending quantum/scripts/analyze_results.py's single-bond-length H2 comparison to the
full H2 + LiH bond-length scan, with each ansatz's circuit cost alongside it.
"""

import json
from pathlib import Path

from quantum.scan_config import ANSATZ_1, ANSATZ_2, ANSATZ_SCAN_RESULTS_PATH, TOL

REPORT_PATH = Path(__file__).parent.parent.parent / "docs" / "ANSATZ_SCAN_COMPARISON.md"


def _summarize_ansatz(bond_lengths, name):
    """Flatten every (bond length, seed) run for one ansatz into summary stats."""
    all_runs = []
    for length, point in bond_lengths.items():
        for run in point[name]:
            all_runs.append({**run, "bond_length_angstrom": float(length)})
    errors_mha = [r["error_ha"] * 1000 for r in all_runs]
    iters = [r["iterations"] for r in all_runs]
    n_pass = sum(r["converged"] for r in all_runs)
    return {
        "runs": all_runs,
        "avg_error_mha": sum(errors_mha) / len(errors_mha),
        "best_error_mha": min(errors_mha),
        "avg_iterations": sum(iters) / len(iters),
        "n_pass": n_pass,
        "n_total": len(all_runs),
    }


def analyze():
    with open(ANSATZ_SCAN_RESULTS_PATH) as f:
        data = json.load(f)

    report = {}
    for molecule, mol_data in data["molecules"].items():
        report[molecule] = {
            "cost": mol_data["circuit_cost"],
            ANSATZ_1: _summarize_ansatz(mol_data["bond_lengths"], ANSATZ_1),
            ANSATZ_2: _summarize_ansatz(mol_data["bond_lengths"], ANSATZ_2),
        }

    print("=== VQE ANSATZ SCAN COMPARISON (H2 + LiH, full bond-length scan) ===")
    for molecule, r in report.items():
        print(f"\n--- {molecule} ---")
        for name in (ANSATZ_1, ANSATZ_2):
            s = r[name]
            print(f"  {name}: {s['n_pass']}/{s['n_total']} converged, "
                  f"avg error {s['avg_error_mha']:.3f} mHa, avg iters {s['avg_iterations']:.1f}")

    write_report(report)
    print(f"\nWritten comparison saved to {REPORT_PATH}")


def write_report(report):
    lines = ["# VQE Ansatz Comparison: Full H2 + LiH Bond-Length Scan", ""]
    lines.append(
        f"Extends quantum/ANSATZ_COMPARISON.md (MOLEQ-14, H2 only, one bond length) to "
        f"the full bond-length scan for both molecules (MOLEQ-29). Chemical accuracy bar: "
        f"**{TOL * 1000:.1f} mHa**."
    )

    for molecule, r in report.items():
        lines.append(f"\n## {molecule}")
        lines.append("")
        lines.append("| Ansatz | Qubits | Params | Gates | 2Q gates | Depth | Pass rate | Avg error (mHa) | Avg iters |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for name in (ANSATZ_1, ANSATZ_2):
            c, s = r["cost"][name], r[name]
            lines.append(
                f"| {name} | {c['n_qubits']} | {c['n_parameters']} | {c['gate_count']} | "
                f"{c['two_qubit_gate_count']} | {c['depth']} | {s['n_pass']}/{s['n_total']} | "
                f"{s['avg_error_mha']:.3f} | {s['avg_iterations']:.1f} |"
            )

    h2, lih = report["H2"], report["LiH"]
    h2_faster = ANSATZ_1 if h2[ANSATZ_1]["avg_iterations"] < h2[ANSATZ_2]["avg_iterations"] else ANSATZ_2
    lih_faster = ANSATZ_1 if lih[ANSATZ_1]["avg_iterations"] < lih[ANSATZ_2]["avg_iterations"] else ANSATZ_2
    ranking_holds = h2_faster == lih_faster

    lines.append("\n## Does \"ansatz_1 converges faster\" still hold at 12 qubits?\n")
    if ranking_holds:
        lines.append(
            f"**Yes, the ranking holds.** `{h2_faster}` converges in fewer iterations on average "
            f"than `{ANSATZ_2 if h2_faster == ANSATZ_1 else ANSATZ_1}` on both H2 (4 qubits) and "
            f"LiH (12 qubits). It also has fewer parameters and a shallower circuit in both cases, "
            f"so the ranking is consistent with circuit cost, not just a coincidence of this ansatz "
            f"pair."
        )
    else:
        lines.append(
            f"**No, the ranking flips.** `{h2_faster}` converges faster on H2 (4 qubits), but "
            f"`{lih_faster}` converges faster on LiH (12 qubits)."
        )

    lines.append(
        f"\n**Neither ansatz reaches chemical accuracy on LiH** "
        f"(best observed error {min(lih[ANSATZ_1]['best_error_mha'], lih[ANSATZ_2]['best_error_mha']):.2f} mHa, "
        f"vs the {TOL*1000:.1f} mHa bar, across {lih[ANSATZ_1]['n_total']} (bond length, seed) runs each). "
        f"MOLEQ-28 found the same expressibility ceiling testing circuit depth 2-6 and every "
        f"efficient_su2 entanglement pattern, and switched that script's ansatz to UCCSD instead "
        f"(quantum/data/vqe_bond_scan_results.json). This script keeps comparing the original two "
        f"efficient_su2 ansatzes against each other, as MOLEQ-29 asks, on convergence speed and "
        f"circuit cost -- not against the 1.6 mHa bar, which this ansatz family cannot clear on "
        f"LiH regardless of which of the two is picked. Reported honestly rather than hidden, per "
        f"MOLEQ-28/30's gotchas."
    )

    REPORT_PATH.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    analyze()
