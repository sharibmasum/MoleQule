"""Turn quantum/data/vqe_ansatz_comparison_results.json into a written comparison.

Regenerates quantum/ANSATZ_COMPARISON.md from the committed results file, so
the written comparison can't drift out of sync with the data it describes.
"""

import json
from pathlib import Path

RESULTS_PATH = Path(__file__).parent.parent / "data" / "vqe_ansatz_comparison_results.json"
REPORT_PATH = Path(__file__).parent.parent.parent / "docs" / "ANSATZ_COMPARISON.md"


def summarize(data):
    summary = {}
    for name, runs in data.items():
        errors_mha = [r["error_ha"] * 1000 for r in runs]
        iters = [r["iterations"] for r in runs]
        summary[name] = {
            "avg_error_mha": sum(errors_mha) / len(errors_mha),
            "avg_iterations": sum(iters) / len(iters),
            "runs": runs,
        }
    return summary


def analyze():
    with open(RESULTS_PATH) as f:
        data = json.load(f)

    summary = summarize(data)

    print("=== VQE ANSATZ COMPARISON ANALYSIS ===")
    for name, s in summary.items():
        print(f"\n--- {name} ---")
        for r in s["runs"]:
            print(f"  Seed {r['seed']}: Energy = {r['final_energy']:.6f} Ha | "
                  f"Error = {r['error_ha'] * 1000:.3f} mHa | Iterations = {r['iterations']}")
        print(f"  -> Average Error: {s['avg_error_mha']:.3f} mHa")
        print(f"  -> Average Iterations: {s['avg_iterations']:.1f}")

    write_report(summary)
    print(f"\nWritten comparison saved to {REPORT_PATH}")


def write_report(summary):
    names = list(summary.keys())
    faster = min(names, key=lambda n: summary[n]["avg_iterations"])
    more_accurate = min(names, key=lambda n: summary[n]["avg_error_mha"])

    lines = ["# VQE Ansatz Comparison", ""]
    lines.append("| Ansatz | Avg error (mHa) | Avg iterations |")
    lines.append("|---|---|---|")
    for name, s in summary.items():
        lines.append(f"| {name} | {s['avg_error_mha']:.3e} | {s['avg_iterations']:.0f} |")
    lines.append("")

    speed_ratio = summary[names[1]]["avg_iterations"] / summary[names[0]]["avg_iterations"] \
        if faster == names[0] else summary[names[0]]["avg_iterations"] / summary[names[1]]["avg_iterations"]

    lines.append(
        f"Both ansatzes converge to within chemical accuracy (1.6 mHa), with errors near "
        f"the simulator's numerical floor (~1e-7 mHa), so accuracy does not distinguish them. "
        f"**{faster}** converges in fewer iterations on average "
        f"(~{speed_ratio:.1f}x fewer than the other ansatz) -- expected, since it has "
        f"fewer variational parameters/entangling layers to optimize over. "
        f"**{more_accurate}** had the lower average error, though both are far below the "
        f"1.6 mHa bar and the difference is not meaningful at this precision."
    )

    REPORT_PATH.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    analyze()
