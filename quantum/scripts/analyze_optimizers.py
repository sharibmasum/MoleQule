"""Generate quantum/OPTIMIZER_COMPARISON.md from optimizer_comparison_results.json.

Run from repo root:
    python -m quantum.scripts.analyze_optimizers
"""

import json
from pathlib import Path

RESULTS_PATH = Path(__file__).parent.parent / "data" / "optimizer_comparison_results.json"
REPORT_PATH = Path(__file__).parent.parent.parent / "docs" / "OPTIMIZER_COMPARISON.md"


def analyze():
    with open(RESULTS_PATH) as f:
        data = json.load(f)

    lines = [
        "# VQE Optimizer & Restart Strategy Comparison",
        "",
        "Comparison of `COBYLA` vs `L-BFGS-B` across H2 bond lengths and LiH "
        "(chemical accuracy bar: **1.6 mHa**).",
        "",
        "| Benchmark | Qubits | Optimizer | Pass Rate | Avg Error (mHa) | Max Error (mHa) | Avg Evals | Avg Time (s) |",
        "|---|---|---|---|---|---|---|---|",
    ]

    failures = []

    for label, info in data.items():
        for opt, runs in info["optimizers"].items():
            n_pass = sum(1 for r in runs if r["within_chem_acc"])
            avg_err = sum(r["error_mha"] for r in runs) / len(runs)
            max_err = max(r["error_mha"] for r in runs)
            avg_evals = sum(r["evals"] for r in runs) / len(runs)
            avg_time = sum(r["elapsed_s"] for r in runs) / len(runs)

            lines.append(
                f"| {label} | {info['n_qubits']} | {opt} | "
                f"{n_pass}/{len(runs)} | {avg_err:.3f} | {max_err:.3f} | "
                f"{avg_evals:.0f} | {avg_time:.1f} |"
            )

            if n_pass < len(runs):
                failures.append(f"- **{label} ({opt})**: {n_pass}/{len(runs)} seeds passed (max error: {max_err:.3f} mHa).")

    lines.append("")
    lines.append("## Points Failing Chemical Accuracy (1.6 mHa)")
    lines.append("")
    if failures:
        lines.extend(failures)
    else:
        lines.append("All tested points converged within 1.6 mHa.")

    lines.extend([
        "",
        "## Takeaways",
        "",
        "- **L-BFGS-B vs COBYLA:** Fill in after reviewing the table above — note that `L-BFGS-B` "
        "uses finite-difference gradients (more function evaluations per iteration, high precision on smooth noiseless landscapes), "
        "whereas `COBYLA` is derivative-free (fewer evaluations per step, can stall early in higher-dimensional parameter spaces like LiH).",
        "- **Restart Strategy Notes:** Document any bond length or LiH point that required more restarts (`n_starts`) "
        "or a different `narrow_every` ratio, and confirm `python -m quantum.scripts.run_pipeline` still passes all 20 H2 seeds.",
    ])

    REPORT_PATH.write_text("\n".join(lines) + "\n")
    print(f"Wrote {REPORT_PATH}")


if __name__ == "__main__":
    analyze()