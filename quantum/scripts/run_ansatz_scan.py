"""MOLEQ-29: extend the ansatz comparison (quantum/scripts/compare_ansatzes.py) to the full
H2 + LiH bond-length scan, and record each ansatz's circuit cost (qubit count,
gate count, depth) on both molecules.

Last week's two-ansatz comparison (MOLEQ-14) only ran on H2 at one bond
length. This re-runs both ansatzes -- ansatz_1_su2_reps2 and
ansatz_2_su2_linear_reps3, both hardware-efficient efficient_su2 circuits --
across the full scan for both molecules, with the same restart strategy
(16 starts, 3 seeds) used by compare_ansatzes.py, sped up with an analytic
gradient and parallel restarts so the full grid is practical to run.

Neither ansatz is expected to reach chemical accuracy on LiH: MOLEQ-28 found
(by testing circuit depth 2-6 and every efficient_su2 entanglement pattern)
that this family has an expressibility ceiling around 1-20 mHa, well short of
the 1.6 mHa bar, and switched to UCCSD instead. This script still records
that honestly per point rather than hiding it, since the question here is
which of these two particular ansatzes is cheaper/converges faster, not
whether either one is "good enough" to ship.

Usage (from the repo root):
    python -m quantum.scripts.run_ansatz_scan
    python -m quantum.scripts.run_ansatz_scan --molecules LiH
"""

import argparse
import json
import sys

from quantum.scan_config import (
    ANSATZ_1, ANSATZ_2, ANSATZ_SCAN_RESULTS_PATH, COMPARE_N_STARTS, COMPARE_SEEDS, TOL,
    build_ansatzes, build_point, circuit_cost, default_workers, scan_order,
)
from quantum.vqe import run_vqe


def _save(results):
    ANSATZ_SCAN_RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = ANSATZ_SCAN_RESULTS_PATH.with_suffix(".tmp")
    with open(tmp, "w") as f:
        json.dump(results, f, indent=2)
    tmp.replace(ANSATZ_SCAN_RESULTS_PATH)


def run_ansatz_scan(molecules, n_workers):
    results = {"tolerance_ha": TOL, "optimizer": "L-BFGS-B", "n_starts": COMPARE_N_STARTS,
               "seeds": COMPARE_SEEDS, "molecules": {}}

    for molecule in molecules:
        results["molecules"][molecule] = {"bond_lengths": {}, "circuit_cost": {}}
        cost_recorded = False

        for length in scan_order(molecule):
            print(f"\n{molecule} @ {length} A", flush=True)
            point = build_point(molecule, length)
            ansatzes = build_ansatzes(point["n_qubits"], point["n_electrons"])

            if not cost_recorded:
                for name, ansatz in ansatzes.items():
                    results["molecules"][molecule]["circuit_cost"][name] = circuit_cost(ansatz)
                cost_recorded = True

            point_results = {}
            for name, ansatz in ansatzes.items():
                runs = []
                for seed in COMPARE_SEEDS:
                    e_elec, history = run_vqe(
                        point["qubit_op"], ansatz, optimizer="L-BFGS-B", seed=seed,
                        n_starts=COMPARE_N_STARTS, n_workers=n_workers,
                        use_analytic_gradient=True,
                    )
                    total = e_elec + point["e_nuc"]
                    error = abs(total - point["exact"])
                    runs.append({
                        "seed": seed,
                        "final_energy": total,
                        "error_ha": error,
                        "iterations": len(history),
                        "converged": bool(error < TOL),
                    })
                point_results[name] = runs
                n_pass = sum(r["converged"] for r in runs)
                best_err = min(r["error_ha"] for r in runs) * 1000
                print(f"  {name}: {n_pass}/{len(runs)} converged, best error {best_err:.3f} mHa",
                      flush=True)

            results["molecules"][molecule]["bond_lengths"][str(length)] = point_results
            _save(results)

    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--molecules", nargs="+", default=["H2", "LiH"], choices=["H2", "LiH"])
    parser.add_argument("--workers", type=int, default=default_workers())
    args = parser.parse_args()

    run_ansatz_scan(args.molecules, args.workers)
    print(f"\nResults saved to {ANSATZ_SCAN_RESULTS_PATH}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
