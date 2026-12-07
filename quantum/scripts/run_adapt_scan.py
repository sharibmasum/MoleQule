"""MOLEQ-46/AA-02: re-run the UCCSD-flagged H4/H6 scan points under ADAPT-VQE.

Reads quantum/data/vqe_bond_scan_results.json, takes every H4/H6 point UCCSD
flagged (converged = false), and re-runs only those under ADAPT-VQE
(quantum/adapt_vqe.py). Results go to quantum/data/adapt_vqe_scan_results.json,
each row tagged `ansatz: "adapt_vqe"` (PRD §9.1) next to the UCCSD error for the
same point; the UCCSD scan file is never modified (NFR-01). A point that misses
1.6 mHa stays in the file with `converged: false` -- flagged, not dropped.

Usage (from the repo root):
    python -m quantum.scripts.run_adapt_scan                  # all flagged H4/H6 points
    python -m quantum.scripts.run_adapt_scan --molecules H6   # one molecule
    python -m quantum.scripts.run_adapt_scan --resume         # skip points already saved
"""

import argparse
import json
import sys
import time

from quantum.adapt_vqe import run_adapt_vqe
from quantum.scan_config import DATA_DIR, SCAN_RESULTS_PATH, TOL, build_point

ADAPT_RESULTS_PATH = DATA_DIR / "adapt_vqe_scan_results.json"
ANSATZ_NAME = "adapt_vqe"
GRAD_TOL = 1e-4        # stop when the pool gradient norm (Ha) falls below this
MAX_OPERATORS = 120    # iteration cap (H6's pool has 117 operators)


def _key(r):
    return (r["molecule"], round(r["bond_length_angstrom"], 6))


def _save(results):
    results["points"].sort(key=lambda r: (r["molecule"], r["bond_length_angstrom"]))
    ADAPT_RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = ADAPT_RESULTS_PATH.with_suffix(".tmp")
    with open(tmp, "w") as f:
        json.dump(results, f, indent=2)
    tmp.replace(ADAPT_RESULTS_PATH)


def flagged_uccsd_points(molecules):
    with open(SCAN_RESULTS_PATH) as f:
        scan = json.load(f)
    pts = [r for r in scan["points"]
           if r["molecule"] in molecules and r.get("ansatz") == "uccsd" and not r["converged"]]
    return sorted(pts, key=lambda r: (r["molecule"], -r["bond_length_angstrom"]))


def run_adapt_scan(molecules, resume):
    results = {"tolerance_ha": TOL, "ansatz": ANSATZ_NAME, "optimizer": "L-BFGS-B",
               "gradient": "analytic (adjoint)", "grad_tol": GRAD_TOL,
               "max_operators": MAX_OPERATORS, "deterministic": True, "points": []}
    if ADAPT_RESULTS_PATH.exists():
        with open(ADAPT_RESULTS_PATH) as f:
            results = json.load(f)
    done = {_key(r) for r in results["points"]} if resume else set()

    for uccsd in flagged_uccsd_points(molecules):
        if _key(uccsd) in done:
            continue
        mol, length = uccsd["molecule"], uccsd["bond_length_angstrom"]
        print(f"\n{mol} @ {length} A: ADAPT-VQE (UCCSD error was {uccsd['error_ha'] * 1000:.3f} mHa)...",
              flush=True)
        point = build_point(mol, length)
        t0 = time.time()
        r = run_adapt_vqe(point["qubit_op"], point["n_orbitals"], point["n_electrons"],
                          grad_tol=GRAD_TOL, max_operators=MAX_OPERATORS)
        total = r["energy"] + point["e_nuc"]
        error = abs(total - point["exact"])
        record = {
            "molecule": mol,
            "geometry_kind": point["geometry_kind"],
            "bond_length_angstrom": length,
            "ansatz": ANSATZ_NAME,
            "n_qubits": point["n_qubits"],
            "n_operators": r["n_operators"],
            "pool_size": r["pool_size"],
            "final_energy": total,
            "exact_energy": point["exact"],
            "error_ha": error,
            "iterations": r["n_evaluations"],
            "grad_norm": r["grad_norm"],
            "stop_reason": r["stop_reason"],
            "uccsd_error_ha": uccsd["error_ha"],
            "converged": bool(error < TOL),
            "energy_trace_ha": [h + point["e_nuc"] for h in r["history"]],  # MOLEQ-56: same field name as run_scan.py, for VZ-04
            "seconds": round(time.time() - t0, 1),
        }
        results["points"] = [p for p in results["points"] if _key(p) != _key(record)]
        results["points"].append(record)
        _save(results)
        status = "ok" if record["converged"] else "FLAGGED (above chemical accuracy)"
        print(f"  error {error * 1000:.3f} mHa  ops {r['n_operators']}  stop {r['stop_reason']}  "
              f"{record['seconds']}s  {status}", flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--molecules", nargs="+", default=["H4", "H6"], choices=["H4", "H6"])
    parser.add_argument("--resume", action="store_true",
                        help="keep points already in the results file and only run missing ones")
    args = parser.parse_args()
    results = run_adapt_scan(args.molecules, args.resume)
    flagged = [r for r in results["points"] if not r["converged"]]
    print(f"\nResults saved to {ADAPT_RESULTS_PATH}")
    print(f"{len(results['points'])} points, {len(flagged)} flagged above {TOL * 1000:.1f} mHa")
    return 1 if flagged else 0


if __name__ == "__main__":
    sys.exit(main())
