"""MOLEQ-28: run VQE over the full H2 + LiH bond-length scan, checked against exact (FCI) energies.

For every (molecule, bond length, seed) this runs run_vqe() with the existing
ansatz/optimizer and records final energy, error vs classical_references()'s
exact energy, and iteration count in quantum/data/vqe_bond_scan_results.json.

A point that misses chemical accuracy is FLAGGED in the results (converged =
false) rather than asserted away, so one bad point never hides the rest. The
script still exits non-zero when anything is flagged. Points are run from
largest bond length to smallest because near-dissociation is the likeliest to
fail. If LiH points are flagged, hand them to MOLEQ-30 (optimizer tuning);
do not loosen TOL.

Usage (from the repo root):
    python -m quantum.run_scan                      # everything
    python -m quantum.run_scan --molecules LiH      # one molecule
    python -m quantum.run_scan --resume             # skip points already in the results file
"""

import argparse
import json
import sys

from quantum.scan_config import (
    N_STARTS, OPTIMIZER, SCAN_RESULTS_PATH, SCAN_SEEDS, TOL, build_ansatzes, build_point,
    default_workers, scan_order,
)
from quantum.vqe import run_vqe

ANSATZ_NAME = "ansatz_1_su2_reps2"  # the existing pipeline ansatz: HF start + EfficientSU2(reps=2)


def _key(r):
    return (r["molecule"], round(r["bond_length_angstrom"], 6), r["seed"])


def _save(results):
    results["points"].sort(key=lambda r: (r["molecule"], r["bond_length_angstrom"], r["seed"]))
    SCAN_RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = SCAN_RESULTS_PATH.with_suffix(".tmp")
    with open(tmp, "w") as f:
        json.dump(results, f, indent=2)
    tmp.replace(SCAN_RESULTS_PATH)  # a crash mid-write can't corrupt the saved results


def run_scan(molecules, resume, n_workers):
    results = {"tolerance_ha": TOL, "optimizer": OPTIMIZER, "n_starts": N_STARTS,
               "ansatz": ANSATZ_NAME, "points": []}
    if resume and SCAN_RESULTS_PATH.exists():
        with open(SCAN_RESULTS_PATH) as f:
            results = json.load(f)
    done = {_key(r) for r in results["points"]}

    for molecule in molecules:
        for length in scan_order(molecule):
            todo = [s for s in SCAN_SEEDS if (molecule, round(length, 6), s) not in done]
            if not todo:
                continue
            print(f"\n{molecule} @ {length} A: building Hamiltonian + exact reference...", flush=True)
            point = build_point(molecule, length)
            ansatz = build_ansatzes(point["n_qubits"], point["n_electrons"])[ANSATZ_NAME]

            for seed in todo:
                e_elec, history = run_vqe(point["qubit_op"], ansatz, optimizer=OPTIMIZER,
                                          seed=seed, n_starts=N_STARTS, n_workers=n_workers)
                total = e_elec + point["e_nuc"]  # add the nuclear repulsion constant back
                error = abs(total - point["exact"])
                record = {
                    "molecule": molecule,
                    "bond_length_angstrom": length,
                    "n_qubits": point["n_qubits"],
                    "seed": seed,
                    "final_energy": total,
                    "exact_energy": point["exact"],
                    "error_ha": error,
                    "iterations": len(history),
                    "converged": bool(error < TOL),
                }
                results["points"].append(record)
                _save(results)  # saved after every point: a long LiH run can be resumed
                status = "ok" if record["converged"] else "FLAGGED (above chemical accuracy)"
                print(f"  seed {seed}: total {total:.8f}  exact {point['exact']:.8f}  "
                      f"error {error:.2e}  iters {len(history)}  {status}", flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--molecules", nargs="+", default=["H2", "LiH"], choices=["H2", "LiH"])
    parser.add_argument("--resume", action="store_true",
                        help="keep points already in the results file and only run missing ones")
    parser.add_argument("--workers", type=int, default=default_workers(),
                        help="processes to run VQE restarts in parallel (results don't depend on this)")
    args = parser.parse_args()

    results = run_scan(args.molecules, args.resume, args.workers)

    flagged = [r for r in results["points"] if not r["converged"]]
    print(f"\nResults saved to {SCAN_RESULTS_PATH}")
    print(f"{len(results['points'])} points, {len(flagged)} flagged above {TOL * 1000:.1f} mHa")
    for r in flagged:
        print(f"  FLAGGED: {r['molecule']} @ {r['bond_length_angstrom']} A, seed {r['seed']}: "
              f"error {r['error_ha'] * 1000:.3f} mHa  -> hand to MOLEQ-30")
    return 1 if flagged else 0


if __name__ == "__main__":
    sys.exit(main())