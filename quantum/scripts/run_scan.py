"""MOLEQ-28/SN-01: run VQE over the H2, LiH, H4, and H6 bond-length scans,
checked against exact (FCI) energies.

Uses the UCCSD ansatz (quantum/qubit_mapping.py's build_uccsd_ansatz), not the
hardware-efficient efficient_su2 ansatz used elsewhere in quantum/. That ansatz
was tried first and does not work here: extensive tuning (circuit depth 2-6,
every efficient_su2 entanglement pattern, up to 16 restarts per point) could
not get LiH under the 1.6 mHa chemical-accuracy bar at more than one of five
scanned bond lengths. UCCSD is chemistry-motivated -- at zero amplitudes it IS
the Hartree-Fock state, and its excitation operators span the same
single/double-excitation space that makes classical CCSD(T) essentially exact
for both molecules here (chem/data/classical_scan_results.json). It reaches
chemical accuracy from the HF start with zero random restarts, so every point
in this scan runs once (deterministic), not 16 times.

For every (molecule, bond length) this runs run_vqe() with that ansatz and
records final energy, error vs classical_references()'s exact energy, and
iteration count in quantum/data/vqe_bond_scan_results.json.

A point that still misses chemical accuracy is FLAGGED in the results
(converged = false) rather than asserted away, so one bad point never hides
the rest. The script still exits non-zero when anything is flagged.

MOLEQ-56 (data for VZ-04): each point also saves "energy_trace_ha" -- the
optimizer's per-evaluation total energy (run_vqe()'s history, with the
nuclear-repulsion constant added back so it's directly comparable to
final_energy/exact_energy), with len(energy_trace_ha) == iterations. A
top-level "circuit_cost" dict records UCCSD's circuit_cost() once per
molecule (it doesn't depend on bond length, only on orbital/electron count).

Usage (from the repo root):
    python -m quantum.scripts.run_scan                       # H2, LiH, H4, H6
    python -m quantum.scripts.run_scan --molecules LiH       # one molecule
    python -m quantum.scripts.run_scan --molecules H4 H6    # strong-correlation points
    python -m quantum.scripts.run_scan --resume              # skip points already in the results file
"""

import argparse
import json
import sys

import numpy as np

from quantum.qubit_mapping import build_uccsd_ansatz
from quantum.scan_config import SCAN_RESULTS_PATH, TOL, build_point, circuit_cost, scan_order
from quantum.vqe import run_vqe

ANSATZ_NAME = "uccsd"
MAXITER = 1000


def _key(r):
    return (r["molecule"], round(r["bond_length_angstrom"], 6))


def _save(results):
    results["points"].sort(key=lambda r: (r["molecule"], r["bond_length_angstrom"]))
    SCAN_RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = SCAN_RESULTS_PATH.with_suffix(".tmp")
    with open(tmp, "w") as f:
        json.dump(results, f, indent=2)
    tmp.replace(SCAN_RESULTS_PATH)  # a crash mid-write can't corrupt the saved results


def run_scan(molecules, resume):
    results = {"tolerance_ha": TOL, "optimizer": "L-BFGS-B", "ansatz": ANSATZ_NAME,
               "gradient": "analytic (reverse-mode)", "points": [], "circuit_cost": {}}
    if SCAN_RESULTS_PATH.exists():
        with open(SCAN_RESULTS_PATH) as f:
            results = json.load(f)
        results.setdefault("circuit_cost", {})
    done = {_key(r) for r in results["points"]} if resume else set()

    for molecule in molecules:
        for length in scan_order(molecule):
            if (molecule, round(length, 6)) in done:
                continue
            print(f"\n{molecule} @ {length} A: building Hamiltonian + exact reference...", flush=True)
            point = build_point(molecule, length)
            ansatz = build_uccsd_ansatz(point["n_orbitals"], point["n_electrons"])
            x0 = np.zeros(ansatz.num_parameters)
            results["circuit_cost"][molecule] = circuit_cost(ansatz)  # bond-length-independent

            e_elec, history = run_vqe(point["qubit_op"], ansatz, optimizer="L-BFGS-B",
                                       maxiter=MAXITER, use_analytic_gradient=True, x0=x0)
            total = e_elec + point["e_nuc"]  # add the nuclear repulsion constant back
            error = abs(total - point["exact"])
            record = {
                "molecule": molecule,
                "bond_length_angstrom": length,
                "n_qubits": point["n_qubits"],
                "n_parameters": int(ansatz.num_parameters),
                "final_energy": total,
                "exact_energy": point["exact"],
                "error_ha": error,
                "iterations": len(history),
                "converged": bool(error < TOL),
                "energy_trace_ha": [float(e + point["e_nuc"]) for e in history],
            }

            if molecule in ("H4", "H6"):
                record["geometry_kind"] = point["geometry_kind"]
                record["ansatz"] = ANSATZ_NAME
            results["points"] = [r for r in results["points"] if _key(r) != _key(record)]
            results["points"].append(record)
            _save(results)  # saved after every point: a long LiH run can be resumed
            status = "ok" if record["converged"] else "FLAGGED (above chemical accuracy)"
            print(f"  total {total:.8f}  exact {point['exact']:.8f}  "
                  f"error {error:.2e}  iters {len(history)}  {status}", flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--molecules",
        nargs="+",
        default=["H2", "LiH", "H4", "H6"],
        choices=["H2", "LiH", "H4", "H6"],
    )
    parser.add_argument("--resume", action="store_true",
                        help="keep points already in the results file and only run missing ones")
    args = parser.parse_args()

    results = run_scan(args.molecules, args.resume)

    flagged = [r for r in results["points"] if not r["converged"]]
    print(f"\nResults saved to {SCAN_RESULTS_PATH}")
    print(f"{len(results['points'])} points, {len(flagged)} flagged above {TOL * 1000:.1f} mHa")
    for r in flagged:
        print(f"  FLAGGED: {r['molecule']} @ {r['bond_length_angstrom']} A: "
              f"error {r['error_ha'] * 1000:.3f} mHa")
    return 1 if flagged else 0


if __name__ == "__main__":
    sys.exit(main())
