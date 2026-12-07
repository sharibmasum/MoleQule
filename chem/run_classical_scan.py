"""Generate classical bond-length scan results for every molecule in SCAN_LENGTHS.

Usage (from the repo root):
    python -m chem.run_classical_scan                  # compute whatever is missing
    python -m chem.run_classical_scan --molecules N2    # force-recompute N2 only
"""

import argparse
import json
from pathlib import Path

from chem.chemistry import (
    GEOMETRY_KINDS,
    SCAN_LENGTHS,
    bond_length_scan,
    classical_references,
)

OUTPUT_FILE = (
    Path(__file__).resolve().parent
    / "data"
    / "classical_scan_results.json"
)


def run_classical_scan(force_molecules=None):
    """Calculate HF, CCSD(T), and FCI energies across bond lengths.

    A preset already present in the saved file is kept byte-for-byte unless
    it's named in `force_molecules` (MOLEQ-43: this used to recompute every
    non-H2/LiH preset on every run, with no way to ask for just one; CCSD(T)
    convergence at square H4 @ 2.5 A flipped between two such runs, silently
    changing an already-committed, gate-passing result).
    """
    force_molecules = set(force_molecules or [])
    existing = {}
    if OUTPUT_FILE.exists():
        with OUTPUT_FILE.open("r", encoding="utf-8") as file:
            existing = json.load(file)

    results = existing

    for preset, lengths in SCAN_LENGTHS.items():
        if preset in existing and preset not in force_molecules:
            continue

        results[preset] = []

        molecules = bond_length_scan(preset, lengths)

        for length, molecule in zip(lengths, molecules):
            print(f"Calculating {preset} at {length} Angstrom...", flush=True)

            hf, ccsdt, exact = classical_references(molecule)

            # Check energy ordering, allowing small numerical differences
            tolerance = 1e-6
            ordering_ok = (
                ccsdt is not None
                and hf >= ccsdt - tolerance
                and ccsdt >= exact - tolerance
            )

            if not ordering_ok:
                print(f"WARNING: Unexpected energy ordering at {preset}, {length} A")

            results[preset].append({
                "molecule": preset,
                "geometry_kind": GEOMETRY_KINDS.get(preset, "diatomic"),
                "bond_length_angstrom": length,
                "hf_energy_ha": hf,
                "ccsd_t_energy_ha": ccsdt,
                "exact_energy_ha": exact,
                "ccsd_t_converged": ccsdt is not None,
                "energy_ordering_ok": ordering_ok,
            })

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT_FILE.open("w", encoding="utf-8") as file:
        json.dump(results, file, indent=2)

    print(f"\nResults saved to: {OUTPUT_FILE}")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--molecules", nargs="+", choices=list(SCAN_LENGTHS),
        help="force-recompute these presets even if already saved; omit to "
             "compute only presets missing from the saved file",
    )
    args = parser.parse_args()
    run_classical_scan(force_molecules=args.molecules)


if __name__ == "__main__":
    main()

