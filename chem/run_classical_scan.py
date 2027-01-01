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

    Saved rows are kept byte-for-byte and only the bond lengths missing from
    the file are computed (MOLEQ-58, NFR-01), unless the preset is named in
    `force_molecules`, which recomputes all of its rows. (MOLEQ-43: this used
    to recompute every non-H2/LiH preset on every run; CCSD(T) convergence at
    square H4 @ 2.5 A flipped between two such runs, silently changing an
    already-committed, gate-passing result.)
    """
    force_molecules = set(force_molecules or [])
    existing = {}
    if OUTPUT_FILE.exists():
        with OUTPUT_FILE.open("r", encoding="utf-8") as file:
            existing = json.load(file)

    results = existing

    for preset, lengths in SCAN_LENGTHS.items():
        saved = [] if preset in force_molecules else existing.get(preset, [])
        done = {round(row["bond_length_angstrom"], 6) for row in saved}
        lengths = [length for length in lengths if round(length, 6) not in done]
        if not lengths:
            continue

        results[preset] = list(saved)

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
        results[preset].sort(key=lambda row: row["bond_length_angstrom"])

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
             "compute only points missing from the saved file",
    )
    args = parser.parse_args()
    run_classical_scan(force_molecules=args.molecules)


if __name__ == "__main__":
    main()

