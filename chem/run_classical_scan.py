
"""Generate classical bond-length scan results for H2 and LiH."""

import json
from pathlib import Path

from chem.chemistry import (
    SCAN_LENGTHS,
    bond_length_scan,
    classical_references,
)

OUTPUT_FILE = (
    Path(__file__).resolve().parent
    / "data"
    / "classical_scan_results.json"
)


def run_classical_scan():
    """Calculate HF, CCSD(T), and FCI energies across bond lengths."""
    existing = {}
    if OUTPUT_FILE.exists():
        with OUTPUT_FILE.open("r", encoding="utf-8") as file:
            existing = json.load(file)

    results = existing

    for preset, lengths in SCAN_LENGTHS.items():
        # Preserve the foundation H2/LiH entries byte-for-byte by value.
        # Add or refresh only the new strong-correlation benchmark molecules.
        if preset in ("H2", "LiH") and preset in existing:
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
                "geometry_kind": (
                    "square" if preset == "H4"
                    else "linear_chain" if preset == "H6"
                    else "diatomic"
                ),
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


if __name__ == "__main__":
    run_classical_scan()

