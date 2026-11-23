
"""Generate classical bond-length scan results for H2 and LiH."""

import json
from pathlib import Path

from chem.chemistry import bond_length_scan, classical_references

# Bond lengths in Angstrom
SCAN_LENGTHS = {
    "H2": [0.4, 0.5, 0.6, 0.735, 0.9, 1.1, 1.4, 1.8],
    "LiH": [1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.3, 2.6],
}

OUTPUT_FILE = (
    Path(__file__).resolve().parent
    / "data"
    / "classical_scan_results.json"
)


def run_classical_scan():
    """Calculate HF, CCSD(T), and FCI energies across bond lengths."""
    results = {}

    for preset, lengths in SCAN_LENGTHS.items():
        results[preset] = []

        molecules = bond_length_scan(preset, lengths)

        for length, molecule in zip(lengths, molecules):
            print(f"Calculating {preset} at {length} Angstrom...", flush=True)

            hf, ccsdt, exact = classical_references(molecule)

            # Check energy ordering, allowing small numerical differences
            tolerance = 1e-6
            ordering_ok = (
                hf >= ccsdt - tolerance
                and ccsdt >= exact - tolerance
            )

            if not ordering_ok:
                print(f"WARNING: Unexpected energy ordering at {preset}, {length} A")

            results[preset].append({
                "bond_length_angstrom": length,
                "hf_energy_ha": hf,
                "ccsd_t_energy_ha": ccsdt,
                "exact_energy_ha": exact,
                "energy_ordering_ok": ordering_ok,
            })

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT_FILE.open("w", encoding="utf-8") as file:
        json.dump(results, file, indent=2)

    print(f"\nResults saved to: {OUTPUT_FILE}")
    return results


if __name__ == "__main__":
    run_classical_scan()

