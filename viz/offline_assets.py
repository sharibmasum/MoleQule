"""Precomputed display data for the offline CTS demo (VZ-06, PRD FR-44, NFR-08).

The 3D molecule & circuit view (VZ-05) is the one view that otherwise computes
live: it builds each geometry with PySCF and draws each ansatz circuit with
Qiskit. This module saves exactly what that view would compute, using the
view's own helpers, so the dashboard can run with PySCF/Qiskit unavailable.
Nothing here is a new result: geometries, circuit drawings and circuit_cost()
figures are the same objects the live view produces.

Regenerate whenever a molecule, bond length or ansatz is added to the scan JSON
(tests/test_viz_offline.py fails until you do):

    python -m viz.offline_assets

Reading (load_assets/saved_geometry/saved_circuit) is pure Python and never
imports PySCF or Qiskit.
"""

import base64
import json
from functools import lru_cache
from pathlib import Path

ASSETS_PATH = Path(__file__).resolve().parent / "assets" / "molecule_circuit.json"
DECIMALS = 6  # same bond-length rounding as viz/data.py


def _key(bond_length):
    return f"{round(float(bond_length), DECIMALS):.{DECIMALS}f}"


@lru_cache(maxsize=4)
def _read(path_str, mtime):
    with open(path_str, encoding="utf-8") as f:
        return json.load(f)


def load_assets(path=ASSETS_PATH):
    """The saved assets, or {} if the file hasn't been generated."""
    path = Path(path)
    if not path.exists():
        return {}
    return _read(str(path), path.stat().st_mtime)


def saved_geometry(molecule, bond_length, path=ASSETS_PATH):
    """Saved {"symbols", "coords", "n_orbitals", "n_electrons"} (or {"error": ...}), else None."""
    return load_assets(path).get("geometry", {}).get(molecule, {}).get(_key(bond_length))


def saved_circuit(molecule, ansatz, path=ASSETS_PATH):
    """(found, entry). entry is {"png": bytes, "cost": dict, "total_instructions": int|None},
    or None when the live view would have no circuit builder for this ansatz."""
    by_ansatz = load_assets(path).get("circuits", {}).get(molecule, {})
    if ansatz not in by_ansatz:
        return False, None
    entry = by_ansatz[ansatz]
    if entry is None:
        return True, None
    return True, {"png": base64.b64decode(entry["png_base64"]), "cost": entry["cost"],
                  "total_instructions": entry["total_instructions"]}


def required_entries(data):
    """Every (molecule, bond length) geometry and (molecule, ansatz) circuit the dashboard can show.

    Mirrors viz/app.py + molecule_circuit.render: the ansatz selector lists
    list_ansatzes(), and the view's slider runs over scan_points() for the
    selected ansatz (or for no ansatz when a molecule has no VQE results)."""
    from viz.data import list_ansatzes, list_molecules, scan_points

    geometries, circuits = set(), set()
    for molecule in list_molecules(data):
        ansatzes = list_ansatzes(data, molecule)
        for ansatz in ansatzes or [None]:
            for p in scan_points(data, molecule, ansatz):
                geometries.add((molecule, _key(p["bond_length_angstrom"])))
            if ansatz is not None:
                circuits.add((molecule, ansatz))
    return sorted(geometries), sorted(circuits)


def missing_entries(data, path=ASSETS_PATH):
    """What the saved assets lack for the current scan data (empty lists = up to date)."""
    assets = load_assets(path)
    geometries, circuits = required_entries(data)
    missing_geo = [(m, b) for m, b in geometries if b not in assets.get("geometry", {}).get(m, {})]
    missing_circ = [(m, a) for m, a in circuits if a not in assets.get("circuits", {}).get(m, {})]
    return missing_geo, missing_circ


# --- generation (needs PySCF + Qiskit; run once, before the demo) -------------------------

def build_assets(data):
    import matplotlib

    matplotlib.use("Agg")
    from viz.views.molecule_circuit import _draw_circuit, geometry

    geometries, circuits = required_entries(data)
    out = {"generated_by": "python -m viz.offline_assets", "geometry": {}, "circuits": {}}
    sizes = {}
    for molecule, key in geometries:
        try:
            symbols, coords, n_orbitals, n_electrons = geometry(molecule, float(key))
            entry = {"symbols": list(symbols), "coords": [[float(v) for v in row] for row in coords],
                     "n_orbitals": int(n_orbitals), "n_electrons": int(n_electrons)}
            sizes[molecule] = (int(n_orbitals), int(n_electrons))
        except (ValueError, KeyError) as exc:  # same exceptions the live view reports
            entry = {"error": str(exc)}
        out["geometry"].setdefault(molecule, {})[key] = entry

    for molecule, ansatz in circuits:
        if molecule not in sizes:
            out["circuits"].setdefault(molecule, {})[ansatz] = None
            continue
        n_orbitals, n_electrons = sizes[molecule]
        print(f"  drawing {molecule} {ansatz} ...", flush=True)
        png, cost, total = _draw_circuit(ansatz, n_orbitals, n_electrons)
        out["circuits"].setdefault(molecule, {})[ansatz] = None if png is None else {
            "png_base64": base64.b64encode(png).decode("ascii"),
            "cost": {k: v for k, v in cost.items()},
            "total_instructions": total,
        }
    return out


def main():
    from viz.data import load_scan_data

    data = load_scan_data()
    assets = build_assets(data)
    ASSETS_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = ASSETS_PATH.with_suffix(".tmp")
    tmp.write_text(json.dumps(assets, indent=1, sort_keys=True), encoding="utf-8")
    tmp.replace(ASSETS_PATH)
    n_geo = sum(len(v) for v in assets["geometry"].values())
    n_circ = sum(len(v) for v in assets["circuits"].values())
    print(f"Saved {n_geo} geometries and {n_circ} circuits to {ASSETS_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
