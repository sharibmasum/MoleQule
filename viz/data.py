"""Data layer for the viz/ dashboard (VZ-01, PRD FR-39, section 9.3).

Reads the JSON files the scan scripts already write -- nothing is recomputed
and no new schema is introduced. Molecules and ansatzes are discovered from
the files themselves, so adding a molecule's rows to the existing JSON (e.g.
H4/H6 from KO-01/SN-01) makes it show up in the dashboard with no code change.

Pure Python (no Streamlit import) so it can be unit-tested and reused by the
offline demo bundle / static figure export (VZ-06).
"""

import json
from dataclasses import dataclass, field
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
CLASSICAL_SCAN_PATH = REPO_ROOT / "chem" / "data" / "classical_scan_results.json"
VQE_BOND_SCAN_PATH = REPO_ROOT / "quantum" / "data" / "vqe_bond_scan_results.json"
ANSATZ_SCAN_PATH = REPO_ROOT / "quantum" / "data" / "vqe_ansatz_scan_results.json"
COMPARISON_REPORT_PATH = REPO_ROOT / "quantum" / "data" / "comparison_report.json"
ADAPT_VQE_SCAN_PATH = REPO_ROOT / "quantum" / "data" / "adapt_vqe_scan_results.json"

DECIMALS = 6  # bond lengths are matched across files after rounding to this


@dataclass
class ScanData:
    """Raw contents of scan and comparison files, exactly as saved."""
    classical: dict = field(default_factory=dict)   # {molecule: [row, ...]}
    vqe_bond_scan: dict = field(default_factory=dict)
    ansatz_scan: dict = field(default_factory=dict)
    comparison_report: dict = field(default_factory=dict)
    adapt_vqe_scan: dict = field(default_factory=dict)
    sources: dict = field(default_factory=dict)     # {name: path or None if missing}


def _read_json(path):
    path = Path(path)
    if not path.exists():
        return None
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def load_scan_data(classical_path=CLASSICAL_SCAN_PATH,
                   vqe_bond_scan_path=VQE_BOND_SCAN_PATH,
                   ansatz_scan_path=ANSATZ_SCAN_PATH,
                   comparison_report_path=COMPARISON_REPORT_PATH,
                   adapt_vqe_scan_path=ADAPT_VQE_SCAN_PATH):
    """Load all scan outputs. Missing files load as empty instead of crashing."""
    raw = {
        "classical": _read_json(classical_path),
        "vqe_bond_scan": _read_json(vqe_bond_scan_path),
        "ansatz_scan": _read_json(ansatz_scan_path),
        "comparison_report": _read_json(comparison_report_path),
        "adapt_vqe_scan": _read_json(adapt_vqe_scan_path),
    }
    paths = {"classical": classical_path, "vqe_bond_scan": vqe_bond_scan_path,
             "ansatz_scan": ansatz_scan_path, "comparison_report": comparison_report_path,
             "adapt_vqe_scan": adapt_vqe_scan_path}
    return ScanData(
        classical=raw["classical"] or {},
        vqe_bond_scan=raw["vqe_bond_scan"] or {},
        ansatz_scan=raw["ansatz_scan"] or {},
        comparison_report=raw["comparison_report"] or {},
        adapt_vqe_scan=raw["adapt_vqe_scan"] or {},
        sources={k: (Path(p) if raw[k] is not None else None) for k, p in paths.items()},
    )


def _key(bond_length):
    return round(float(bond_length), DECIMALS)


def list_molecules(data):
    """Every molecule present in any scan file, in first-seen order. Never hardcoded."""
    seen = []
    candidates = list(data.classical)
    candidates += [p.get("molecule") for p in data.vqe_bond_scan.get("points", [])]
    candidates += list(data.ansatz_scan.get("molecules", {}))
    candidates += [p.get("molecule") for p in data.comparison_report.get("points", [])]
    candidates += [row.get("molecule") for row in data.comparison_report.get("summary", [])]
    for mol in candidates:
        if mol and mol not in seen:
            seen.append(mol)
    return seen


def list_ansatzes(data, molecule):
    """Ansatz names that have VQE results for `molecule`, read from the files."""
    names = []
    for row in data.vqe_bond_scan.get("points", []):
        if row.get("molecule") != molecule:
            continue
        name = row.get("ansatz") or data.vqe_bond_scan.get("ansatz", "vqe_bond_scan")
        if name not in names:
            names.append(name)
    mol = data.ansatz_scan.get("molecules", {}).get(molecule, {})
    for runs_by_ansatz in mol.get("bond_lengths", {}).values():
        for name in runs_by_ansatz:
            if name not in names:
                names.append(name)
    for row in data.comparison_report.get("points", []):
        name = row.get("ansatz")
        if row.get("molecule") == molecule and name and name not in names:
            names.append(name)
    return names


def tolerance_ha(data, ansatz=None):
    """Chemical-accuracy tolerance the VQE runs were judged against, as saved."""
    if ansatz is not None and ansatz in list_ansatz_scan_names(data):
        return data.ansatz_scan.get("tolerance_ha")
    return data.vqe_bond_scan.get("tolerance_ha", data.ansatz_scan.get("tolerance_ha"))


def list_ansatz_scan_names(data):
    names = set()
    for mol in data.ansatz_scan.get("molecules", {}).values():
        for runs_by_ansatz in mol.get("bond_lengths", {}).values():
            names.update(runs_by_ansatz)
    return names


def scan_points(data, molecule, ansatz=None):
    """Join the classical and VQE rows for one molecule by bond length.

    Returns a list sorted by bond length of:
        {"bond_length_angstrom": float,
         "classical": <classical row as saved> or None,
         "vqe_runs": [<VQE run row(s) as saved>]}   # several seeds for ansatz-scan ansatzes
    Rows are passed through unchanged (including converged: false) -- views decide
    how to show them; nothing is dropped here (PRD NFR-02).
    """
    points = {}

    def point(bl):
        k = _key(bl)
        return points.setdefault(k, {"bond_length_angstrom": k, "classical": None, "vqe_runs": []})

    for row in data.classical.get(molecule, []):
        point(row["bond_length_angstrom"])["classical"] = row

    for row in data.vqe_bond_scan.get("points", []):
        if row.get("molecule") != molecule:
            continue
        row_ansatz = row.get("ansatz") or data.vqe_bond_scan.get("ansatz", "vqe_bond_scan")
        if ansatz is None or row_ansatz == ansatz:
            point(row["bond_length_angstrom"])["vqe_runs"].append(row)

    if ansatz is not None:
        mol = data.ansatz_scan.get("molecules", {}).get(molecule, {})
        for bl, runs_by_ansatz in mol.get("bond_lengths", {}).items():
            for run in runs_by_ansatz.get(ansatz, []):
                point(bl)["vqe_runs"].append(run)

    return [points[k] for k in sorted(points)]


def circuit_cost(data, molecule, ansatz):
    """Saved circuit_cost() figures for (molecule, ansatz), or None if not recorded.

    Checked against the ansatz-scan file first (efficient_su2 variants), then
    the main bond scan's own top-level circuit_cost (MOLEQ-56: UCCSD, one entry
    per molecule -- it doesn't depend on bond length).
    """
    mol = data.ansatz_scan.get("molecules", {}).get(molecule, {})
    cost = mol.get("circuit_cost", {}).get(ansatz)
    if cost is not None:
        return cost
    if ansatz == data.vqe_bond_scan.get("ansatz"):
        return data.vqe_bond_scan.get("circuit_cost", {}).get(molecule)
    return None


def convergence_points(data, molecule):
    """Bond lengths with a saved optimizer run (UCCSD and/or ADAPT-VQE) for `molecule`."""
    lengths = {
        _key(row["bond_length_angstrom"])
        for source in (data.vqe_bond_scan, data.adapt_vqe_scan)
        for row in source.get("points", [])
        if row.get("molecule") == molecule
    }
    return sorted(lengths)


def convergence_runs(data, molecule, bond_length):
    """Every saved optimizer run at exactly (molecule, bond_length): UCCSD from the
    main bond scan and, if it was re-run there, ADAPT-VQE -- for VZ-04's
    side-by-side convergence/circuit-cost view (PRD FR-42). Rows are returned
    unchanged (an H2/LiH row's "ansatz" is implicit in vqe_bond_scan's own
    top-level "ansatz" field, same as list_ansatzes()/scan_points() resolve it;
    H4/H6 and every ADAPT-VQE row carry "ansatz" directly).
    """
    target = _key(bond_length)
    runs = []
    for source in (data.vqe_bond_scan, data.adapt_vqe_scan):
        for row in source.get("points", []):
            if row.get("molecule") == molecule and _key(row["bond_length_angstrom"]) == target:
                runs.append(row)
    return runs
