"""NFR-01 baseline: the saved H2/LiH scan results must not change (MOLEQ-63).

PRD NFR-01: no change may alter an existing H2/LiH scan result unless it is
itself a documented bug fix. Each protected row's values are hashed and compared
against the golden hashes below. New rows, new molecules and new metadata keys
are allowed; a changed, removed or duplicated H2/LiH row fails.

To make a documented exception (a real bug fix): replace that row's golden hash
with the one printed in the failure message, in the same PR as the fix, and give
the reason in a comment next to the hash and in the PR description.
"""

import copy
import hashlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CLASSICAL_PATH = ROOT / "chem" / "data" / "classical_scan_results.json"
VQE_PATH = ROOT / "quantum" / "data" / "vqe_bond_scan_results.json"

# Only these values are hashed, so a new metadata key (e.g. `ansatz`) is fine.
CLASSICAL_FIELDS = (
    "bond_length_angstrom", "hf_energy_ha", "ccsd_t_energy_ha", "exact_energy_ha",
    "energy_ordering_ok",
)
# energy_trace_ha is included: it is a saved result too, plotted by the
# convergence view (VZ-04), not metadata.
VQE_FIELDS = (
    "bond_length_angstrom", "n_qubits", "n_parameters", "final_energy", "exact_energy",
    "error_ha", "iterations", "converged", "energy_trace_ha",
)

CLASSICAL_BASELINE = {
    ("H2", 0.4): "33fe967aa6d8e9c5b7539dbe391e7443cfa450951636f2a7f454c09955cb30f7",
    ("H2", 0.5): "ba4c6e608355d543e5786fb898d4be464e862a38e72f2a9340abb3becaa3dcf9",
    ("H2", 0.6): "8dd9e37722cb85209179e4b8e8bf6cb51fa123ec19c42efd9087ef5d40be8e6b",
    ("H2", 0.735): "3675af09ce98d609a179de498185550c1b37d81b5e90615d520be83ceb0787bd",
    ("H2", 0.9): "677293a678781a2eb506275279efb23ca9cd67b512bca95b1ab9ac16dec8862b",
    ("H2", 1.1): "b79b604bc3c00958e59e61706711104a7da5e4c42ef3589944017ed1181d5fba",
    ("H2", 1.4): "2076083d2613291c5e1cfb8a5f00be92225a4b6d9c5dd00f84c127bf6ca2c34f",
    ("H2", 1.8): "9dd660af3a919fa69ae6cf8d4ceefc86c8309ee5d3f0d2a51e26e8c820c67376",
    ("LiH", 1.0): "fe2ee3a61941850859321c41e6d9a828fc2ac9752277df8f3d148756b17d3023",
    ("LiH", 1.2): "f5682351d44408be9d1f854dccf3716a47d058cadd93fb87a32d3d7b2da121ef",
    ("LiH", 1.4): "6568984a42f4c70b8e106ee89915f14bd1d3db3092fa07c28057ffa01f983e57",
    ("LiH", 1.6): "339513daf1f3511fc7238926bdff6329d97ad5d101ba252c4ef8f035c79a4c7e",
    ("LiH", 1.8): "1362263afd39d0bbe182ed2f13a36485e4458676b666a5ff3d31642a90974e7c",
    ("LiH", 2.0): "e5512e30a6880c2537959c743f23bff052a903ca2a56f0943e1529d454f45927",
    ("LiH", 2.3): "2dfcc6bfee17a5a76f4eaa2dc7e7acf92c7b12a85183781321b0a11fd4254a45",
    ("LiH", 2.6): "68d2b146e38b980060b4f2a54ed399bc56b06cfbfd9c1437a5b94c8e15aae581",
}

VQE_BASELINE = {
    ("H2", 0.4): "f832560d70a4bddebfe0a781a730d526dee43c98db5c9843abf824271dc47ca6",
    ("H2", 0.5): "06cdd855841524a03f3b62206e4ba8022a6a8160e426662f351831e97e23061f",
    ("H2", 0.6): "38fcdd98b9c9d61676df4026984f852b876095c064e1c0346360733fd6dde6be",
    ("H2", 0.735): "d3c790395e97f1179808855ac55e6882b72afdf96d057cd28156a9c87be949ac",
    ("H2", 0.9): "4c2910bda0877d9790cce2ff79eff8fb70ff86f1f932b1b660d4f43de1d19538",
    ("H2", 1.1): "d8b230b899c50a4de525b6765aad404350e4b1bae1af6d9b05b42c48c6debf3f",
    ("H2", 1.3): "3cc7e9bf739202b63a6ebdbe86bd5fc5f45f5e723fd9a36509929440cea7ba20",
    ("H2", 1.6): "cc507ba0e288b638a81bf99c7bb3ce26bb35bc52ced7c76f5e4005e63b617a5a",
    ("H2", 2.0): "f794a498a45eae164cd06b3a640861cd6d2ba879770dd16dff05100d7ff685e7",
    ("H2", 2.5): "a909dc2b65167bf6b13d3b05ee735423cb99544d00203457c4844c3fa1924cdc",
    ("LiH", 0.8): "468a41a0be947e7ffe591934db2089abc88b196ba8dc9d40e1220d62828a88c6",
    ("LiH", 1.0): "da8e1d10ad234f5041f919d5eb9c5b0eaedfdf89f581a2aecb02c7b497ee06a3",
    ("LiH", 1.2): "82c65fe6686d2a3283624835ecb3679be3f10d0cecbcc8e3bbebc453913008e0",
    ("LiH", 1.4): "501508ed8ab10f1eb638ffaffd9b58095303344e2c29203c67079fda82a8a561",
    ("LiH", 1.6): "18efe585845595574fcd651cb5436b4e3799e6715ee6cc2bfde54f16da34ca43",
    ("LiH", 1.8): "0ab43633b22525d7555b79c055fc7ccf5751aba92ab0df567d4c07e216f8da41",
    ("LiH", 2.2): "a7f59878ad424d35fff1e8dfaa68978a93de118b59ade2f686ff9d2cc42a87ad",
    ("LiH", 2.6): "d7b219ae83a41d7e46522512d917292b964befde8b4b557cee610c9c325d5793",
    ("LiH", 3.0): "62ef08db3b1788079d010d709771c8cc283ce27718b79e606d9dd7842e8aabcf",
}


def _row_hash(row, fields):
    values = [row.get(name, "<missing>") for name in fields]
    return hashlib.sha256(json.dumps(values).encode("utf-8")).hexdigest()


def _violations(rows, baseline, fields):
    """One line per baseline row that is changed, removed or duplicated in `rows`.

    rows: [(molecule, row), ...]. Rows that aren't in the baseline are ignored.
    """
    hashes = {}
    for molecule, row in rows:
        key = (molecule, round(row["bond_length_angstrom"], 6))
        hashes.setdefault(key, []).append(_row_hash(row, fields))

    problems = []
    for key, golden in baseline.items():
        name = f"{key[0]} @ {key[1]} A"
        found = hashes.get(key, [])
        if not found:
            problems.append(f"{name}: row removed")
        elif len(found) > 1:
            problems.append(f"{name}: {len(found)} rows saved for this point")
        elif found[0] != golden:
            problems.append(f"{name}: value changed (hash is now {found[0]})")
    return problems


def _classical_rows():
    data = json.loads(CLASSICAL_PATH.read_text(encoding="utf-8"))
    return [(molecule, row) for molecule, rows in data.items() for row in rows]


def _vqe_rows():
    data = json.loads(VQE_PATH.read_text(encoding="utf-8"))
    return [(row["molecule"], row) for row in data["points"]]


SCANS = [
    pytest.param(CLASSICAL_PATH, _classical_rows, CLASSICAL_BASELINE, CLASSICAL_FIELDS,
                 "exact_energy_ha", id="classical"),
    pytest.param(VQE_PATH, _vqe_rows, VQE_BASELINE, VQE_FIELDS, "final_energy", id="vqe"),
]


@pytest.mark.parametrize(("path", "load", "baseline", "fields", "energy"), SCANS)
def test_saved_h2_lih_rows_are_unchanged(path, load, baseline, fields, energy):
    problems = _violations(load(), baseline, fields)
    assert not problems, (
        f"PRD NFR-01: existing H2/LiH results in {path.relative_to(ROOT).as_posix()} changed:\n  "
        + "\n  ".join(problems)
        + "\nIf this was not intended, restore the saved rows. If it is a documented bug fix, "
          "update the golden hash in tests/test_nfr01_baseline.py in the same PR and say why "
          "next to it and in the PR description."
    )


# The check itself: it must catch a changed result and stay quiet about additions.
# These hash the rows as saved now, so a real data change fails only the test above.


def _current_hashes(rows, baseline, fields):
    keyed = {(m, round(row["bond_length_angstrom"], 6)): _row_hash(row, fields) for m, row in rows}
    return {key: keyed[key] for key in baseline if key in keyed}


@pytest.mark.parametrize(("path", "load", "baseline", "fields", "energy"), SCANS)
def test_check_catches_changed_removed_and_duplicated_rows(path, load, baseline, fields, energy):
    baseline = _current_hashes(load(), baseline, fields)
    assert baseline
    for index, (molecule, row) in enumerate(load()):
        key = (molecule, row["bond_length_angstrom"])
        if key not in baseline:
            continue
        name = f"{molecule} @ {key[1]} A"

        changed = copy.deepcopy(load())
        changed[index][1][energy] += 1e-10
        problems = _violations(changed, baseline, fields)
        assert len(problems) == 1 and problems[0].startswith(f"{name}: value changed")

        removed = load()
        del removed[index]
        assert _violations(removed, baseline, fields) == [f"{name}: row removed"]

        duplicated = load() + [(molecule, row)]
        assert _violations(duplicated, baseline, fields) == [f"{name}: 2 rows saved for this point"]


@pytest.mark.parametrize(("path", "load", "baseline", "fields", "energy"), SCANS)
def test_check_allows_new_rows_molecules_and_metadata(path, load, baseline, fields, energy):
    baseline = _current_hashes(load(), baseline, fields)
    rows = copy.deepcopy(load())
    new_length = {**rows[0][1], "bond_length_angstrom": 9.9}
    for _, row in rows:
        row["a_new_metadata_key"] = "anything"
    rows += [("H2", new_length), ("BeH2", new_length)]
    assert _violations(rows, baseline, fields) == []
