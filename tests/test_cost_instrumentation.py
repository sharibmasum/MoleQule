import copy
import json
import math
from pathlib import Path

import pytest

from chem import cost_instrumentation as ci


@pytest.mark.parametrize(
    "n_orb, na, nb, expected",
    [
        (2, 1, 1, 4),        # H2 / STO-3G
        (6, 2, 2, 225),      # LiH / STO-3G
        (5, 1, 1, 25),       # LiH / STO-3G with 1 frozen core orbital
        (4, 0, 0, 1),
        (10, 5, 5, 63504),
        (3, 2, 1, 9),        # open shell
    ],
)
def test_n_determinants_formula(n_orb, na, nb, expected):
    assert ci.n_determinants(n_orb, na, nb) == expected
    assert expected == math.comb(n_orb, na) * math.comb(n_orb, nb)


@pytest.mark.parametrize("args", [(2, 3, 1), (2, 1, 3), (-1, 0, 0), (2.0, 1, 1)])
def test_n_determinants_rejects_bad_input(args):
    with pytest.raises(ValueError):
        ci.n_determinants(*args)


class _FakeMol:
    nelec = (2, 2)

    def nao_nr(self):
        return 6


def test_n_determinants_for_mol_with_frozen_core():
    assert ci.n_determinants_for_mol(_FakeMol())["n_det"] == 225
    frozen = ci.n_determinants_for_mol(_FakeMol(), n_frozen=1)
    assert (frozen["n_orb"], frozen["n_alpha"], frozen["n_det"]) == (5, 1, 25)


# --- profiling harness (no PySCF needed) ---------------------------------

def _setup_alloc(mb):
    import numpy as np

    def run():
        a = np.ones(mb * 2**20 // 8)  # touch every page
        return {"sum": float(a.sum())}

    return run


def _setup_fail():
    def run():
        raise ValueError("boom")
    return run


def test_profile_call_sees_allocation():
    small = ci.profile_call(_setup_alloc, (1,), repeats=2)
    big = ci.profile_call(_setup_alloc, (200,), repeats=2)
    assert len(big["wall_s_runs"]) == 2
    assert big["mem_delta_mb"] > 150          # ~200 MB array is visible
    assert big["mem_delta_mb"] > small["mem_delta_mb"] + 100
    assert big["result"]["sum"] == 200 * 2**20 // 8


def test_profile_call_surfaces_child_errors():
    with pytest.raises(RuntimeError, match="boom"):
        ci.profile_call(_setup_fail, repeats=1)


# --- merging into the saved report (KO-03; no PySCF needed) ---------------------

COSTS_FILE = Path(__file__).resolve().parents[1] / "chem" / "data" / "classical_costs.json"
NEW_MACHINE = {"platform": "test-box", "memory_method": "getrusage_maxrss", "threads": 1}


def test_geometries_cover_the_phase2_molecules():
    assert set(ci.GEOMETRIES) >= {"H2", "LiH", "H4", "H6", "N2"}
    assert all(r > 0 for r in ci.GEOMETRIES.values())


def test_n_det_projections_from_prd():
    # PRD §3 / §4.3: STO-3G, closed shell. H4 4 orb/2a2b, H6 6/3a3b, N2 10/7a7b.
    assert ci.n_determinants(4, 2, 2) == 36
    assert ci.n_determinants(6, 3, 3) == 400
    assert ci.n_determinants(10, 7, 7) == 14400

def test_merge_report_keeps_existing_entries_byte_for_byte():
    original_text = COSTS_FILE.read_text()
    existing = json.loads(original_text)
    # The merge path re-serializes the file, so it must round-trip exactly.
    assert json.dumps(existing, indent=2) + "\n" == original_text

    # "X2" is deliberately not a real molecule, so this passes whatever rows
    # (H2, LiH, H4, H6, N2, ...) the saved file holds at the time.
    before = copy.deepcopy(existing)
    merged = ci.merge_report(existing, NEW_MACHINE, {"X2": {"n_det": 36, "methods": {}}})

    assert existing == before                              # input not mutated
    for name in before["molecules"]:                       # every saved row untouched
        assert merged["molecules"][name] == before["molecules"][name]
    assert {"H2", "LiH"} <= set(merged["molecules"])       # the original baseline is still there
    assert merged["machine"] == before["machine"]
    assert merged["molecules"]["X2"]["machine"] == NEW_MACHINE
    assert merged["molecules"]["X2"]["n_det"] == 36




def test_merge_report_replaces_only_the_remeasured_molecule():
    existing = ci.merge_report(None, NEW_MACHINE, {"H4": {"n_det": 1}, "H6": {"n_det": 2}})
    newer = {**NEW_MACHINE, "platform": "other-box"}
    merged = ci.merge_report(existing, newer, {"H4": {"n_det": 36}})
    assert merged["molecules"]["H4"]["n_det"] == 36
    assert merged["molecules"]["H4"]["machine"]["platform"] == "other-box"
    assert merged["molecules"]["H6"] == existing["molecules"]["H6"]


def test_merge_report_without_existing_file_uses_original_schema():
    report = ci.merge_report(None, NEW_MACHINE, {"H4": {"n_det": 36}})
    assert report["machine"] == NEW_MACHINE
    assert "machine" not in report["molecules"]["H4"]
    assert report["description"] == ci.DEFAULT_DESCRIPTION
