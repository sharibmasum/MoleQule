import math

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
