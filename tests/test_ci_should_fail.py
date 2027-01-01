"""Throwaway: proves a red pytest run blocks merging (MOLEQ-37). Never merge."""


def test_ci_should_fail():
    assert False
