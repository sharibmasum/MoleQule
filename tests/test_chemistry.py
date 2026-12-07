"""Tests for chem/chemistry.py (MOLEQ: replace manual __main__ checks with pytest).

Covers build_molecule, build_hamiltonian, classical_references and
hf_energy_from_integrals for H2 and LiH (STO-3G). Absorbs the checks that
used to live in chem/validate_hamiltonian.py and chemistry.py's __main__ block.

Reference energies are STO-3G values in Hartree at the default bond lengths
(H2 0.735 A, LiH 1.6 A), computed with PySCF 2.15. The H2 FCI value agrees with
the -1.1373 Ha check in tests/test_ansatz_builders.py (formerly
quantum/scripts/check_h2_hamiltonian.py).
"""

import math

import numpy as np
import pytest
from pyscf import fci

from chem import cost_instrumentation as ci
from chem.chemistry import (
    GEOMETRY_KINDS,
    DEFAULT_BOND_LENGTHS,
    SCAN_LENGTHS,
    bond_length_scan,
    build_hamiltonian,
    build_molecule,
    classical_references,
    hf_energy_from_integrals,
)

ENERGY_TOL = 1e-6  # Ha; far tighter than chemical accuracy (1.6e-3 Ha)

REFERENCE = {
    #        HF             CCSD(T)        FCI
    "H2":  (-1.11699900, -1.13730604, -1.13730604),
    "LiH": (-7.86186477, -7.88232226, -7.88232438),
}

# preset -> (n_electrons, n_spatial_orbitals in STO-3G)
SIZES = {
    "H2": (2, 2),
    "LiH": (4, 6),
    "H4": (4, 4),
    "H6": (6, 6),
}

MOLECULES = list(REFERENCE)


# --- shared, expensive-ish results computed once per molecule ----------------

@pytest.fixture(scope="module", params=MOLECULES)
def preset(request):
    return request.param


@pytest.fixture(scope="module")
def molecule(preset):
    return build_molecule(preset)


@pytest.fixture(scope="module")
def references(molecule):
    return classical_references(molecule)


@pytest.fixture(scope="module")
def hamiltonian(molecule):
    return build_hamiltonian(molecule)


# --- build_molecule ------------------------------------------------------------

def _bond_length_angstrom(mol):
    coords = mol.atom_coords(unit="Angstrom")
    return float(np.linalg.norm(coords[1] - coords[0]))


def test_build_molecule_preset_defaults(preset, molecule):
    n_electrons, n_orbitals = SIZES[preset]
    assert molecule.nelectron == n_electrons
    assert molecule.nao_nr() == n_orbitals
    assert molecule.spin == 0 and molecule.charge == 0
    assert _bond_length_angstrom(molecule) == pytest.approx(DEFAULT_BOND_LENGTHS[preset], abs=1e-8)


@pytest.mark.parametrize("preset_name", MOLECULES)
def test_build_molecule_custom_bond_length(preset_name):
    mol = build_molecule(preset_name, bond_length=1.25)
    assert _bond_length_angstrom(mol) == pytest.approx(1.25, abs=1e-8)


@pytest.mark.parametrize("bad", [0, -0.5, math.inf, math.nan])
def test_build_molecule_rejects_bad_bond_length(bad):
    with pytest.raises(ValueError):
        build_molecule("H2", bond_length=bad)


def test_build_molecule_custom_geometry():
    mol = build_molecule("H 0 0 0; H 0 0 0.735")
    assert mol.nelectron == 2
    assert _bond_length_angstrom(mol) == pytest.approx(0.735, abs=1e-8)


def test_build_molecule_bond_length_only_for_presets():
    with pytest.raises(ValueError):
        build_molecule("H 0 0 0; H 0 0 0.735", bond_length=1.0)


def test_bond_length_scan():
    lengths = [0.5, 0.735, 1.4]
    mols = bond_length_scan("H2", lengths)
    assert [round(_bond_length_angstrom(m), 8) for m in mols] == lengths
    with pytest.raises(ValueError):
        bond_length_scan("He2", [1.0])


@pytest.mark.parametrize(
    ("preset_name", "length", "n_electrons", "n_orbitals"),
    [
        ("H4", 1.5, 4, 4),
        ("H6", 1.5, 6, 6),
    ],
)
def test_build_strong_correlation_presets(preset_name, length, n_electrons, n_orbitals):
    mol = build_molecule(preset_name, bond_length=length)
    assert mol.nelectron == n_electrons
    assert mol.nao_nr() == n_orbitals
    assert mol.spin == 0 and mol.charge == 0
    assert _bond_length_angstrom(mol) == pytest.approx(length, abs=1e-8)


def test_h4_square_geometry():
    side = 1.5
    mol = build_molecule("H4", bond_length=side)
    coords = mol.atom_coords(unit="Angstrom")
    assert coords.shape == (4, 3)
    edges = [np.linalg.norm(coords[(i + 1) % 4] - coords[i]) for i in range(4)]
    diags = [
        np.linalg.norm(coords[2] - coords[0]),
        np.linalg.norm(coords[3] - coords[1]),
    ]
    np.testing.assert_allclose(edges, side, atol=1e-8)
    np.testing.assert_allclose(diags, side * math.sqrt(2), atol=1e-8)
    assert GEOMETRY_KINDS["H4"] == "square"


def test_h6_linear_chain_geometry():
    spacing = 1.5
    mol = build_molecule("H6", bond_length=spacing)
    coords = mol.atom_coords(unit="Angstrom")
    assert coords.shape == (6, 3)
    np.testing.assert_allclose(coords[:, 1:], 0.0, atol=1e-8)
    np.testing.assert_allclose(np.diff(coords[:, 0]), spacing, atol=1e-8)
    assert GEOMETRY_KINDS["H6"] == "linear_chain"


def test_n2_preset_and_grid():
    """KO-02: N2 (stretch) geometry and scan grid. Geometry only, no SCF."""
    mol = build_molecule("N2")
    assert mol.nelectron == 14
    assert mol.nao_nr() == 10                      # 2 x 5 STO-3G functions -> 20 qubits
    assert mol.spin == 0 and mol.charge == 0
    assert _bond_length_angstrom(mol) == pytest.approx(DEFAULT_BOND_LENGTHS["N2"], abs=1e-8)
    assert GEOMETRY_KINDS["N2"] == "diatomic"

    stretched = build_molecule("N2", bond_length=3.0)
    assert _bond_length_angstrom(stretched) == pytest.approx(3.0, abs=1e-8)

    grid = SCAN_LENGTHS["N2"]
    assert grid == sorted(set(grid))               # strictly increasing, no duplicates
    assert DEFAULT_BOND_LENGTHS["N2"] in grid      # equilibrium point is scanned
    assert grid[0] < DEFAULT_BOND_LENGTHS["N2"] < grid[-1]
    assert grid[-1] >= 2.5                         # reaches the stretched regime (PRD FR-31)
    # FCI stays trivial at this size (PRD §3): N_det = C(10,7)^2
    assert ci.n_determinants_for_mol(mol)["n_det"] == 14400


def test_cost_instrumentation_geometries_match_chemistry_defaults():
    """cost_instrumentation keeps its own copy so it imports without PySCF; keep it honest."""
    assert ci.GEOMETRIES == DEFAULT_BOND_LENGTHS


@pytest.mark.parametrize(
    ("preset_name", "length"),
    [
        ("H4", 0.6),
        ("H4", 2.5),
        ("H6", 0.6),
        ("H6", 2.0),
    ],
)
def test_strong_correlation_references_variational_bound(preset_name, length):
    hf, ccsd_t, exact = classical_references(
        build_molecule(preset_name, bond_length=length)
    )
    assert hf >= exact - ENERGY_TOL
    assert ccsd_t is None or isinstance(ccsd_t, float)


# --- classical_references ------------------------------------------------------

def test_classical_references_match_known_values(preset, references):
    hf, ccsd_t, exact = references
    ref_hf, ref_ccsd_t, ref_fci = REFERENCE[preset]
    assert hf == pytest.approx(ref_hf, abs=ENERGY_TOL)
    assert ccsd_t == pytest.approx(ref_ccsd_t, abs=ENERGY_TOL)
    assert exact == pytest.approx(ref_fci, abs=ENERGY_TOL)


def test_classical_references_energy_ordering(references):
    hf, ccsd_t, exact = references
    assert hf > ccsd_t - ENERGY_TOL
    assert ccsd_t > exact - ENERGY_TOL


def test_ccsd_t_is_exact_for_two_electrons():
    # With 2 electrons CCSD is already exact, so CCSD(T) must equal FCI.
    _, ccsd_t, exact = classical_references(build_molecule("H2"))
    assert ccsd_t == pytest.approx(exact, abs=ENERGY_TOL)


@pytest.mark.parametrize("length", [0.5, 1.4, 2.0])
def test_energy_ordering_across_h2_bond_lengths(length):
    hf, ccsd_t, exact = classical_references(build_molecule("H2", bond_length=length))
    assert hf > ccsd_t - ENERGY_TOL
    assert ccsd_t > exact - ENERGY_TOL


# --- build_hamiltonian ---------------------------------------------------------

def test_build_hamiltonian_shapes_and_counts(preset, molecule, hamiltonian):
    n_electrons, n = SIZES[preset]
    assert hamiltonian["n_orbitals"] == n
    assert hamiltonian["n_electrons"] == n_electrons
    assert hamiltonian["h1"].shape == (n, n)
    assert hamiltonian["h2"].shape == (n, n, n, n)
    assert hamiltonian["e_nuc"] == pytest.approx(molecule.energy_nuc())


def test_build_hamiltonian_integral_symmetries(hamiltonian):
    h1, h2 = hamiltonian["h1"], hamiltonian["h2"]
    np.testing.assert_allclose(h1, h1.T, atol=1e-10)
    # Real chemist-notation (pq|rs): symmetric within each pair and between pairs.
    np.testing.assert_allclose(h2, h2.transpose(1, 0, 2, 3), atol=1e-10)
    np.testing.assert_allclose(h2, h2.transpose(0, 1, 3, 2), atol=1e-10)
    np.testing.assert_allclose(h2, h2.transpose(2, 3, 0, 1), atol=1e-10)


# --- hf_energy_from_integrals (was chem/validate_hamiltonian.py) ---------------

def test_hf_energy_from_integrals_matches_classical_references(hamiltonian, references):
    hf_ref, _, _ = references
    assert hf_energy_from_integrals(hamiltonian) == pytest.approx(hf_ref, abs=ENERGY_TOL)


def test_fci_from_integrals_matches_classical_references(hamiltonian, references):
    _, _, fci_ref = references
    n, ne = hamiltonian["n_orbitals"], hamiltonian["n_electrons"]
    e_elec, _ = fci.direct_spin1.kernel(hamiltonian["h1"], hamiltonian["h2"], n, (ne // 2, ne // 2))
    assert e_elec + hamiltonian["e_nuc"] == pytest.approx(fci_ref, abs=ENERGY_TOL)


# --- chem/h2.py stays consistent with chemistry.py -----------------------------

def test_h2_module_agrees_with_classical_references():
    from chem.h2 import h2_energies

    hf, _, exact = classical_references(build_molecule("H2"))
    energies = h2_energies()
    assert energies["hf"] == pytest.approx(hf, abs=ENERGY_TOL)
    assert energies["fci"] == pytest.approx(exact, abs=ENERGY_TOL)
