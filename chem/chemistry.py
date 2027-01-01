"""Molecule setup, molecular Hamiltonian, and classical reference energies (PySCF).

Preset geometries are in Angstrom.
Default H2 bond length: 0.735 Angstrom.
Default LiH bond length: 1.6 Angstrom.
Default H4 square side length: 1.0 Angstrom.
Default H6 chain spacing: 1.0 Angstrom.
Default N2 bond length: 1.098 Angstrom (experimental equilibrium; stretch, KO-02).
"""

import numpy as np
from pyscf import ao2mo, cc, fci, gto, scf

DEFAULT_BOND_LENGTHS = {
    "H2": 0.735,
    "LiH": 1.6,
    "H4": 1.0,
    "H6": 1.0,
    "N2": 1.098,
}

GEOMETRY_KINDS = {
    "H2": "diatomic",
    "LiH": "diatomic",
    "H4": "square",
    "H6": "linear_chain",
    "N2": "diatomic",
}

PRESETS = {
    "H2": "H 0 0 0; H 0 0 0.735",
    "LiH": "Li 0 0 0; H 0 0 1.6",
    "H4": "H 0 0 0; H 1 0 0; H 1 1 0; H 0 1 0",
    "H6": "H 0 0 0; H 1 0 0; H 2 0 0; H 3 0 0; H 4 0 0; H 5 0 0",
    "N2": "N 0 0 0; N 0 0 1.098",
}

SCAN_LENGTHS = {
    # H2/LiH: the union of the original classical and VQE grids (MOLEQ-58).
    "H2": [0.4, 0.5, 0.6, 0.735, 0.9, 1.1, 1.3, 1.4, 1.6, 1.8, 2.0, 2.5],
    "LiH": [0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.3, 2.6, 3.0],
    "H4": [0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5],
    "H6": [0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0],
    # N2 (stretch, KO-02): equilibrium 1.098 A out to a clearly stretched 3.0 A,
    # past where single-reference CCSD(T) is expected to degrade (PRD FR-31).
    # Proposed grid: confirm with the team before running scans (PRD §2).
    "N2": [0.9, 1.0, 1.098, 1.3, 1.6, 2.0, 2.5, 3.0],
}


def build_molecule(geometry, basis="sto-3g", charge=0, spin=0,
                   bond_length=None):
    """Build a molecule from a preset or a custom geometry.

    bond_length: optional distance in Angstrom for H2, LiH, H4, H6, or N2
                 presets. For H4 it is the square side length; for H6
                 it is the spacing between adjacent atoms.
    """
    if geometry in DEFAULT_BOND_LENGTHS:
        length = (
            DEFAULT_BOND_LENGTHS[geometry]
            if bond_length is None
            else float(bond_length)
        )

        if not np.isfinite(length) or length <= 0:
            raise ValueError("Bond length must be positive and finite")

        if geometry == "H2":
            atom = f"H 0 0 0; H 0 0 {length}"
        elif geometry == "LiH":
            atom = f"Li 0 0 0; H 0 0 {length}"
        elif geometry == "N2":
            atom = f"N 0 0 0; N 0 0 {length}"
        elif geometry == "H4":
            atom = (
                f"H 0 0 0; H {length} 0 0; "
                f"H {length} {length} 0; H 0 {length} 0"
            )
        elif geometry == "H6":
            atom = "; ".join(
                f"H {index * length:.16g} 0 0"
                for index in range(6)
            )
        else:
            raise ValueError(f"Unknown molecule preset: {geometry}")
    else:
        if bond_length is not None:
            raise ValueError(
                "bond_length is supported only for H2, LiH, H4, H6, and N2 presets"
            )
        atom = geometry

    return gto.M(
        atom=atom,
        basis=basis,
        charge=charge,
        spin=spin,
        unit="Angstrom",
        verbose=0,
    )

def bond_length_scan(preset, lengths, basis="sto-3g"):
    """Return molecule objects for a sequence of bond lengths."""
    if preset not in PRESETS:
        raise ValueError(f"Unknown molecule preset: {preset}")

    return [
        build_molecule(preset, basis=basis, bond_length=length)
        for length in lengths
    ]

def _run_hf(molecule):
    """Converged, internally stable restricted Hartree-Fock on `molecule`."""
    mf = scf.RHF(molecule)
    mf.conv_tol = 1e-10
    mf.kernel()
    if not mf.converged:
        raise RuntimeError("Hartree-Fock did not converge")
    for _ in range(5):
        mo_new, _, stable, _ = mf.stability(
            internal=True, external=False, return_status=True
        )
        if stable:
            break
        mf = mf.newton()
        mf.conv_tol = 1e-10
        mf.kernel(mo_coeff=mo_new, mo_occ=mf.mo_occ)
        if not mf.converged:
            raise RuntimeError("Stabilized Hartree-Fock did not converge")
    return mf



def classical_references(molecule, mf=None):
    """Return (hf_energy, ccsd_t_energy, exact_energy) in Hartree.

    Pass a pre-converged `mf` object to share a single RHF run with
    `build_hamiltonian()`. When CCSD does not converge, `ccsd_t_energy` is
    None so callers can flag the point instead of reporting an invalid
    perturbative correction.
    """
    if mf is None:
        mf = _run_hf(molecule)
    hf_energy = float(mf.e_tot)

    mycc = cc.CCSD(mf)
    mycc.kernel()

    if not mycc.converged:
        ccsd_t_energy = None
    else:
        triples_correction = mycc.ccsd_t()
        ccsd_t_energy = float(mycc.e_tot + triples_correction)

    # Calculate exact FCI energy
    e_fci, _ = fci.FCI(mf).kernel()
    exact_energy = float(e_fci)

    return hf_energy, ccsd_t_energy, exact_energy



def build_hamiltonian(molecule, mf=None):
    """Molecular Hamiltonian of `molecule` in the MO basis (from RHF orbitals).

    Pass a pre-converged `mf` object to share a single RHF run with
    `classical_references()`.

    Returns a dict:
        h1          one-electron integrals, MO basis, shape (n, n)
        h2          two-electron integrals, MO basis, chemist notation (pq|rs),
                    shape (n, n, n, n)
        e_nuc       nuclear repulsion energy (Ha) -- add back to any electronic energy
        n_orbitals  number of spatial orbitals n (qubits = 2n under Jordan-Wigner)
        n_electrons total electron count
    """
    if mf is None:
        mf = _run_hf(molecule)
    C = mf.mo_coeff
    n = C.shape[1]

    h1 = C.T @ mf.get_hcore() @ C
    h2 = ao2mo.restore(1, ao2mo.kernel(molecule, C), n)

    return {
        "h1": h1,
        "h2": h2,
        "e_nuc": float(molecule.energy_nuc()),
        "n_orbitals": n,
        "n_electrons": int(molecule.nelectron),
    }


def hf_energy_from_integrals(ham):
    """Recompute the RHF energy from build_hamiltonian()'s output.

    E_HF = E_nuc + 2 * sum_i h_ii + sum_ij [ 2 (ii|jj) - (ij|ji) ],  i, j occupied
    """
    nocc = ham["n_electrons"] // 2
    h1 = ham["h1"][:nocc, :nocc]
    h2 = ham["h2"][:nocc, :nocc, :nocc, :nocc]
    e_one = 2 * np.einsum("ii->", h1)
    e_two = 2 * np.einsum("iijj->", h2) - np.einsum("ijji->", h2)
    return float(ham["e_nuc"] + e_one + e_two)



if __name__ == "__main__":
    # Quick demo printout only. The correctness checks that used to live here
    # are now pytest tests in tests/test_chemistry.py -- run `pytest` from the
    # repo root instead of relying on this block.
    mol = build_molecule("H2", basis="sto-3g")

    hf_energy, ccsd_t_energy, exact_energy = classical_references(mol)

    print(f"{'Method':<15} {'Energy (Ha)':>15}")
    print("-" * 31)
    print(f"{'HF':<15} {hf_energy:>15.6f}")
    print(f"{'CCSD(T)':<15} {ccsd_t_energy:>15.6f}")
    print(f"{'FCI (Exact)':<15} {exact_energy:>15.6f}")

    print(f"CCSD(T) - FCI difference: {ccsd_t_energy - exact_energy:.12f} Ha")

    print("\n(Superseded as a check: run `pytest` from the repo root.)")