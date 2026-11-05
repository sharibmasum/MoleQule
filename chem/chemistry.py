"""Molecule setup, molecular Hamiltonian, and classical reference energies (PySCF).

Preset geometries are in Angstrom. 0.74 A for H2 matches chem/h2.py.
"""

import numpy as np
from pyscf import ao2mo, fci, gto, scf

PRESETS = {
    "H2": "H 0 0 0; H 0 0 0.74",
}


def build_molecule(geometry, basis="sto-3g", charge=0, spin=0):
    """Turn a geometry (or a preset name like 'H2') into a PySCF molecule object.

    geometry: preset name from PRESETS, or a PySCF atom string in Angstrom,
              e.g. "H 0 0 0; H 0 0 0.9".
    """
    atom = PRESETS.get(geometry, geometry)
    return gto.M(atom=atom, basis=basis, charge=charge, spin=spin,
                 unit="Angstrom", verbose=0)


def _run_hf(molecule):
    """Converged restricted Hartree-Fock on `molecule`."""
    mf = scf.RHF(molecule)
    mf.conv_tol = 1e-10
    mf.kernel()
    if not mf.converged:
        raise RuntimeError("Hartree-Fock did not converge")
    return mf


def classical_references(molecule):
    """Return (hf_energy, exact_fci_energy) for `molecule`, in Hartree."""
    mf = _run_hf(molecule)
    e_fci, _ = fci.FCI(mf).kernel()
    return float(mf.e_tot), float(e_fci)


def build_hamiltonian(molecule):
    """Molecular Hamiltonian of `molecule` in the MO basis (from RHF orbitals).

    Returns a dict:
        h1          one-electron integrals, MO basis, shape (n, n)
        h2          two-electron integrals, MO basis, chemist notation (pq|rs),
                    shape (n, n, n, n)
        e_nuc       nuclear repulsion energy (Ha) -- add back to any electronic energy
        n_orbitals  number of spatial orbitals n (qubits = 2n under Jordan-Wigner)
        n_electrons total electron count
    """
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
    mol = build_molecule("H2")
    hf_energy, exact_energy = classical_references(mol)
    print(f"Hartree-Fock energy: {hf_energy} Ha")
    print(f"Exact energy:        {exact_energy} Ha")
