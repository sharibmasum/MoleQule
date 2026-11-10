"""Molecule setup, molecular Hamiltonian, and classical reference energies (PySCF).

Preset geometries are in Angstrom. 0.74 A for H2 matches chem/h2.py.
"""

import numpy as np
from pyscf import ao2mo, cc, fci, gto, scf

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
    """Return (hf_energy, ccsd_t_energy, exact_energy) in Hartree."""

    # Run Hartree-Fock
    mf = _run_hf(molecule)
    hf_energy = float(mf.e_tot)

    # Run CCSD using the SAME converged HF calculation
    mycc = cc.CCSD(mf)
    mycc.kernel()

    if not mycc.converged:
        raise RuntimeError("CCSD did not converge")

    # Add perturbative triples correction
    triples_correction = mycc.ccsd_t()
    ccsd_t_energy = float(mycc.e_tot + triples_correction)

    # Calculate exact FCI energy
    e_fci, _ = fci.FCI(mf).kernel()
    exact_energy = float(e_fci)

    return hf_energy, ccsd_t_energy, exact_energy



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
    mol = build_molecule(
        "H 0 0 0; H 0 0 0.735",
        basis="sto-3g"
    )

    hf_energy, ccsd_t_energy, exact_energy = classical_references(mol)

    print(f"{'Method':<15} {'Energy (Ha)':>15}")
    print("-" * 31)
    print(f"{'HF':<15} {hf_energy:>15.6f}")
    print(f"{'CCSD(T)':<15} {ccsd_t_energy:>15.6f}")
    print(f"{'FCI (Exact)':<15} {exact_energy:>15.6f}")

    print(f"CCSD(T) - FCI difference: {ccsd_t_energy - exact_energy:.12f} Ha")

    assert hf_energy > ccsd_t_energy
    assert abs(ccsd_t_energy - exact_energy) < 0.001

    print("\nH2 benchmark passed!")