
"""H2 reference energies (Hartree) for the quantum and integration tests."""

from pyscf import gto, scf, fci

# Import the shared H2 bond length from chemistry.py
try:
    from .chemistry import DEFAULT_BOND_LENGTHS
except ImportError:
    from chemistry import DEFAULT_BOND_LENGTHS


def build_h2(bond_length=None, basis="sto-3g"):
    """H2 molecule; bond_length in Angstrom."""
    if bond_length is None:
        bond_length = DEFAULT_BOND_LENGTHS["H2"]

    return gto.M(
        atom=f"H 0 0 0; H 0 0 {bond_length}",
        basis=basis,
        unit="Angstrom",
        verbose=0
    )


def hf_energy(bond_length=None, basis="sto-3g"):
    """Restricted Hartree-Fock total energy, in Hartree."""
    mf = scf.RHF(build_h2(bond_length, basis))
    return float(mf.kernel())


def fci_energy(bond_length=None, basis="sto-3g"):
    """Exact (full CI) total energy in this basis, in Hartree."""
    mf = scf.RHF(build_h2(bond_length, basis))
    mf.kernel()
    e_fci, _ = fci.FCI(mf).kernel()
    return float(e_fci)


def h2_energies(bond_length=None, basis="sto-3g"):
    """Return both energies: {'hf': ..., 'fci': ...} in Hartree."""
    return {
        "hf": hf_energy(bond_length, basis),
        "fci": fci_energy(bond_length, basis)
    }


if __name__ == "__main__":
    print(h2_energies())
