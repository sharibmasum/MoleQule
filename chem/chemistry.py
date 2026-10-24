"""H2 molecule setup and classical reference energies (PySCF)."""


def build_molecule(geometry, basis="sto-3g"):
    """Turn a geometry (or a preset name like 'H2') into a PySCF molecule object.

    TODO: implement using pyscf.gto.M(...)
    """
    raise NotImplementedError


def classical_references(molecule):
    """Return the Hartree-Fock and exact (FCI) energies for `molecule`, in Hartree.

    TODO: run pyscf.scf.RHF and pyscf.fci.FCI on `molecule`
    """
    raise NotImplementedError


if __name__ == "__main__":
    mol = build_molecule("H2")
    hf_energy, exact_energy = classical_references(mol)
    print(f"Hartree-Fock energy: {hf_energy} Ha")
    print(f"Exact energy:        {exact_energy} Ha")
