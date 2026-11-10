"""MOLEQ-11 validation: build_hamiltonian() must reproduce classical_references().

Run from the repo root:  python chem/validate_hamiltonian.py
"""

from pyscf import fci

from chemistry import (build_hamiltonian, build_molecule, classical_references,
                       hf_energy_from_integrals)

TOL = 1e-6  # Ha

mol = build_molecule("H2")
ham = build_hamiltonian(mol)
hf_ref, ccsdt_ref, fci_ref = classical_references(mol)
print(f"n_orbitals = {ham['n_orbitals']}, n_electrons = {ham['n_electrons']}, "
      f"e_nuc = {ham['e_nuc']:.8f} Ha")
print(f"h1 shape {ham['h1'].shape}, h2 shape {ham['h2'].shape}")

hf_int = hf_energy_from_integrals(ham)
print(f"HF  from integrals: {hf_int:.10f}   reference: {hf_ref:.10f}   "
      f"diff {abs(hf_int - hf_ref):.1e}")
assert abs(hf_int - hf_ref) < TOL, "HF energy from integrals does not match"

n, ne = ham["n_orbitals"], ham["n_electrons"]
e_elec, civec = fci.direct_spin1.kernel(ham["h1"], ham["h2"], n, (ne // 2, ne // 2))
fci_int = e_elec + ham["e_nuc"]
print(f"FCI from integrals: {fci_int:.10f}   reference: {fci_ref:.10f}   "
      f"diff {abs(fci_int - fci_ref):.1e}")
assert abs(fci_int - fci_ref) < TOL, "FCI energy from integrals does not match"

print("OK")
