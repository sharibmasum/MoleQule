"""Sanity check: the saved H2 Hamiltonian's lowest eigenvalue should be about -1.1373 Ha."""

import numpy as np

from quantum.qubit_mapping import DEFAULT_H2_PATH, load_hamiltonian

H = load_hamiltonian(DEFAULT_H2_PATH)
lowest = np.linalg.eigvalsh(H.to_matrix()).min()
print(f"Lowest eigenvalue: {lowest:.6f} Ha (expected about -1.1373)")
assert abs(lowest - (-1.1373)) < 1e-3, "Hamiltonian does not match the expected H2 STO-3G energy"
print("OK")