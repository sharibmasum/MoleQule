"""MOLEQ-27 sanity check: qubit count + HF start state are derived from the molecule.

For each molecule: the mapped operator has 2 * n_orbitals qubits, the HF-occupied
qubits match qiskit-nature's own HartreeFock circuit, and the ansatz at all-zero
angles gives exactly classical_references()'s HF energy. No VQE optimization runs.

Run from the repo root:  python -m quantum.scripts.check_hf_state
"""

import numpy as np
from qiskit.quantum_info import Statevector
from qiskit_nature.second_q.circuit.library import HartreeFock
from qiskit_nature.second_q.mappers import JordanWignerMapper

from chem.chemistry import build_hamiltonian, build_molecule, classical_references
from quantum.qubit_mapping import build_hf_ansatz, hf_occupied_qubits, map_to_qubits

TOL = 1e-8  # Ha
EXPECTED_QUBITS = {"H2": 4, "LiH": 12}

for name, expected_qubits in EXPECTED_QUBITS.items():
    mol = build_molecule(name)
    ham = build_hamiltonian(mol)
    qubit_op, e_nuc = map_to_qubits(ham)
    hf_ref = classical_references(mol)[0]
    n, ne = ham["n_orbitals"], ham["n_electrons"]

    assert qubit_op.num_qubits == 2 * n == expected_qubits, qubit_op.num_qubits

    occupied = hf_occupied_qubits(n, ne)
    reference = HartreeFock(n, (ne // 2, ne // 2), JordanWignerMapper())
    ref_index = int(np.argmax(np.abs(Statevector(reference).data)))
    ref_occupied = [q for q in range(2 * n) if (ref_index >> q) & 1]
    assert occupied == ref_occupied, (occupied, ref_occupied)

    ansatz = build_hf_ansatz(n, ne)
    zero = ansatz.assign_parameters(np.zeros(ansatz.num_parameters))
    e_zero = Statevector(zero).expectation_value(qubit_op).real + e_nuc
    diff = abs(e_zero - hf_ref)

    print(f"{name}: {qubit_op.num_qubits} qubits, HF-occupied {occupied}, "
          f"zero-angle energy {e_zero:.10f}, HF {hf_ref:.10f}, diff {diff:.1e}")
    assert diff < TOL, f"{name}: zero-angle ansatz is not the HF state"

print("OK")
