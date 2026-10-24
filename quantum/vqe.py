"""Qubit mapping and VQE loop for a saved H2 Hamiltonian."""


def map_to_qubits(hamiltonian):
    """Convert a molecular Hamiltonian into a qubit Hamiltonian (e.g. Jordan-Wigner).

    TODO: implement using qiskit-nature or PySCF + Qiskit operators
    """
    raise NotImplementedError


def run_vqe(qubit_hamiltonian, ansatz, optimizer, seed):
    """Run VQE on `qubit_hamiltonian` and return (energy, convergence_history).

    TODO: wire up an ansatz circuit + Estimator + optimizer (start with COBYLA)
    on Qiskit's Aer simulator.
    """
    raise NotImplementedError


if __name__ == "__main__":
    # TODO: load the saved tutorial H2 Hamiltonian instead of building one here
    pass
