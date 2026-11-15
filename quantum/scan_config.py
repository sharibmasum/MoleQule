"""Shared setup for the bond-length scan (MOLEQ-28) and the ansatz scan comparison (MOLEQ-29).

Everything that both scripts must agree on lives here: the scan grids, seeds,
tolerance, how the Hartree-Fock start state is prepared for any qubit count,
and how circuit cost is measured.

Run the scripts from the repo root, e.g.  python -m quantum.run_scan
"""

import os
from pathlib import Path

TOL = 1.6e-3  # chemical accuracy, Ha
OPTIMIZER = "L-BFGS-B"
N_STARTS = 16  # restarts inside run_vqe(); passed explicitly so it is recorded in the results

# MOLEQ-28: one seed per scan point. MOLEQ-29: the same three seeds as quantum/compare_ansatzes.py.
SCAN_SEEDS = [42]
COMPARE_SEEDS = [42, 100, 2026]


def default_workers():
    """Worker processes for run_vqe()'s restarts: one per CPU core, at most one per restart."""
    return max(1, min(N_STARTS, os.cpu_count() or 1))


# Bond lengths in Angstrom. Both grids include the preset equilibrium length
# (H2 0.735, LiH 1.6) plus compressed and stretched points out to near dissociation.
# Changing a grid is a team decision (see MOLEQ-29's note on scan density).
BOND_LENGTHS = {
    "H2": [0.4, 0.5, 0.6, 0.735, 0.9, 1.1, 1.3, 1.6, 2.0, 2.5],
    "LiH": [0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.2, 2.6, 3.0],
}

DATA_DIR = Path(__file__).parent / "data"
SCAN_RESULTS_PATH = DATA_DIR / "vqe_bond_scan_results.json"
ANSATZ_SCAN_RESULTS_PATH = DATA_DIR / "vqe_ansatz_scan_results.json"

ANSATZ_1 = "ansatz_1_su2_reps2"
ANSATZ_2 = "ansatz_2_su2_linear_reps3"


def scan_order(molecule):
    """Bond lengths, largest first: near-dissociation points are the likeliest to misbehave."""
    return sorted(BOND_LENGTHS[molecule], reverse=True)


def hf_occupied_qubits(n_orbitals, n_electrons):
    """Qubits to flip (X) to prepare the Hartree-Fock state under qiskit-nature's Jordan-Wigner order.

    The order is all spin-up orbitals first, then all spin-down: qubit i is spin-up
    orbital i and qubit n_orbitals + i is spin-down orbital i. H2 (2 orbitals, 2 electrons)
    gives [0, 2], matching run_pipeline.py. LiH (6 orbitals, 4 electrons) gives [0, 1, 6, 7].
    """
    n_occ = n_electrons // 2
    return list(range(n_occ)) + [n_orbitals + i for i in range(n_occ)]


def build_point(molecule_name, bond_length):
    """Everything VQE needs at one (molecule, bond length), plus the exact reference energy."""
    from chem.chemistry import build_hamiltonian, build_molecule, classical_references
    from quantum.qubit_mapping import map_to_qubits

    mol = build_molecule(molecule_name, bond_length=bond_length)
    ham = build_hamiltonian(mol)
    qubit_op, e_nuc = map_to_qubits(ham)
    _, _, exact = classical_references(mol)

    n_qubits = 2 * ham["n_orbitals"]
    if qubit_op.num_qubits != n_qubits:
        raise RuntimeError(
            f"{molecule_name} @ {bond_length}: mapped Hamiltonian has {qubit_op.num_qubits} "
            f"qubits, expected {n_qubits}"
        )
    return {
        "qubit_op": qubit_op,
        "e_nuc": e_nuc,
        "exact": exact,
        "n_qubits": n_qubits,
        "n_orbitals": ham["n_orbitals"],
        "n_electrons": ham["n_electrons"],
    }


def build_ansatzes(n_qubits, n_electrons):
    """The two ansatzes from compare_ansatzes.py, for any qubit count (HF start state + EfficientSU2)."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import efficient_su2

    occupied = hf_occupied_qubits(n_qubits // 2, n_electrons)
    specs = {
        ANSATZ_1: {"reps": 2},
        ANSATZ_2: {"reps": 3, "entanglement": "linear"},
    }
    ansatzes = {}
    for name, kwargs in specs.items():
        circuit = QuantumCircuit(n_qubits)
        circuit.x(occupied)
        circuit.compose(efficient_su2(n_qubits, **kwargs), inplace=True)
        ansatzes[name] = circuit
    return ansatzes


def circuit_cost(circuit):
    """Qubit count, gate count and depth of `circuit`, written out in a fixed basis.

    Transpiling with optimization_level=0 only rewrites the circuit into
    {rx, ry, rz, cx, x} so the counts are real gates, not one opaque
    "EfficientSU2" block. The counts do not depend on bond length.
    """
    from qiskit import transpile

    flat = transpile(circuit, basis_gates=["rx", "ry", "rz", "cx", "x"], optimization_level=0)
    ops = {str(k): int(v) for k, v in flat.count_ops().items()}
    return {
        "n_qubits": circuit.num_qubits,
        "n_parameters": circuit.num_parameters,
        "gate_count": sum(ops.values()),
        "two_qubit_gate_count": ops.get("cx", 0),
        "depth": flat.depth(),
        "gate_breakdown": ops,
    }