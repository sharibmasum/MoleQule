# Strong-Correlation Benchmark Geometry

The H4 and H6 classical and VQE scans use STO-3G and the shared grids below.
Every point is calculated from one restricted Hartree-Fock run; HF, CCSD(T),
and exact FCI are returned together by `chem.classical_references`.

| Molecule | Geometry | Grid (Angstrom) | Default length |
|---|---|---|---|
| H4 | Square; `bond_length` is the side length | 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5 | 1.0 |
| H6 | Linear chain; `bond_length` is adjacent-H spacing | 0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0 | 1.0 |

The grids are defined in `chem.chemistry.SCAN_LENGTHS` and reused by
`chem/run_classical_scan.py` and `quantum/scan_config.py`. H2/LiH grids remain
unchanged. The classical scan result format preserves existing H2/LiH entries
and adds H4/H6 entries with HF, CCSD(T), FCI, and an
`energy_ordering_ok` flag. A point where CCSD does not converge stores a
null CCSD(T) energy and flags both `ccsd_t_converged` and
`energy_ordering_ok` as false rather than reporting an invalid correction.

## Initial H4/H6 UCCSD VQE scan

The existing UCCSD pipeline was run at every point in the shared grids.
The 1.6 mHa chemical-accuracy threshold is compared against exact FCI.
All results, including misses, are retained in
`quantum/data/vqe_bond_scan_results.json`.

| Molecule | Passing points | Flagged points | Flagged lengths (Angstrom) |
|---|---:|---:|---|
| H4 | 1/7 | 6/7 | 0.6, 0.8, 1.0, 1.2, 1.5, 2.0 |
| H6 | 4/7 | 3/7 | 1.5, 1.8, 2.0 |

Measured maximum H4/H6 errors are 164.743 mHa and 12.321 mHa, respectively.
These misses are data, not reasons to remove rows. The next decision is
whether additional ansatz work (for example ADAPT-VQE) is needed rather than
reporting the UCCSD run as accurate.
