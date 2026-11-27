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
