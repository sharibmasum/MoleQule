# Visualization dashboard (`viz/`)

PRD EP-5, FR-39–44. This doc covers the shell and data layer (VZ-01), plus the
potential-energy curve view (VZ-02); later view tickets add their own sections
when they land.

## Run it

From the repo root, with the venv active:

```bash
pip install -r requirements.txt          # adds streamlit + plotly
streamlit run viz/app.py --browser.gatherUsageStats false
```

Opens on http://localhost:8501. Runs fully offline: it only reads JSON already
in the repo, never calls PySCF or Qiskit (PRD NFR-08).

## What it reads (PRD §9.3: no recomputation, no new schema)

| File | Written by | Used for |
|---|---|---|
| `chem/data/classical_scan_results.json` | `chem/run_classical_scan.py` | HF / CCSD(T) / FCI per bond length |
| `quantum/data/vqe_bond_scan_results.json` | `quantum/scripts/run_scan.py` | UCCSD VQE per bond length |
| `quantum/data/vqe_ansatz_scan_results.json` | `quantum/scripts/run_ansatz_scan.py` | `efficient_su2` runs (3 seeds each) + `circuit_cost` |
| `quantum/data/comparison_report.json` | `quantum/scripts/generate_comparison_report.py` | Comparison rows and summaries, including the required honest-framing `note` |

Missing files load as empty instead of crashing. All inputs are read as saved;
the dashboard does not recompute energies or introduce a parallel schema.

## How it's built

- **`viz/data.py`**: pure Python, no Streamlit. `load_scan_data()` reads the
  files into `ScanData` (`classical`, `vqe_bond_scan`, `ansatz_scan`,
  `comparison_report`, and `sources`); `list_molecules()` /
  `list_ansatzes()` discover what's in them;
  `scan_points(data, molecule, ansatz)` joins classical + VQE rows by bond
  length (rounded to 6 decimals) and returns each row unchanged; `circuit_cost()`
  returns the saved gate/depth figures. The comparison report remains available
  unchanged on `data.comparison_report` for comparison views. Reuse this API in
  views and in the VZ-06 static export.
- **`viz/app.py`**: the shell. Sidebar = molecule, ansatz, view. Molecules and
  ansatzes come from all loaded JSONs, never a hardcoded list, so any molecule
  or ansatz appears as soon as its rows are saved. Data is cached on the input
  files' modification times, so a re-run scan shows up on page refresh.
- **`viz/views/`**: one module per view, each `render(data, molecule, ansatz)`.
  Registered in `viz/views/__init__.py` → `VIEWS`. To add your view, write the
  module and replace its placeholder entry there; the shell doesn't change.
- **`viz/framing.py`**: dashboard-wide honest-framing banner (PRD §3, NFR-07),
  shown on every page. This is an algorithm-accuracy demonstration on a
  classical simulator, not a quantum hardware-advantage claim. Views that plot
  an energy comparison must also state the error vs. exact FCI and tolerance;
  comparison-report views must render each row's own `note` visibly on-chart.

## Adding a view

Implement `render(data, molecule, ansatz)` in a module under `viz/views/`, then
import it and register it in `viz/views/__init__.py`. Keep the signature so the
shell can call every view uniformly. Read existing values through the data API;
do not recompute chemistry or change the scan/report JSON schema.

## Potential-energy curves (VZ-02)

`viz/views/energy_curve.py` joins the selected molecule's saved classical
references and VQE runs using `scan_points()`. It plots HF, CCSD(T), exact FCI,
and VQE energy against the scan grid. Square geometries use a ring-side-length
axis; other geometries use bond length. The point selector uses the available
saved grid values, and the selected point's exact FCI energy is shown below the
chart.

The VQE line connects the lowest-energy saved run at each point, while markers
show every saved run, including failed seeds. Converged runs use circles and
`converged: false` runs use red crosses; the selected point also lists each
run's status. The chart states the saved chemical-accuracy tolerance and that
the VQE errors are measured against the exact FCI reference at the same point.
It does not recompute energies or remove flagged results.

## Gotchas

- A point's `vqe_runs` is a list: one run for UCCSD, one per seed for the
  `efficient_su2` ansatzes. Views decide how to show seeds (Overview shows the
  lowest-energy run plus "converged k/n").
- Runs with `converged: false` are passed through, never filtered (PRD NFR-02).
  Overview lists them in a warning; plots should mark them visibly.
- Bond-length keys in `vqe_ansatz_scan_results.json` are strings ("0.735");
  `scan_points` converts them, so match on the returned float.

## Tests

`tests/test_viz_data.py` checks discovery against every saved JSON, automatic
selection of a molecule added to temporary scan files, retention of flagged
runs, optional scan inputs, and rendering every molecule × view without errors.

## 3D molecule + ansatz circuit (VZ-05, `viz/views/molecule_circuit.py`)

Left: the molecule at the selected bond length in 3D (Plotly), built with
`chem.chemistry.build_molecule` (PySCF geometry only, no SCF), with bond
lengths labelled. Right: the ansatz circuit the scans actually run, built by
the project's own builders (`build_uccsd_ansatz`, `scan_config.build_ansatzes`),
drawn with Qiskit's matplotlib drawer, plus `circuit_cost()` figures (qubits,
parameters, gates/CX, depth).

- Bonds are drawn between nearest-neighbour atoms (within 5% of the shortest
  distance), so diatomics, the H4 square and the H6 chain all work without
  per-molecule code. New molecules only need a `build_molecule` preset that
  accepts `bond_length` (KO-01).
- The circuit doesn't depend on bond length; only the optimized parameter values do.
- Circuits over 60 instructions are drawn truncated and labelled ("first 60 of
  2,925" for LiH UCCSD); the cost metrics always describe the full circuit.
- To show a new ansatz (e.g. ADAPT-VQE), add its builder to `build_circuit`.
- **Gotcha:** building a qiskit-nature UCCSD circuit on one thread and then
  `efficient_su2` on another segfaults the process (qiskit 2.6 / qiskit-nature
  0.8), and Streamlit reruns on a new thread every time. All circuit work goes
  through one dedicated thread (`_QISKIT_THREAD`); keep it that way.
- Needs `pylatexenc` (in requirements) for Qiskit's matplotlib drawer.
- Drawing is cached per (ansatz, orbitals, electrons), so it's slow only the
  first time (~1 s; a few seconds for LiH).

## CTS offline rehearsal checklist

- Install the pinned dependencies before rehearsal; no network access is needed
  after installation.
- Launch using the command above with the committed, precomputed JSON files.
- Confirm each listed molecule and ansatz has the expected saved rows, and
  flagged runs remain visible.
- Confirm the framing banner and each comparison view's own note, error vs. FCI,
  and tolerance are visible without hover.
- Do not run PySCF/Qiskit scans during the presentation.

## Accuracy gap (VZ-03, viz/views/accuracy_gap.py)

The headline view reads `comparison_report.json` through `viz/data.py` and
plots its saved `vqe_error_mha` and `ccsd_t_error_mha` values against the
saved bond-length grid. The report's `tolerance_mha`, `reference`,
`gap_observed`, maxima, determinant count, and honest-framing `note` are shown
directly; the note is visible below the chart, including for the H₂/LiH
calibration rows. Missing CCSD(T) errors remain gaps in the series and are
annotated on the plot, while `vqe_converged: false` points remain visible as
red crosses. The view uses bordered KPI cards, a dark high-contrast chart with
a horizontal legend, an always-visible bordered honest-framing note, and
per-molecule comparison cards plus a summary table retaining every report
row and note. No chemistry is recomputed and no energy values are derived in
the view.
