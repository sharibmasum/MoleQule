# Visualization dashboard (`viz/`)

PRD EP-5, FR-39–44. Covers the shell and data layer (VZ-01) and every view
(VZ-02..05, one section each below) plus the offline CTS bundle (VZ-06) --
every ticket in EP-5 is now built.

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
| `quantum/data/adapt_vqe_scan_results.json` | `quantum/scripts/run_adapt_scan.py` | ADAPT-VQE re-runs of the UCCSD-flagged H₄/H₆ points, for VZ-04's side-by-side view |

Missing files load as empty instead of crashing. All inputs are read as saved;
the dashboard does not recompute energies or introduce a parallel schema.

## How it's built

- **`viz/data.py`**: pure Python, no Streamlit. `load_scan_data()` reads the
  files into `ScanData` (`classical`, `vqe_bond_scan`, `ansatz_scan`,
  `comparison_report`, `adapt_vqe_scan`, and `sources`); `list_molecules()` /
  `list_ansatzes()` discover what's in them;
  `scan_points(data, molecule, ansatz)` joins classical + VQE rows by bond
  length (rounded to 6 decimals) and returns each row unchanged; `circuit_cost()`
  returns the saved gate/depth figures, checking the ansatz-scan file first
  and falling back to the main bond scan's own per-molecule `circuit_cost`
  (MOLEQ-56). `convergence_points()`/`convergence_runs()` (VZ-04) find every
  saved optimizer run -- UCCSD and, where re-run, ADAPT-VQE -- at one exact
  (molecule, bond_length). The comparison report remains available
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
- The classical and VQE scans can use different grids, and CCSD(T) can fail to
  converge, so some Overview cells have no value. They show "—", and
  `explain_blanks()` writes the caption saying why (MOLEQ-58). If you add a
  column that can be blank, add its reason there.
- Bond-length keys in `vqe_ansatz_scan_results.json` are strings ("0.735");
  `scan_points` converts them, so match on the returned float.
- `viz/views/__init__.py`'s imports must alias each view's `render` to a name
  *different* from its own module (`accuracy_gap_render`, not `accuracy_gap`).
  `from viz.views.accuracy_gap import render as accuracy_gap` sets this
  package's own `accuracy_gap` attribute to the render function, shadowing the
  `viz.views.accuracy_gap` submodule -- `import viz.views.accuracy_gap`
  anywhere afterward silently returns a function, not a module. Found via
  `tests/test_offline_bundle.py` doing exactly that.

## Tests

`tests/test_viz_data.py` checks discovery against every saved JSON, automatic
selection of a molecule added to temporary scan files, retention of flagged
runs, optional scan inputs, and rendering every molecule × view without errors.
`tests/test_offline_bundle.py` covers the VZ-06 bundle (above).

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

## Offline CTS bundle & static figures (`VZ-06`, `viz/export_bundle.py`)

FR-44 / NFR-08: a demo must never depend on live run time, a laptop's
performance, or network access under pressure. Every view except 3D molecule
& circuit (VZ-05) already reads only precomputed JSON (`viz/data.py`); VZ-05
is the one view that otherwise calls PySCF (molecule geometry) and Qiskit
(circuit drawing) live, on every rerun.

```bash
python -m viz.export_bundle
```

Writes `viz/bundle/` (committed, like the other scan/report JSON):

- `geometry_circuit_cache.json` + `circuits/*.png` -- every saved scan point's
  geometry, and one circuit PNG per (molecule, ansatz) (a circuit depends only
  on orbital/electron count, not bond length, so one PNG covers every point
  for that molecule). `viz/views/molecule_circuit.py`'s `geometry()` and
  `_cached_circuit_png()` read this first and fall back to a live PySCF/Qiskit
  call only for a point the bundle doesn't have yet (e.g. mid-development,
  before re-running the export) -- so the live dashboard itself runs with
  PySCF/Qiskit disabled once the bundle covers every molecule in the saved
  scan data, same as every other view already does.
- `figures/*.png` -- one static PNG per molecule for the PES curve (VZ-02),
  accuracy gap (VZ-03, reusing `generate_comparison_report.py`'s own
  `_plot_molecule`, extended here to also cover N2's classical-only summary
  row), convergence/circuit-cost (VZ-04, preferring a scan point where both
  UCCSD and ADAPT-VQE ran, for the more interesting slide), and the combined
  3D-geometry-plus-circuit view (VZ-05, reusing the cache above -- no new
  PySCF/Qiskit call). Every figure prints its honest-framing note directly on
  the image (NFR-07): the dashboard-wide banner (`viz.framing.FRAMING_NOTE`)
  for PES/convergence figures, and each molecule's own comparison-report
  `note` for accuracy-gap figures -- so N2's figure states its measured
  VQE-infeasibility note (MOLEQ-43), not a generic one.

Re-run `python -m viz.export_bundle` whenever the scan/comparison JSON
changes; it is the only place in the bundle's lifecycle that imports
PySCF/Qiskit. `tests/test_offline_bundle.py` proves the cached path never
reaches the live PySCF/Qiskit fallback for a cached point (by making those
fallback functions raise if called, not by trying to actually uninstall
either package), and that every exported figure carries the note its
on-dashboard counterpart would show.

## CTS offline rehearsal checklist

- Install the pinned dependencies before rehearsal; no network access is needed
  after installation.
- Run `python -m viz.export_bundle` once beforehand (needs PySCF/Qiskit) so
  `viz/bundle/` is current for the molecules/points being demoed.
- Launch using the command above with the committed, precomputed JSON files.
- Confirm each listed molecule and ansatz has the expected saved rows, and
  flagged runs remain visible.
- Confirm the framing banner and each comparison view's own note, error vs. FCI,
  and tolerance are visible without hover.
- Do not run PySCF/Qiskit scans during the presentation. The dashboard itself
  no longer needs either package installed, for any view, once the bundle is
  current -- but do not uninstall them before the rehearsal above.
- Keep `viz/bundle/figures/` open (or exported to the slide deck) as the
  fallback if the live dashboard can't be shown at all (no laptop, no time).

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

## Convergence & circuit cost (VZ-04, `viz/views/convergence_cost.py`)

Plots the optimizer's per-evaluation energy trace (`energy_trace_ha`, saved by
`run_scan.py`/`run_adapt_scan.py` since MOLEQ-56) against the exact FCI
reference for the selected (molecule, bond length), and shows `circuit_cost()`
figures next to it -- so the audience sees *why* a bigger molecule costs more,
not just that it does.

- A point selector lists every bond length with a saved run (UCCSD and/or
  ADAPT-VQE, via `convergence_points()`); `convergence_runs()` returns every
  saved run at that exact point.
- Where a point was re-run under ADAPT-VQE (the H₄/H₆ points UCCSD missed,
  AA-02), both ansatzes' traces are plotted together, flagged runs dashed.
- UCCSD's circuit cost comes straight from `run_scan.py`'s saved, per-molecule
  `circuit_cost` (MOLEQ-56) -- never recomputed or hand-copied. ADAPT-VQE has
  no single fixed circuit (it grows per point), so its card shows the run's own
  saved operator count instead of a `circuit_cost()` dict; this is stated
  on-screen, not left implicit.
- `len(energy_trace_ha)` is the number of energy *evaluations*, including
  line-search steps -- more than the number of accepted optimizer iterations;
  the x-axis is labelled accordingly.
