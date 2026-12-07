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

Opens on http://localhost:8501. It only reads JSON already in the repo. The
one exception is the 3D molecule & circuit view (VZ-05), which builds geometry
and circuits live if `viz/assets/molecule_circuit.json` has no entry for the
selected point. For the CTS demo use offline mode, which blocks PySCF, Qiskit
and the network outright (PRD NFR-08); see "Offline bundle & static figures"
below:

```bash
MOLEQULE_OFFLINE=1 streamlit run viz/app.py --browser.gatherUsageStats false
```

## What it reads (PRD §9.3: no recomputation, no new schema)

| File | Written by | Used for |
|---|---|---|
| `chem/data/classical_scan_results.json` | `chem/run_classical_scan.py` | HF / CCSD(T) / FCI per bond length |
| `quantum/data/vqe_bond_scan_results.json` | `quantum/scripts/run_scan.py` | UCCSD VQE per bond length |
| `quantum/data/vqe_ansatz_scan_results.json` | `quantum/scripts/run_ansatz_scan.py` | `efficient_su2` runs (3 seeds each) + `circuit_cost` |
| `quantum/data/comparison_report.json` | `quantum/scripts/generate_comparison_report.py` | Comparison rows and summaries, including the required honest-framing `note` |
| `quantum/data/adapt_vqe_scan_results.json` | `quantum/scripts/run_adapt_scan.py` | ADAPT-VQE re-runs of the UCCSD-flagged H₄/H₆ points, for VZ-04's side-by-side view |
| `viz/assets/molecule_circuit.json` | `python -m viz.offline_assets` | VZ-05's geometries, circuit drawings and `circuit_cost()` figures, saved with the view's own helpers so the demo runs without PySCF/Qiskit (VZ-06) |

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

## Offline bundle & static figures (VZ-06, `viz/offline_assets.py`, `viz/offline_guard.py`, `viz/export_figures.py`)

The "bundle" is the repo's `viz/`, the committed scan JSON and
`viz/assets/molecule_circuit.json`. With those, the dashboard needs no PySCF,
no Qiskit and no network.

- **`viz/offline_assets.py`**: `python -m viz.offline_assets` saves every
  geometry and circuit the 3D view can show, using that view's own
  `geometry()` / `_draw_circuit()`, so nothing is redrawn or approximated.
  `molecule_circuit.render` reads these first and only builds live when an
  entry is missing. Re-run it whenever a molecule, bond length or ansatz is
  added to the scan JSON; `tests/test_viz_offline.py` fails until you do.
- **`viz/offline_guard.py`**: `MOLEQULE_OFFLINE=1` makes `viz/app.py` block
  imports of `pyscf`/`qiskit*` and outbound connections before anything loads,
  and the sidebar says "Offline mode". A view that still tries to compute fails
  loudly instead of recomputing on stage.
- **`viz/export_figures.py`**: `python -m viz.export_figures` writes one PNG
  per chart, per view, per molecule to `docs/figures/cts/`, with
  `manifest.json` listing each file and its notes. `--html` also writes
  interactive offline HTML copies. They're ~4.5 MB each, so write them outside
  the repo (`--out`) and don't commit them.
  It runs each view with the dashboard's default ansatz and scan point and
  captures the view's own Plotly figure, so slides match the dashboard. PNGs
  are drawn with matplotlib, so no extra image-export package is needed.
  Every image carries its page's honest-framing text drawn on it: `FRAMING_NOTE`
  on all of them, plus the comparison-report `note` on accuracy-gap figures
  (NFR-07).

**Tests:** `tests/test_viz_offline.py` covers four things. Assets cover every
point. Saved circuit costs equal the scans' own `circuit_cost()`. Saved
geometry equals a live build. And, in a subprocess with PySCF, Qiskit and the
network blocked, it opens every view × molecule × ansatz and every 3D-view scan
point. `tests/test_viz_export.py` checks every exported figure has its notes
drawn on it.

**Gotchas**
- The exporter draws Plotly's scatter, scatter3d and bar traces. A new view
  using another trace type still exports its HTML, but its PNG will be missing
  that trace. Extend `plotly_to_matplotlib` when that happens.
- Exported figures show each view's default selection (first ansatz, the
  view's default scan point). For a different point, screenshot the dashboard.
  The framing banner is on every page.

## CTS offline rehearsal checklist

Before the event (with network):
1. `pip install -r requirements.txt`, then `pytest`: everything passes,
   including `test_viz_offline.py`.
2. If any scan JSON changed: `python -m viz.offline_assets`, then
   `python -m viz.export_figures`, and commit both outputs.
3. Put the PNGs from `docs/figures/cts/` into the slide deck. Keep the note
   text at the bottom of each image; don't crop it.

On the demo machine:
4. Turn Wi-Fi off. Launch
   `MOLEQULE_OFFLINE=1 streamlit run viz/app.py --browser.gatherUsageStats false`
   and confirm the sidebar says "Offline mode".
5. Click through every molecule and view, including the 3D view's slider. No
   red error boxes; flagged (`converged: false`) points are still visible.
6. Confirm the framing banner, each comparison note, the error vs. FCI and the
   tolerance are all visible without hovering.
7. Don't run PySCF/Qiskit scans during the presentation.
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
