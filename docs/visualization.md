# Visualization dashboard (`viz/`)

PRD EP-5, FR-39–44. This doc covers the shell and data layer (VZ-01); each view
ticket (VZ-02..06) adds its own section below when it lands.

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

Missing files load as empty instead of crashing. The comparison report from
SN-02 (PRD §9.2) gets added here when it exists.

## How it's built

- **`viz/data.py`**: pure Python, no Streamlit. `load_scan_data()` reads the
  files; `list_molecules()` / `list_ansatzes()` discover what's in them;
  `scan_points(data, molecule, ansatz)` joins classical + VQE rows by bond
  length (rounded to 6 decimals) and returns each row unchanged; `circuit_cost()`
  returns the saved gate/depth figures. Reuse these in views and in the VZ-06
  static export.
- **`viz/app.py`**: the shell. Sidebar = molecule, ansatz, view. Molecules and
  ansatzes come from the data, never a hardcoded list, so H4/H6/N2 appear as
  soon as their rows are in the JSON. Data is cached on the files' modification
  times, so a re-run scan shows up on page refresh.
- **`viz/views/`**: one module per view, each `render(data, molecule, ansatz)`.
  Registered in `viz/views/__init__.py` → `VIEWS`. To add your view, write the
  module and replace its placeholder entry there; the shell doesn't change.
- **`viz/framing.py`**: dashboard-wide honest-framing banner (PRD §3, NFR-07),
  shown on every page. Views that plot a comparison-report row must still show
  that row's own `note` field on the chart.

## Gotchas

- A point's `vqe_runs` is a list: one run for UCCSD, one per seed for the
  `efficient_su2` ansatzes. Views decide how to show seeds (Overview shows the
  lowest-energy run plus "converged k/n").
- Runs with `converged: false` are passed through, never filtered (PRD NFR-02).
  Overview lists them in a warning; plots should mark them visibly.
- Bond-length keys in `vqe_ansatz_scan_results.json` are strings ("0.735");
  `scan_points` converts them, so match on the returned float.

## Tests

`tests/test_viz_data.py`: molecule discovery is data-driven, a new molecule's
rows become selectable with no code change, flagged runs are kept, missing files
don't crash, and the app renders every molecule × view without errors.

## Potential-energy curves (VZ-02, `viz/views/pes.py`)

HF, CCSD(T) and FCI (dotted, the reference) as lines; VQE's best run per point
as markers. A point whose best run missed chemical accuracy is a red X and is
listed in the legend as flagged (NFR-02). The slider picks a scan point and
shows each method's energy and its offset from FCI in mHa underneath; the
caption states the reference and tolerance (NFR-03).

- `pes_series(points)` is the pure data-prep step (tested in
  `tests/test_viz_pes.py`); reuse it for the VZ-06 static export.
- "Best run" = lowest final energy across seeds; the flag follows that run.
- x-axis reads "ring-side length" when rows carry `geometry_kind: "square"`
  (H4, PRD §9.1), "bond length" otherwise.
- Where the classical and VQE grids don't line up (H2 today: classical has
  1.4/1.8, VQE has 1.3/1.6), each curve just has its own points; nothing is
  interpolated.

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
