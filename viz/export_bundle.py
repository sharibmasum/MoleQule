"""VZ-06: export the offline CTS bundle (PRD FR-44, NFR-07, NFR-08).

Two things live under viz/bundle/, both generated here and both read-only at
demo time:

1. A molecule-geometry / ansatz-circuit cache (geometry_circuit_cache.json +
   circuits/*.png) so viz/views/molecule_circuit.py (VZ-05) -- the one view
   that otherwise calls PySCF/Qiskit live on every rerun -- can run from
   precomputed data instead, same as every other view already does.
2. A static PNG figure per molecule per view (figures/), for the slide deck,
   each with its honest-framing note printed directly on the image (NFR-07) --
   never only in the data behind it.

This script is the ONLY place in the offline bundle's lifecycle that imports
PySCF/Qiskit. Run it once whenever the scan/comparison JSON changes:

    python -m viz.export_bundle

Nothing here recomputes chemistry or VQE: it only draws what the saved JSON
and the project's own ansatz/circuit builders already determine.
"""

import base64
import json
from pathlib import Path

BUNDLE_DIR = Path(__file__).resolve().parent / "bundle"
CIRCUITS_DIR = BUNDLE_DIR / "circuits"
FIGURES_DIR = BUNDLE_DIR / "figures"
GEOMETRY_CIRCUIT_CACHE_PATH = BUNDLE_DIR / "geometry_circuit_cache.json"


def _b64(path):
    return base64.b64encode(path.read_bytes()).decode("ascii")


def export_geometry_circuit_cache(data):
    """Precompute every (molecule, bond_length)'s geometry and every
    (molecule, ansatz)'s circuit PNG the live app can currently show.

    Geometry is cheap (PySCF geometry parsing, no SCF) and bond-length
    dependent, so every scanned point is cached. A circuit depends only on
    (n_orbitals, n_electrons) -- not bond length -- so one PNG per
    (molecule, ansatz) covers every point (viz/views/molecule_circuit.py's
    own "same circuit at every bond length" comment).
    """
    from viz.data import list_ansatzes, list_molecules, scan_points
    from viz.views.molecule_circuit import _draw_circuit, geometry

    CIRCUITS_DIR.mkdir(parents=True, exist_ok=True)
    cache = {"molecules": {}}

    for molecule in list_molecules(data):
        points = scan_points(data, molecule)
        if not points:
            continue
        molecule_cache = {"bond_lengths": {}, "circuits": {}}
        n_orbitals = n_electrons = None
        for point in points:
            length = point["bond_length_angstrom"]
            try:
                symbols, coords, n_orbitals, n_electrons = geometry(molecule, length)
            except (ValueError, KeyError) as exc:
                print(f"  {molecule} @ {length} A: no geometry builder ({exc}), skipping")
                continue
            molecule_cache["bond_lengths"][f"{length:g}"] = {
                "symbols": symbols,
                "coords": coords.tolist(),
                "n_orbitals": n_orbitals,
                "n_electrons": n_electrons,
            }

        if n_orbitals is not None:
            for ansatz in list_ansatzes(data, molecule):
                print(f"  {molecule}: drawing {ansatz} circuit...", flush=True)
                png, cost, total = _draw_circuit(ansatz, n_orbitals, n_electrons)
                if png is None:
                    continue
                png_path = CIRCUITS_DIR / f"{molecule}_{ansatz}.png"
                png_path.write_bytes(png)
                molecule_cache["circuits"][ansatz] = {
                    "png_path": str(png_path.relative_to(BUNDLE_DIR)),
                    "cost": cost,
                    "truncated_from": total,
                }

        cache["molecules"][molecule] = molecule_cache

    GEOMETRY_CIRCUIT_CACHE_PATH.write_text(json.dumps(cache, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {GEOMETRY_CIRCUIT_CACHE_PATH}")


def _save_figure(fig, name, note):
    """Save a matplotlib figure with its honest-framing note printed on it (NFR-07)."""
    import matplotlib.pyplot as plt

    fig.subplots_adjust(bottom=0.26)
    fig.text(0.02, 0.02, note, wrap=True, fontsize=7.5, va="bottom")
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    path = FIGURES_DIR / name
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {path}")


def export_pes_figures(data):
    """One PES-curve PNG per molecule (VZ-02), framing note from viz.framing."""
    import matplotlib.pyplot as plt

    from viz.data import list_molecules
    from viz.framing import FRAMING_NOTE
    from viz.views.energy_curve import CLASSICAL_ENERGIES, build_curve_data

    for molecule in list_molecules(data):
        curves = build_curve_data(data, molecule, ansatz=None)
        if not curves["points"]:
            continue
        lengths = [p["bond_length_angstrom"] for p in curves["points"]]
        fig, ax = plt.subplots(figsize=(7, 4.5))
        for method, field in CLASSICAL_ENERGIES.items():
            energies = [(p["classical"] or {}).get(field) for p in curves["points"]]
            if any(e is not None for e in energies):
                ax.plot(lengths, energies, marker="o", label=method)
        if curves["vqe_best"]:
            ax.plot(*zip(*curves["vqe_best"]), marker="s", label="VQE (best)", color="tab:purple")
        ax.set_xlabel(curves["axis_label"])
        ax.set_ylabel("Energy (Ha)")
        ax.set_title(f"{molecule} · potential-energy curve")
        ax.legend()
        _save_figure(fig, f"{molecule}_pes_curve.png", FRAMING_NOTE)


def export_accuracy_gap_figures(data):
    """One accuracy-gap PNG per molecule in the comparison report (VZ-03),
    including N2 (classical-only, MOLEQ-43) -- generate_comparison_report.py's
    own plot only covers its VQE-benchmarked MOLECULES tuple.
    """
    from viz.views.accuracy_gap import build_accuracy_gap_data
    from quantum.scripts.generate_comparison_report import _plot_molecule

    for row in data.comparison_report.get("summary", []):
        molecule = row["molecule"]
        gap_data = build_accuracy_gap_data(data, molecule)
        if not gap_data["points"]:
            continue
        FIGURES_DIR.mkdir(parents=True, exist_ok=True)
        _plot_molecule(
            molecule,
            data.comparison_report["points"],
            row,
            FIGURES_DIR / f"{molecule}_accuracy_gap.png",
        )
        print(f"  wrote {FIGURES_DIR / f'{molecule}_accuracy_gap.png'}")


def export_convergence_figures(data):
    """One convergence/circuit-cost PNG per molecule with a saved VQE run (VZ-04)."""
    import matplotlib.pyplot as plt

    from viz.data import convergence_points, convergence_runs, list_molecules
    from viz.framing import FRAMING_NOTE
    from viz.views.convergence_cost import (
        ANSATZ_COLORS, ANSATZ_LABELS, build_convergence_data, trace_step_label,
    )

    step_mismatch_note = (
        FRAMING_NOTE + " X-axis is a per-ansatz trace step, not a shared unit "
        "(UCCSD: energy evaluations; ADAPT-VQE: operators added) -- see legend "
        "for each series' real count; do not compare x-positions across ansatzes."
    )

    for molecule in list_molecules(data):
        points = convergence_points(data, molecule)
        if not points:
            continue
        # Prefer a point with more than one saved ansatz run (UCCSD vs.
        # ADAPT-VQE side by side is the more interesting slide); fall back
        # to the midpoint if every point here only ever ran one ansatz.
        length = next(
            (p for p in points if len(convergence_runs(data, molecule, p)) > 1),
            points[len(points) // 2],
        )
        convergence = build_convergence_data(data, molecule, length)
        if not convergence["runs"]:
            continue
        fig, ax = plt.subplots(figsize=(7, 4.5))
        for run in convergence["runs"]:
            if not run["trace"]:
                continue
            step_label, _ = trace_step_label(run)
            label = ANSATZ_LABELS.get(run["ansatz"], run["ansatz"]) + f" ({step_label})"
            if not run["run"].get("converged"):
                label += ", flagged"
            ax.plot(range(1, len(run["trace"]) + 1), run["trace"],
                   marker=".", label=label, color=ANSATZ_COLORS.get(run["ansatz"]))
        exact = convergence["runs"][0]["run"].get("exact_energy")
        if exact is not None:
            ax.axhline(exact, linestyle="--", color="gray", label="Exact FCI")
        ax.set_xlabel("Trace step (meaning differs by ansatz -- see legend)")
        ax.set_ylabel("Total energy (Ha)")
        ax.set_title(f"{molecule} · convergence @ {length:g} Å")
        ax.legend()
        _save_figure(fig, f"{molecule}_convergence.png", step_mismatch_note)


def export_molecule_circuit_figures():
    """One combined geometry+circuit PNG per molecule, straight from the cache
    built by export_geometry_circuit_cache (no new PySCF/Qiskit calls here).
    """
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt

    from chem.chemistry import DEFAULT_BOND_LENGTHS
    from viz.framing import FRAMING_NOTE

    cache = json.loads(GEOMETRY_CIRCUIT_CACHE_PATH.read_text(encoding="utf-8"))
    for molecule, entry in cache["molecules"].items():
        if not entry["circuits"]:
            continue
        ansatz, circuit = next(iter(entry["circuits"].items()))
        circuit_png = mpimg.imread(BUNDLE_DIR / circuit["png_path"])
        preferred = f"{DEFAULT_BOND_LENGTHS.get(molecule):g}" if molecule in DEFAULT_BOND_LENGTHS else None
        bond_length = preferred if preferred in entry["bond_lengths"] else next(iter(entry["bond_lengths"]))
        geom = entry["bond_lengths"][bond_length]
        coords = geom["coords"]

        fig = plt.figure(figsize=(9, 4.5))
        ax_geom = fig.add_subplot(1, 2, 1, projection="3d")
        xs, ys, zs = zip(*coords) if coords else ([], [], [])
        ax_geom.scatter(xs, ys, zs, s=200)
        for (x, y, z), sym in zip(coords, geom["symbols"]):
            ax_geom.text(x, y, z, sym)
        ax_geom.set_title(f"{molecule} geometry @ {bond_length} Å")

        ax_circuit = fig.add_subplot(1, 2, 2)
        ax_circuit.imshow(circuit_png)
        ax_circuit.axis("off")
        cost = circuit["cost"]
        ax_circuit.set_title(
            f"{ansatz}: {cost['n_qubits']} qubits, {cost['gate_count']} gates"
        )
        _save_figure(fig, f"{molecule}_geometry_circuit.png", FRAMING_NOTE)


def main():
    from viz.data import load_scan_data

    data = load_scan_data()
    print("Exporting geometry/circuit cache (VZ-05 offline path)...")
    export_geometry_circuit_cache(data)
    print("Exporting slide-deck figures...")
    export_pes_figures(data)
    export_accuracy_gap_figures(data)
    export_convergence_figures(data)
    export_molecule_circuit_figures()
    print(f"\nBundle written to {BUNDLE_DIR}")


if __name__ == "__main__":
    main()
