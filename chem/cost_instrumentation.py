"""Classical cost instrumentation for MoleQule (MOLEQ chemistry track).

Reports, per molecule:
  * N_det = C(n_orb, n_alpha) * C(n_orb, n_beta)   (scope doc formula)
  * wall-clock time and peak memory for HF, CCSD(T) and FCI

Design choices (aimed at "rough but reproducible", not precise):
  * Every measurement runs in a fresh, spawned subprocess, so the memory
    high-water mark is clean and one run can't warm caches for the next.
  * Only the method itself is timed. Molecule build, imports and any
    prerequisite step (e.g. the HF that CCSD needs) happen before the clock
    starts.
  * Peak memory = process max RSS via resource.getrusage (macOS), or
    /proc/self/status VmHWM (Linux). It catches PySCF's C-level allocations,
    which tracemalloc would miss. Linux needs VmHWM because a spawned child
    inherits the parent's ru_maxrss, so a parent bigger than the measured
    allocation hides it (reads 0 MB).
    On Windows (no `resource` module) it falls back to tracemalloc and says
    so in the output.
  * BLAS/OpenMP threads are pinned to 1 by default so laptops with
    different core counts give comparable numbers.
  * Each measurement is repeated (default 3) and the median wall time is
    reported alongside the raw runs.

Results are MERGED into the output file: only the molecules you ask for are
added or replaced, every other entry is left byte-for-byte untouched (NFR-01).
Entries measured after the file was first written carry their own "machine"
block, because timings are only comparable within one machine.

Hartree-Fock uses chem.chemistry._run_hf (the same converged, stability-checked
RHF the scans use), so the CCSD(T)/FCI costs here are for the same reference
the benchmark energies come from. Square H4 needs this: plain RHF can land on a
saddle point.

Usage (run from the repo root):
    python -m chem.cost_instrumentation                       # H4, H6 (KO-03)
    python -m chem.cost_instrumentation --molecules N2        # stretch (KO-02)
    python -m chem.cost_instrumentation --repeats 5 --threads 1
"""

from __future__ import annotations

import argparse
import copy
import datetime as _dt
import json
import math
import multiprocessing as mp
import os
import platform
import statistics
import subprocess
import sys
import time
from importlib import metadata
from pathlib import Path
from typing import Any, Callable

# ---------------------------------------------------------------------------
# Determinant count
# ---------------------------------------------------------------------------


def n_determinants(n_orb: int, n_alpha: int, n_beta: int) -> int:
    """N_det = C(n_orb, n_alpha) * C(n_orb, n_beta) (scope doc formula).

    n_orb is the number of *spatial* orbitals in the space being correlated.
    """
    for name, v in (("n_orb", n_orb), ("n_alpha", n_alpha), ("n_beta", n_beta)):
        if not isinstance(v, int) or v < 0:
            raise ValueError(f"{name} must be a non-negative int, got {v!r}")
    if n_alpha > n_orb or n_beta > n_orb:
        raise ValueError(
            f"more electrons per spin than orbitals: n_orb={n_orb}, "
            f"n_alpha={n_alpha}, n_beta={n_beta}"
        )
    return math.comb(n_orb, n_alpha) * math.comb(n_orb, n_beta)


def n_determinants_for_mol(mol, n_frozen: int = 0) -> dict[str, int]:
    """N_det for a PySCF Mole, optionally with n_frozen doubly-occupied core orbitals.

    Uses mol.nao_nr() as the spatial-orbital count, which equals the MO count
    unless the basis is linearly dependent (not the case for STO-3G H2/LiH).
    """
    n_alpha, n_beta = mol.nelec
    n_orb = mol.nao_nr() - n_frozen
    n_alpha -= n_frozen
    n_beta -= n_frozen
    return {
        "n_orb": n_orb,
        "n_alpha": n_alpha,
        "n_beta": n_beta,
        "n_det": n_determinants(n_orb, n_alpha, n_beta),
    }


# ---------------------------------------------------------------------------
# Memory helpers
# ---------------------------------------------------------------------------

try:
    import resource  # type: ignore

    MEMORY_METHOD = "getrusage_maxrss"
except ImportError:  # Windows
    resource = None
    MEMORY_METHOD = "tracemalloc"

_PROC_STATUS = "/proc/self/status"
if MEMORY_METHOD != "tracemalloc" and sys.platform.startswith("linux") and os.path.exists(_PROC_STATUS):
    # On Linux, ru_maxrss survives fork+exec: a spawned child starts with its
    # parent's high-water mark (e.g. a pytest run that already loaded PySCF and
    # Qiskit), so a smaller allocation in the child never registers. VmHWM is
    # per address space and starts fresh in the child.
    MEMORY_METHOD = "proc_vmhwm"


def _maxrss_mb() -> float:
    """Process high-water-mark RSS in MiB.

    Linux: VmHWM from /proc/self/status (kB). macOS: ru_maxrss (bytes).
    """
    if MEMORY_METHOD == "proc_vmhwm":
        with open(_PROC_STATUS, encoding="ascii") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (1024 * 1024) if sys.platform == "darwin" else rss / 1024


# ---------------------------------------------------------------------------
# Subprocess measurement
# ---------------------------------------------------------------------------
# A "setup" function runs in the child, does all untimed preparation, and
# returns a zero-argument callable. Only that callable is timed. It must be a
# module-level function so it can be pickled into a spawned process.


def _child(setup: Callable[..., Callable[[], Any]], args: tuple, conn) -> None:
    try:
        run = setup(*args)
        if MEMORY_METHOD == "tracemalloc":
            import tracemalloc

            tracemalloc.start()
            t0 = time.perf_counter()
            result = run()
            wall = time.perf_counter() - t0
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            mem = {"peak_mb": peak / 2**20, "delta_mb": peak / 2**20}
        else:
            baseline = _maxrss_mb()
            t0 = time.perf_counter()
            result = run()
            wall = time.perf_counter() - t0
            peak = _maxrss_mb()
            mem = {"peak_mb": peak, "delta_mb": max(0.0, peak - baseline)}
        conn.send({"ok": True, "wall_s": wall, **mem, "result": result})
    except BaseException as exc:  # report, don't hang the parent
        conn.send({"ok": False, "error": f"{type(exc).__name__}: {exc}"})
    finally:
        conn.close()


def profile_call(setup: Callable[..., Callable[[], Any]], args: tuple = (), repeats: int = 3,
                 timeout_s: float = 3600) -> dict[str, Any]:
    """Run setup(*args)() in `repeats` fresh subprocesses; return time/memory summary.

    Use this to time the repo's own functions too, e.g.:

        def _setup_build_h(name, r):
            from chemistry.hamiltonian import build_hamiltonian  # adjust path
            return lambda: _summarise(build_hamiltonian(name, r))
        profile_call(_setup_build_h, ("LiH", 1.6))
    """
    ctx = mp.get_context("spawn")
    runs = []
    for _ in range(repeats):
        parent, child = ctx.Pipe(duplex=False)
        p = ctx.Process(target=_child, args=(setup, args, child))
        p.start()
        child.close()
        if not parent.poll(timeout_s):
            p.kill()
            raise TimeoutError(f"{setup.__name__}{args} exceeded {timeout_s}s")
        msg = parent.recv()
        p.join()
        if not msg["ok"]:
            raise RuntimeError(f"{setup.__name__}{args} failed in subprocess: {msg['error']}")
        runs.append(msg)

    walls = [r["wall_s"] for r in runs]
    return {
        "wall_s_median": statistics.median(walls),
        "wall_s_runs": [round(w, 6) for w in walls],
        "peak_mem_mb": round(statistics.median(r["peak_mb"] for r in runs), 2),
        "mem_delta_mb": round(statistics.median(r["delta_mb"] for r in runs), 2),
        "result": runs[-1]["result"],
    }


# ---------------------------------------------------------------------------
# PySCF stages (pyscf imported lazily, inside the child)
# ---------------------------------------------------------------------------

GEOMETRIES = {
    # Representative bond lengths in Angstrom (near equilibrium, or the preset
    # default). Mirrors chem.chemistry.DEFAULT_BOND_LENGTHS; kept as a literal
    # here so this module still imports without PySCF (tests/test_chemistry.py
    # asserts the two stay in sync). Geometry itself comes from build_molecule.
    "H2": 0.735,
    "LiH": 1.60,
    "H4": 1.0,    # square, side length
    "H6": 1.0,    # linear chain, adjacent spacing
    "N2": 1.098,  # stretch (KO-02)
}


def _chem():
    """chem.chemistry, whether run as `python -m chem.cost_instrumentation`
    (repo root) or as a plain script from inside chem/."""
    try:
        from chem import chemistry
    except ImportError:
        import chemistry  # type: ignore
    return chemistry


def _build_mol(name: str, r: float, basis: str):
    return _chem().build_molecule(name, basis=basis, bond_length=r)


def _converged_rhf(mol):
    """The pipeline's own converged, stability-checked RHF (untimed prerequisite)."""
    return _chem()._run_hf(mol)


def setup_hf(name: str, r: float, basis: str):
    chemistry = _chem()
    mol = _build_mol(name, r, basis)

    def run():
        # Times the full pipeline HF, including the stability check (and the
        # Newton re-solve when RHF starts on a saddle point, e.g. square H4).
        mf = chemistry._run_hf(mol)
        return {"energy_ha": float(mf.e_tot), "converged": bool(mf.converged)}

    return run


def setup_ccsd_t(name: str, r: float, basis: str):
    from pyscf import cc

    mf = _converged_rhf(_build_mol(name, r, basis))  # untimed prerequisite

    def run():
        mycc = cc.CCSD(mf)
        mycc.conv_tol = 1e-9
        mycc.kernel()
        et = mycc.ccsd_t()
        return {"energy_ha": float(mycc.e_tot + et), "converged": bool(mycc.converged)}

    return run


def setup_fci(name: str, r: float, basis: str):
    from pyscf import fci

    mf = _converged_rhf(_build_mol(name, r, basis))  # untimed prerequisite

    def run():
        solver = fci.FCI(mf)
        e, civec = solver.kernel()
        return {"energy_ha": float(e), "ci_vector_size": int(civec.size)}

    return run


STAGES = {"HF": setup_hf, "CCSD(T)": setup_ccsd_t, "FCI": setup_fci}


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------


def _git_commit() -> str | None:
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                       stderr=subprocess.DEVNULL, text=True).strip()
    except Exception:
        return None


def _pkg_version(name: str) -> str | None:
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def machine_info(threads: int) -> dict[str, Any]:
    return {
        "timestamp_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "platform": platform.platform(),
        "processor": platform.processor() or platform.machine(),
        "cpu_count": os.cpu_count(),
        "python": platform.python_version(),
        "pyscf": _pkg_version("pyscf"),
        "numpy": _pkg_version("numpy"),
        "threads": threads,
        "memory_method": MEMORY_METHOD,
        "git_commit": _git_commit(),
    }


def instrument_molecule(name: str, r: float, basis: str, repeats: int) -> dict[str, Any]:
    mol = _build_mol(name, r, basis)  # parent only needs this for orbital counts
    entry: dict[str, Any] = {"bond_length_angstrom": r, "basis": basis,
                             **n_determinants_for_mol(mol), "methods": {}}

    for method, setup in STAGES.items():
        print(f"  {name} {method} ...", flush=True)
        prof = profile_call(setup, (name, r, basis), repeats=repeats)
        result = prof.pop("result")
        entry["methods"][method] = {**prof, **result}

    # Cross-check: the FCI vector PySCF actually allocates should have N_det entries.
    ci_size = entry["methods"]["FCI"].pop("ci_vector_size")
    entry["n_det_fci_vector"] = ci_size
    entry["n_det_matches_fci"] = ci_size == entry["n_det"]
    return entry


DEFAULT_OUT = Path(__file__).resolve().parent / "data" / "classical_costs.json"
DEFAULT_DESCRIPTION = "Classical cost scaling: determinant count, wall time, peak memory"


def merge_report(existing: dict[str, Any] | None, machine: dict[str, Any],
                 measured: dict[str, Any]) -> dict[str, Any]:
    """Fold freshly measured molecule entries into an existing report.

    Entries not in `measured` are returned unchanged (NFR-01: the H2/LiH
    baseline must not move). With no existing report, `machine` becomes the
    top-level block, exactly the original schema. With one, each new entry
    carries its own "machine" block, since timings/memory only compare within
    one machine and memory_method may differ (getrusage vs tracemalloc).
    """
    if existing is None:
        return {"description": DEFAULT_DESCRIPTION, "machine": machine,
                "molecules": dict(measured)}
    report = copy.deepcopy(existing)
    report.setdefault("molecules", {})
    for name, entry in measured.items():
        report["molecules"][name] = {**entry, "machine": machine}
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(DEFAULT_OUT),
                    help="results file; molecules not measured this run are kept as-is")
    ap.add_argument("--basis", default="sto-3g")
    ap.add_argument("--molecules", nargs="+", default=["H4", "H6"], choices=list(GEOMETRIES),
                    help="default H4 H6 (KO-03); add N2 for the stretch molecule (KO-02)")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--threads", type=int, default=1,
                    help="BLAS/OpenMP threads (default 1 for cross-machine comparability)")
    args = ap.parse_args(argv)

    # Must be set before any child imports numpy/pyscf; spawned children inherit it.
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = str(args.threads)

    if MEMORY_METHOD == "tracemalloc":
        print("WARNING: no `resource` module on this OS, so peak memory comes from "
              "tracemalloc, which misses PySCF's C-level allocations and will read far "
              "lower than the getrusage numbers already in the file. Run in WSL/Linux/macOS "
              "for comparable memory figures.", flush=True)

    measured = {}
    for name in args.molecules:
        measured[name] = instrument_molecule(name, GEOMETRIES[name], args.basis, args.repeats)

    out = Path(args.out)
    existing = json.loads(out.read_text()) if out.exists() else None
    report = merge_report(existing, machine_info(args.threads), measured)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")

    print(f"\nwrote {out}")
    for name, m in measured.items():
        print(f"{name}: N_det={m['n_det']} (FCI vector {m['n_det_fci_vector']})")
        for meth, d in m["methods"].items():
            print(f"  {meth:8s} {d['wall_s_median']*1e3:9.2f} ms  "
                  f"peak {d['peak_mem_mb']:8.1f} MB  (+{d['mem_delta_mb']:.1f} MB)  "
                  f"E={d['energy_ha']:.8f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
