# PRD: MoleQule — quantum simulation benchmarked where classical chemistry actually struggles

Version 2.3, Dec 12, 2026. This revises v2.2 (Nov 25, 2026, which rebalanced Phase 2/3 ticket ownership across all five contributors, §12): §4 now describes what Phase 2 actually shipped and its measured results, and §9.1 notes where the saved scan files differ from the target schema (MOLEQ-57, MOLEQ-60). No requirement, gate, or locked decision changes.

> **For agents:** read this file before every task. It is the source of truth for scope, decisions, and what "done" means for each phase. The per-feature write-ups this PRD requires (§13) describe *how* something works; this PRD describes *what* to build and *why*, including the honest-framing rules in §3 that are not optional. To change a locked decision (§3) or the architecture (§8), open a PR that edits this file.

---

## 1. Product

**One-liner:** *MoleQule runs the Variational Quantum Eigensolver (VQE) side by side with the classical methods chemists actually use, and measures where — if anywhere — VQE stays accurate while the trusted classical approximation breaks down.*

**Problem.** Two separate things get conflated in most "quantum chemistry" demos: (1) whether a VQE circuit can reproduce an energy at all, and (2) whether it reproduces an energy *better than the classical method a chemist would otherwise reach for*. Almost every public VQE tutorial does (1) on H₂ and stops — comparing VQE to exact FCI on a system small enough that FCI is also the obvious thing to just run. That's a correctness check, not a result. MoleQule's foundation phase (§4) did exactly that correctness check, deliberately and honestly (see the original PRD's "calibration rig" framing) — and it worked: UCCSD hits chemical accuracy on 100% of the H₂ and LiH bond-length scan. The open question this revision exists to answer is the next one: **does that hold up against a classical method that is known to fail**, not just against exact FCI on an easy molecule?

**Why CCSD(T), specifically.** CCSD(T) is the classical method people actually trust for "gold standard" accuracy on well-behaved molecules — and it is well documented to degrade, sometimes catastrophically, at stretched bonds and strongly correlated geometries (bond-breaking, near-degenerate electronic configurations). It is also **non-variational**: unlike VQE, which by the Rayleigh-Ritz variational principle can never report an energy below the true ground state, CCSD(T) has no such floor — it can overshoot *or* undershoot FCI, and in the strongly correlated regime the literature reports exactly that kind of unphysical behavior (sources in §16). If VQE stays close to FCI in a regime where CCSD(T) visibly comes apart, that is a real, measurable result about algorithm accuracy. **It is not a hardware-advantage result** — see the locked decision on framing in §3 — because every molecule in this phase is still small enough that exact FCI is cheap to compute directly (§3, §4.3). The value is in comparing VQE's error curve to CCSD(T)'s error curve, both against the same FCI reference, across a bond-length scan that actually crosses into the regime CCSD(T) is known to struggle with.

**Why this is still a "value" story, honestly.** The literature is blunt about where things actually stand: a Nov 2025 cross-institution perspective defines *quantum utility* as reliable, validated quantum computation on a domain-relevant task at a scale beyond brute-force classical methods, and places that regime at 25–100 *logical* qubits — resources nobody has today (Alexeev, Batista, et al., [arXiv:2506.19337](https://arxiv.org/abs/2506.19337)). No public result has yet shown quantum hardware beating CCSD(T) on accuracy for a real strongly correlated molecule; the benchmark systems proposed for exactly that comparison (N₂ bond-breaking, FeS, [2Fe-2S], U₂) were only published in January 2026 ([arXiv:2601.10813](https://arxiv.org/abs/2601.10813)). Against that backdrop, this project's honest contribution — a clean, *measured* crossover between where CCSD(T) still works and where it breaks, with VQE run side by side on the same simulator — is a genuinely rare thing to show, even without hardware. The CTS story isn't "we beat a classical computer"; it's "we measured, and can show you, exactly where the best classical approximation chemists use today starts to lie to you." That's what Phase 2's visualization layer (§2, EP-5) exists to put on screen — flashy *and* true.

**Why now.** The foundation phase (§4) proved the pipeline is correct end-to-end — Hamiltonian construction, qubit mapping, ansatz choice, optimizer, classical references — on two molecules that were never going to show a gap (LiH's CCSD(T) is already near-exact at equilibrium and only mildly worse stretched). That pipeline is now general enough (arbitrary closed-shell molecule, size-agnostic qubit mapping — see §4.1) to point at harder geometries without new infrastructure. The honest next step is to point it there.

---

## 2. Scope

**Priorities.** Phase 1 (done — §4) built and validated the pipeline on H₂/LiH. **Phase 2** (this revision's focus) is the strong-correlation benchmark: CCSD(T) vs. VQE vs. FCI across bond-length scans that cross into strongly correlated geometries, on molecules still small enough to simulate and still small enough for FCI to be the referee. **Phase 3** is hardware-readiness: noise modeling, qubit-reduction, and a real-QPU run — the parts of the original roadmap (§6 of the prior PRD) that only make sense to pursue once Phase 2 has established *where* VQE's accuracy advantage (if any) actually shows up. Nothing here is dated; a phase ends when its gates (§11) pass.

**In scope — Phase 2**
- Three new benchmark molecules, chosen to stay simulable while reaching strong correlation: **square H₄** (8 qubits), **linear H₆ chain** (12 qubits — same register size as the existing LiH scan, so circuit-cost numbers are directly comparable), and **N₂** (20 qubits — heavier, included as stretch within the phase, see below).
- A bond-length (or ring-side-length, for H₄) scan per molecule that runs well past each system's equilibrium geometry into the stretched/near-dissociation region where CCSD(T) is reported to fail.
- CCSD(T) and FCI references at every scanned point (reusing `chem/chemistry.py`'s `classical_references()`, which already returns both), plus the existing UCCSD VQE pipeline (`quantum/scripts/run_scan.py`) extended to the new molecules.
- A **CCSD(T)-vs-VQE-vs-FCI comparison report**: for every scanned point, VQE's error against FCI side by side with CCSD(T)'s error against FCI, plotted across the bond-length axis per molecule.
- Re-running the **existing H₂/LiH scan data** through the same comparison (CCSD(T) is already computed for both in `chem/data/classical_scan_results.json` — this costs nothing new) as a calibration check: both are expected to show little or no VQE/CCSD(T) gap, because neither stretches far enough into strong correlation. That expected non-result is reported, not discarded — it's what tells the reader where the gap in H₄/H₆/N₂ (if any) actually comes from.
- A decision gate (§11, Gate P2-3) on whether standard UCCSD itself holds up at these geometries. The literature is explicit that it may not (§16) — single-reference UCCSD is reported to degrade under the same strong correlation that breaks CCSD(T), for the same underlying reason (a single Hartree-Fock reference stops being a good starting point). If UCCSD fails to reach chemical accuracy on a defined fraction of the H₄/H₆ scan points, build a minimal **ADAPT-VQE** ansatz (FR-33) as the fallback, rather than continuing to hand-tune UCCSD or declare the benchmark a wash.
- An **interactive visualization layer** (new in v2.1 — EP-5, FR-39–44) that turns the scan and comparison JSON this phase already produces into a live dashboard: per-molecule potential-energy curves, the VQE-vs-CCSD(T) accuracy-gap headline chart (with the honest-framing `note` rendered on-chart, not just in the JSON), an optimizer-convergence/circuit-cost view, and a 3D molecule + ansatz-circuit view. This is core Phase 2 scope, not stretch — the CTS presentation is as much a part of "done" for this phase as the benchmark result itself.

**Non-goals — Phase 2**
- No claim of quantum hardware advantage. See the locked decision in §3 — this phase is entirely about algorithm accuracy on a classical simulator.
- No noise modeling, no real-hardware run, no qubit-reduction technique (parity/two-qubit reduction). These are Phase 3 (§2 below) and depend on knowing which molecules are worth spending hardware time on.
- No basis set beyond STO-3G. Changing basis is an orthogonal scaling axis from strong correlation; mixing the two variables makes the comparison harder to read, not more informative.
- No new molecules beyond H₄/H₆/N₂ this phase, however tempting — three systems, cleanly compared against the existing H₂/LiH baseline, is a complete result; a longer molecule list without a clear answer on any of them is not.
- No chart, dashboard view, slide, or live-demo talking point may imply quantum hardware advantage, exactly like the data and docs it's drawn from (§3's new locked decision, NFR-07) — "flashy" is a rendering choice, never a license to drop the caveat.

**In scope — Phase 3 (hardware-readiness)**
- `qiskit-aer` noise models calibrated to published device error rates, run against whichever Phase 2 molecules showed a real VQE/CCSD(T) gap.
- A validated run on real quantum hardware (even H₂ or LiH, as a credibility milestone — see the prior PRD's roadmap item 3).
- Qubit-reduction techniques (symmetry-based / parity reduction, active-space selection) to push past whatever qubit ceiling Phase 2 hits.
- CI automation: the full pytest suite (the classical-pipeline tests plus FR-30's VQE/scan tests) running on every pull request instead of manually before merge.

**Non-goals — Phase 3**
- Still no claim of hardware *advantage* over classical methods at these system sizes — Phase 3 is about demonstrating VQE *runs correctly* on noisy hardware, which is a different and separate claim from "is faster/better than classical."
- No production deployment, packaging, or external users. MoleQule stays a research/demo codebase through both phases.

**Stretch (either phase, time-permitting):** the N₂ scan (20 qubits is explicitly the heaviest of the three new molecules — if circuit-optimization time runs short, H₄ and H₆ alone already give two strongly-correlated data points against the H₂/LiH baseline). *(v2.0 also listed a CTS write-up and a runtime/resource dashboard here as stretch; v2.1 promotes both to core scope — see EP-5 / VZ-04 / VZ-06 — because visualization and the CTS presentation are no longer optional polish for this phase.)*

---

## 3. Locked decisions

| Topic | Decision | Why |
|---|---|---|
| What classical baseline this phase races against | **CCSD(T)**, not Hartree-Fock. FCI stays the exact referee for both VQE and CCSD(T). | Beating Hartree-Fock is not a result — HF ignores correlation entirely. CCSD(T) is the method chemists actually trust for "good enough" accuracy; showing VQE holds up where CCSD(T) is known to fail is the real comparison. |
| Benchmark molecules for Phase 2 | Square H₄ (8 qubits), linear H₆ chain (12 qubits), N₂ (20 qubits), STO-3G throughout. Existing H₂/LiH scans are re-used as the "no gap expected" calibration case. | These stay inside what a laptop can simulate (§4.3's classical-cost numbers extend cleanly — see §6) while being large enough, and geometrically strained enough, to reach strong correlation. H₆ matching LiH's 12-qubit register makes circuit-cost comparisons apples-to-apples. |
| Framing — what this phase does and does not claim | This benchmark demonstrates **algorithm accuracy** (does VQE's error stay smaller than CCSD(T)'s error, both against FCI) on a classical simulator. It is explicitly **not** a quantum hardware advantage claim. | FCI itself is cheap at these sizes: N_det = C(n,n↑)·C(n,n↓) is ≈36 for H₄, ≈400 for H₆, and ≈14,400 for N₂/STO-3G (§4.3's formula) — all trivial for direct diagonalization. Any of these molecules could be solved exactly in milliseconds without a quantum circuit at all. Claiming otherwise would misrepresent the result and contradicts the honest-framing stance the foundation-phase PRD already committed to. |
| Ansatz fallback if UCCSD struggles | If UCCSD fails to reach chemical accuracy on a defined share of the H₄/H₆ scan (Gate P2-3, §11), implement **ADAPT-VQE** rather than continuing to hand-tune UCCSD. | The literature is explicit that standard (fixed-form) UCCSD, not just hardware-efficient ansätze, can lose accuracy at strong correlation for the same reason CCSD(T) does — a single-reference starting point stops describing the state well. ADAPT-VQE (Grimsley et al.) is the standard, well-cited fix: it grows the ansatz operator-by-operator from a pool, selected by gradient, instead of committing to a fixed excitation set up front. |
| What a "win" looks like | VQE's |error vs. FCI| stays at or below chemical accuracy (1.6 mHa) — or at least materially below CCSD(T)'s |error vs. FCI| — across the *entire* stretched-bond region of a scan, not just near equilibrium. | A result that only holds near equilibrium is the H₂/LiH result again. The entire point of extending to H₄/H₆/N₂ is the stretched-bond region; a scan that stops at the point things get interesting isn't a scan. |
| Where today's LiH/H₂ results fit in the new report | Keep them in the comparison report as the "expected no-gap" case, computed from data that already exists. | It costs nothing (CCSD(T) and FCI are already in `chem/data/classical_scan_results.json`) and it calibrates the reader: showing *where the gap isn't* is part of showing the method honestly. |
| Basis set | STO-3G for all of Phase 2, no exceptions. | Keeps qubit count (and therefore the engineering effort already built for H₂/LiH) predictable; a larger basis is a second, independent scaling axis that would confound the strong-correlation comparison this phase is testing. |
| Visualization & demo framing (new, v2.1) | Every chart, dashboard view, and live-demo talking point carries the same honest-framing statement (NFR-05) as the underlying JSON row it's drawn from — rendered on-screen, not just present in the data. | A dashboard is still a claim. This is the row that makes "make it flashy" and "no hardware-advantage claim" compatible rather than contradictory: the chart states the real error-vs-FCI numbers for VQE and CCSD(T), in mHa, *and* the honest-framing note, together, in the same view (EP-5, NFR-07). |

---

## 4. Where the project sits today

### 4.1 Architecture, in one paragraph

A classical reference pipeline (`chem/`) builds a molecule in PySCF, runs restricted Hartree-Fock, and from the same converged HF orbitals computes CCSD(T) and exact FCI energies (`chem/chemistry.py`'s `classical_references()`) — so every classical number in this project comes from one consistent HF starting point, never a separate, possibly-inconsistent calculation per method. A parallel quantum pipeline (`quantum/`) takes that same molecule's one- and two-electron integrals, maps them to a qubit Hamiltonian via Jordan-Wigner (`qubit_mapping.py`), builds an ansatz (hardware-efficient `efficient_su2` or chemistry-motivated `UCCSD`, both generalized to any closed-shell molecule's orbital/electron count — not hardcoded to H₂), and optimizes it with SciPy (`L-BFGS-B` with an optional analytic reverse-mode gradient, or `COBYLA`) against a noiseless `StatevectorEstimator`. Both pipelines are size-agnostic by construction: nothing in `build_hamiltonian`, `map_to_qubits`, `hf_occupied_qubits`, or `run_vqe` is specific to H₂ or LiH — which is exactly what makes extending to H₄/H₆/N₂ (§6) an application of the existing pipeline, not a rewrite of it.

### 4.2 What is actually built

As of Dec 12, 2026, Phase 1 and the Phase 2 work (EP-1, EP-2's SN-01–SN-03, EP-3's AA-01/AA-02, EP-5, and FR-30's tests) are merged on `main`. Phase 3 hasn't started, apart from CI.

| Area | What ships today |
|---|---|
| Classical reference pipeline | `build_molecule` (presets + arbitrary custom geometry strings), `build_hamiltonian` (HF orbitals → MO-basis one/two-electron integrals), `classical_references` (HF, CCSD(T), exact FCI from one consistent HF run) |
| Benchmark molecules | Presets and scan grids for H₂, LiH, square H₄ (8 qubits), linear H₆ (12) and N₂ (20), STO-3G (`chem/chemistry.py`, `quantum/scan_config.py`). Classical HF/CCSD(T)/FCI scans exist for all five (`chem/data/classical_scan_results.json`); UCCSD VQE scans for H₂, LiH, H₄ and H₆ (`quantum/data/vqe_bond_scan_results.json`). N₂'s VQE scan is measured-infeasible on this pipeline and isn't run (`docs/strong-correlation-benchmark.md`). |
| Qubit mapping | Jordan-Wigner via qiskit-nature, generalized to `2 × n_orbitals` qubits for any closed-shell molecule; HF-occupied-qubit logic derived from orbital/electron counts, not hardcoded indices |
| Ansatzes | Hardware-efficient `efficient_su2` (HF-state-at-zero-angles construction), chemistry-motivated `UCCSD` (HF reference + single/double excitations, pre-transpiled for fast gradient evaluation), and ADAPT-VQE (`quantum/adapt_vqe.py`, FR-33), built after Gate P2-3 triggered and run on the flagged H₄/H₆ points (`docs/adapt-vqe.md`) |
| VQE runner | `run_vqe`: L-BFGS-B (optional analytic reverse-mode gradient) or COBYLA; configurable multi-start restarts (narrow + wide sampling) or a single deterministic start (`x0`) for HF-anchored ansatzes like UCCSD; restarts run in parallel worker processes |
| Bond-length scanning | `quantum/scripts/run_scan.py` (VQE), `quantum/scripts/run_adapt_scan.py` (ADAPT-VQE) and `chem/run_classical_scan.py` (classical references) — all flag (not silently hide) any point that misses chemical accuracy. VQE scan rows also save the optimizer's `energy_trace_ha`. |
| Comparison report | `quantum/scripts/generate_comparison_report.py` writes `quantum/data/comparison_report.json` (per-point errors vs. FCI and §9.2 summary rows with `gap_observed` and the honest-framing `note`) and one error plot per molecule (FR-32, FR-34) |
| Circuit-cost instrumentation | `scan_config.py`'s `circuit_cost`: qubit count, gate count, two-qubit gate count, depth, in a fixed basis gate set, independent of bond length; saved per molecule in the VQE scan file |
| Classical cost instrumentation | `chem/cost_instrumentation.py`: subprocess-isolated wall-clock timing, peak-RSS memory, determinant counting (`N_det`) for HF/CCSD(T)/FCI; measured for all five molecules (`chem/data/classical_costs.json`) |
| Visualization | `viz/`: a Streamlit dashboard (`streamlit run viz/app.py`) with overview, potential-energy-curve, accuracy-gap, convergence & circuit-cost, and 3D molecule & circuit views, reading only the saved JSON; `python -m viz.export_bundle` builds the offline bundle and slide figures in `viz/bundle/` (FR-39–44, `docs/visualization.md`) |
| Testing | 182 pytest tests, run from the repo root: the classical pipeline, `run_vqe`, the ansatz builders, ADAPT-VQE, the scan scripts' resume/flagging logic, the comparison report and the dashboard (`docs/testing.md`) |
| CI | `.github/workflows/tests.yml` runs the full suite on every pull request and every push to `main` (`docs/ci.md`). Since Dec 25, 2026, `pytest` is a required check on `main`, so a red or out-of-date PR can't merge (Gate H4). |

### 4.3 Current metrics

Measured directly from the repository.

| Metric | Value | What it tells us |
|---|---|---|
| VQE correctness, H₂ (4 qubits) | 12/12 bond-length scan points converged to chemical accuracy; avg. error 3.1 × 10⁻⁹ mHa | Simulator-noise-floor accuracy on the easiest system |
| VQE correctness, LiH (12 qubits) | 11/11 bond-length scan points converged; avg. error 0.025 mHa; avg. 22 iterations | UCCSD holds up across LiH's whole scanned bond-length range, but LiH never stretches far enough to stress CCSD(T) — see §3 |
| UCCSD VQE, square H₄ (8 qubits) | 2/7 scan points within chemical accuracy; max error 20.803 mHa (0.6 Å). ADAPT-VQE recovers none of the 5 flagged points. | Flagged, not dropped. The HF start is a symmetry-protected stationary point that traps both ansätze; 16 random UCCSD restarts reach ≈0 mHa at 0.6 and 0.8 Å (`docs/adapt-vqe.md`) |
| UCCSD VQE, linear H₆ (12 qubits) | 4/7 scan points within chemical accuracy; max error 12.321 mHa (2.0 Å). ADAPT-VQE brings all 3 flagged points under 1.6 mHa (max 1.394 mHa), but only at its 120-operator cap. | UCCSD itself degrades at stretched H₆, as §10's first risk anticipated |
| CCSD(T) vs. VQE, max \|CCSD(T) − FCI\| | H₂ 0.00016, LiH 0.014, H₄ 19.812, H₆ 129.512, N₂ 203.994 mHa | A gap is observed for H₄ and H₆ (largest at 2.0 Å: CCSD(T) 19.648 vs. UCCSD 3.220 mHa for H₄; 129.512 vs. 12.321 mHa for H₆), none for H₂/LiH, and N₂ is unknown (no VQE). VQE isn't better everywhere: H₄'s worst UCCSD error, at 0.6 Å, is larger than CCSD(T)'s worst. All errors are against exact FCI on a noiseless simulator: algorithm accuracy, not hardware advantage (§3). |
| Classical determinant counts (STO-3G) | H₂: 4. LiH: 225. H₄ (square): 36. H₆ (linear): 400. N₂: 14,400. Measured (`chem/data/classical_costs.json`); FCI median wall-clock 0.0004 s, 0.013 s, 0.0067 s, 0.048 s and 0.14 s respectively. | All five stay trivial for exact FCI — the measured basis (NFR-06) for the locked decision in §3 |
| Automated tests | 182, all passing (`pytest` from the repo root), including the VQE/scan regression tests FR-30 asked for | CI runs them on every pull request, and they must pass before merging (Gate H4) |
| Qubit mapping ceiling exercised so far | 12 (LiH, H₆). N₂ (20 qubits) builds, but one noiseless UCCSD energy evaluation takes about 120 s, so its VQE scan is measured-infeasible. | The ceiling Phase 3's qubit reduction (FR-37) targets |
| Simulation backend | Noiseless statevector (`StatevectorEstimator`) | No hardware noise modeled — Phase 3's starting point, not Phase 2's |

### 4.4 What's still missing (the gap §6–§11 close)

- No noise model (FR-35), no real-hardware run (FR-36) and no qubit-reduction technique (FR-37): Phase 3 hasn't started.
- Gate H4's acceptance check: `pytest` is a required check on `main`, but the throwaway failing PR that proves a red run blocks merging hasn't been done yet (`docs/ci.md`).
- No VQE result for N₂, so Gate P2-4 (stretch) doesn't pass. The options (an active-space or frozen-core N₂, or N₂ classical-only for good) are a team decision recorded in `docs/strong-correlation-benchmark.md`.
- H₄ stays flagged under both UCCSD and ADAPT-VQE from the HF start (`docs/adapt-vqe.md`).

---

## 5. Research workflows

**5.1 Today (H₂/LiH calibration) — unchanged by this revision**
1. Build a molecule and its Hamiltonian (`chem/chemistry.py`). 2. Map to qubits (Jordan-Wigner). 3. Build a UCCSD ansatz sized to that molecule. 4. Run VQE (`run_vqe`, L-BFGS-B + analytic gradient). 5. Compare to HF/CCSD(T)/FCI computed from the same HF run. 6. Record the result, flagging (not hiding) anything short of chemical accuracy.

**5.2 New: strong-correlation benchmark (Phase 2)**
1. Define the H₄ (square), H₆ (linear chain), and N₂ (diatomic) geometries and their scan grids (FR-31), reaching well past each system's equilibrium point into the stretched-bond region.
2. Run the existing classical-reference scan (`chem/run_classical_scan.py`, extended) across each grid — HF, CCSD(T), FCI from one consistent HF run per point.
3. Run the existing VQE scan (`quantum/scripts/run_scan.py`, extended) with UCCSD across the same grid.
4. Generate the comparison report (FR-32): per molecule, per bond length, |VQE − FCI| plotted against |CCSD(T) − FCI|.
5. At Gate P2-3 (§11), decide — from the data, not a guess — whether UCCSD needs the ADAPT-VQE fallback (FR-33) on any molecule.
6. Write up the result (`docs/strong-correlation-benchmark.md`, §13) with the honest framing from §3 stated explicitly, not left implicit.

**5.3 New: ADAPT-VQE fallback (Phase 2, conditional on Gate P2-3)**
1. If triggered, build a minimal ADAPT-VQE loop: an operator pool (single/double excitations, same space UCCSD draws from), gradient-based operator selection, grown one operator at a time until convergence or a pool-exhaustion/iteration cap.
2. Re-run only the molecule(s)/points that failed under UCCSD.
3. Report both ansatzes' results side by side in the same comparison report — this is itself a finding (which molecules needed the adaptive ansatz, and at what bond lengths), not just a fix to hide.

**5.4 New: hardware-readiness (Phase 3)**
1. Take whichever Phase 2 molecule(s) showed a genuine VQE/CCSD(T) accuracy gap. 2. Re-run under a `qiskit-aer` noise model calibrated to a published device's error rates. 3. Measure how much of the noiseless advantage survives. 4. If a real-QPU run is secured, repeat on hardware for at least the smallest viable system (likely H₂ or LiH, as a credibility milestone, not the strongly correlated systems — those are expected to need Phase 3's qubit-reduction work first).

**5.5 New: visualization & CTS demo (Phase 2, EP-5)**
1. Stand up the dashboard scaffold (VZ-01) against today's existing H₂/LiH JSON — don't wait on the new molecules to start.
2. Build the per-molecule potential-energy-curve view (VZ-02) and the VQE-vs-CCSD(T) accuracy-gap headline chart (VZ-03) once SN-02's comparison report exists, rendering its `note` field (§9.2) directly on the chart, not in a tooltip someone can miss.
3. Build the optimizer-convergence/circuit-cost view (VZ-04) and the 3D molecule + ansatz-circuit view (VZ-05) from data the pipeline already produces — no new computation, only new rendering.
4. Package an offline, precomputed demo bundle and a matching static figure set for the slide deck (VZ-06); write `docs/visualization.md`.
5. Rehearse the live demo before CTS against the offline bundle, not a live recompute (NFR-08).

---

## 6. Functional requirements

Areas: CHEM = classical reference pipeline, QC = quantum circuit/VQE pipeline, BENCH = benchmark/comparison tooling, VIZ = interactive visualization/demo layer, OPS = tests/CI/tooling.

| ID | Requirement | Phase | Area |
|---|---|---|---|
| FR-01…13 | *(existing, see §4.2)* — molecule/Hamiltonian construction, classical references, Jordan-Wigner mapping, `efficient_su2`/UCCSD ansatzes, VQE runner (restarts, analytic gradient, parallel workers), bond-length scan scripts, circuit/classical cost instrumentation, pytest suite. | Shipped | CHEM/QC |
| FR-30 | A pytest (or equivalent) regression suite covers `run_vqe`, the ansatz builders, and the scan scripts' resume/flagging logic — not just the classical pipeline. | Phase 2 | OPS |
| FR-31 | Geometry + bond-length-grid definitions exist for square H₄, linear H₆, and N₂ (STO-3G), each spanning from near-equilibrium out past the point CCSD(T) is expected to visibly degrade, following the pattern of the existing `BOND_LENGTHS`/`SCAN_LENGTHS` dicts in `scan_config.py`/`run_classical_scan.py`. | Phase 2 | CHEM |
| FR-32 | A comparison report/plot generator produces, per molecule and per scanned point, VQE's error vs. FCI alongside CCSD(T)'s error vs. FCI, reusing the existing classical-scan and VQE-scan JSON outputs rather than recomputing anything already saved. | Phase 2 | BENCH |
| FR-33 | An ADAPT-VQE ansatz (operator pool of single/double excitations, gradient-based operator selection) exists as a selectable alternative to UCCSD in the VQE scan script, built only if Gate P2-3 (§11) triggers it. | Phase 2 | QC |
| FR-34 | The comparison report (FR-32) explicitly states, for every molecule included, whether that molecule shows a meaningful VQE/CCSD(T) accuracy gap — including stating plainly when it does *not* (the H₂/LiH case), per the locked decision in §3. | Phase 2 | BENCH |
| FR-35 | A `qiskit-aer` noise model calibrated to a stated, cited device error-rate profile can be substituted for the noiseless `StatevectorEstimator` in `run_vqe`, with results tagged by which backend produced them. | Phase 3 | QC |
| FR-36 | A validated run against real quantum hardware exists for at least one molecule, with results recorded alongside (not replacing) the noiseless-simulator results for the same molecule. | Phase 3 | QC |
| FR-37 | A qubit-reduction technique (symmetry/parity-based, or active-space selection) is implemented and benchmarked against the un-reduced qubit count on at least one Phase 2 molecule. | Phase 3 | QC |
| FR-38 | The pytest suite (FR-30 and existing) runs automatically in CI on every pull request. | Phase 3 | OPS |
| FR-39 | A visualization app (`viz/`) loads the existing classical-scan, VQE-scan, and comparison-report JSON outputs with no recomputation, and renders a per-molecule, per-ansatz navigable view. | Phase 2 | VIZ |
| FR-40 | A potential-energy-curve view plots HF, CCSD(T), FCI, and VQE energies against bond length (or ring-side length) for every scanned molecule, with a slider/selector over scan points. | Phase 2 | VIZ |
| FR-41 | An accuracy-gap headline view plots `\|VQE − FCI\|` against `\|CCSD(T) − FCI\|` per molecule (reusing FR-32/FR-34's comparison-report rows) and renders that row's honest-framing `note` field (§9.2) directly on the chart, not only in the underlying data. | Phase 2 | VIZ |
| FR-42 | A convergence/circuit-cost view plots the VQE optimizer's iteration-by-iteration energy trace alongside `circuit_cost()`'s gate-count/depth/qubit-count figures for the same run. | Phase 2 | VIZ |
| FR-43 | A 3D molecule-geometry view (synced to the bond-length selector) and an ansatz circuit-diagram view are shown side by side for the molecule/point currently selected. | Phase 2 | VIZ |
| FR-44 | An offline, precomputed demo bundle of the dashboard (no live PySCF/Qiskit call required) exists, plus a static figure export matching the dashboard's charts for the slide deck. | Phase 2 | VIZ |

---

## 7. Non-functional requirements

All of these are targets; measure them, the same way the existing cost-instrumentation scripts already measure runtime and memory.

| ID | Requirement |
|---|---|
| NFR-01 | No change to this phase's work may alter an existing H₂/LiH scan result (`vqe_bond_scan_results.json`, `classical_scan_results.json`) unless the change is itself a documented bug fix; the foundation-phase numbers in §4.3 are a regression baseline, not just history. |
| NFR-02 | Every new scan point, like every existing one, is **flagged** (not silently dropped or asserted away) when it misses chemical accuracy — the pattern `run_scan.py` already follows stays mandatory for H₄/H₆/N₂. |
| NFR-03 | Every reported comparison (FR-32, FR-34) states the exact tolerance used (chemical accuracy, 1.6 mHa, unless a specific figure states otherwise) and the FCI reference it was measured against — no bare "VQE was more accurate" claim without the numbers next to it. |
| NFR-04 | Every scan run records its random seed(s) (where applicable) and optimizer settings, so any reported result can be regenerated exactly — extending the existing `scan_config.py` convention of named, shared seeds. |
| NFR-05 | No result in this project's reports, plots, or docs may be worded in a way that implies quantum hardware advantage during Phase 2 — see the locked framing decision in §3. This is a wording/review requirement, not a code requirement, but it blocks merge the same way a failing test would. |
| NFR-06 | New molecules' classical reference costs (HF/CCSD(T)/FCI wall-clock, peak memory, `N_det`) are captured with the existing `chem/cost_instrumentation.py` harness before any VQE comparison is reported, so the "FCI is cheap here" claim in §3 is a measured number, not an estimate. |
| NFR-07 | Every visualization that reports an energy comparison carries the same honest-framing note (NFR-05) and tolerance/reference statement (NFR-03) its underlying data row carries — a chart is not exempt from the honest-framing contract because it's "just a visual." |
| NFR-08 | The dashboard (EP-5) runs fully offline against precomputed JSON — no live PySCF/Qiskit recompute required to demo it — so a conference presentation never depends on live run time, a laptop's performance, or network access under pressure. |

---

## 8. Architecture (target, end of Phase 2)

```mermaid
flowchart LR
  subgraph Classical["chem/ -- classical reference pipeline"]
    MOL["build_molecule()\nH2, LiH, H4(square), H6(chain), N2"]
    HAM["build_hamiltonian()\nHF orbitals -> MO integrals"]
    REF["classical_references()\nHF, CCSD(T), FCI"]
    COST["cost_instrumentation.py\ntime / memory / N_det"]
  end
  subgraph Quantum["quantum/ -- VQE pipeline"]
    MAP["map_to_qubits()\nJordan-Wigner"]
    ANS["Ansatz:\nUCCSD (default)\nADAPT-VQE (fallback, FR-33)"]
    VQE["run_vqe()\nL-BFGS-B + analytic grad\n/ COBYLA"]
    CIRC["circuit_cost()\ngates / depth / qubits"]
  end
  subgraph Bench["Benchmark / comparison (new, Phase 2)"]
    SCAN["scripts/run_scan.py (extended)\nH2, LiH, H4, H6, N2"]
    CMP["Comparison report (FR-32)\n|VQE-FCI| vs |CCSDT-FCI|"]
  end
  subgraph Viz["viz/ -- interactive visualization & demo (new, Phase 2, EP-5)"]
    DASH["Dashboard app\nPES view / accuracy-gap view\nconvergence+circuit-cost view\n3D molecule + ansatz-circuit view"]
    BUNDLE["Offline demo bundle (FR-44)\n+ static figure export for slides"]
  end
  subgraph Phase3["Phase 3 -- hardware-readiness"]
    NOISE["qiskit-aer noise model (FR-35)"]
    QPU["Real-hardware run (FR-36)"]
    REDUCE["Qubit reduction (FR-37)"]
  end
  MOL --> HAM --> REF
  HAM --> MAP --> ANS --> VQE
  REF --> COST
  ANS --> CIRC
  VQE --> SCAN
  REF --> SCAN
  SCAN --> CMP
  CMP --> DASH
  SCAN --> DASH
  CIRC --> DASH
  DASH --> BUNDLE
  VQE -.-> NOISE -.-> QPU
  CIRC -.-> REDUCE
```

Compared to today: the classical and quantum pipelines are unchanged in kind, only in which molecules they're pointed at; **Bench** is new — it's the comparison layer that turns two parallel sets of scan results into the actual claim this phase makes; **Viz** is new in v2.1 — it's the presentation layer that turns Bench's and the scan scripts' existing JSON into something a CTS audience can actually look at, without recomputing or restating anything; **Phase 3** boxes (dashed) are explicitly downstream of Phase 2's result, not parallel to it — which noise model or hardware run is worth running depends on which Phase 2 molecule showed a real gap.

---

## 9. Result/data schema deltas

Builds on the existing JSON shapes in `quantum/data/vqe_bond_scan_results.json` and `chem/data/classical_scan_results.json`; only additions are shown.

### 9.1 Extended scan point (both classical and VQE scan outputs)

```json
{
  "molecule": "H6",
  "geometry_kind": "linear_chain",
  "bond_length_angstrom": 2.0,
  "ansatz": "uccsd",
  "n_qubits": 12,
  "hf_energy_ha": -3.1224,
  "ccsd_t_energy_ha": -3.2008,
  "exact_energy_ha": -3.2231,
  "vqe_energy_ha": -3.2229,
  "vqe_error_mha": 0.21,
  "ccsd_t_error_mha": 22.3,
  "converged": true
}
```
- `geometry_kind`: `"diatomic"` (H₂, LiH, N₂) or `"linear_chain"` (H₆) or `"square"` (H₄) — lets the comparison report (FR-32) group and label plots correctly without re-deriving it from the molecule name.
- `ansatz`: `"uccsd"` or `"adapt_vqe"` (only populated once FR-33 exists) — every scan point states which ansatz produced it.
- `vqe_error_mha` / `ccsd_t_error_mha`: both always computed against the same `exact_energy_ha` on the same row, so the FR-32 comparison never has to join across files to compare apples to apples.

**What the saved files actually hold (v2.3, MOLEQ-60).** The shape above is the target. `quantum/data/comparison_report.json`'s `points` follow it, with `vqe_converged`/`ccsd_t_converged` in place of a single `converged` and extra `adapt_vqe_*` fields. The raw scan files keep their older shape:
- `quantum/data/vqe_bond_scan_results.json`: every row stores `final_energy`, `exact_energy` and `error_ha` (all in Ha) rather than `vqe_energy_ha`, `exact_energy_ha` and `vqe_error_mha`. Rows carry `ansatz` and `geometry_kind`, except the 19 original H₂/LiH rows, which predate those fields: they are covered by the file-level `"ansatz": "uccsd"`, and both molecules are `"diatomic"`.
- `chem/data/classical_scan_results.json` is keyed by molecule; its 16 original H₂/LiH rows have no `molecule` or `geometry_kind` field.
- Readers fill the gaps with those defaults (`viz/data.py`, `quantum/scripts/generate_comparison_report.py`). The legacy rows are deliberately not backfilled, so the H₂/LiH data stays byte-for-byte unchanged (NFR-01). New rows carry `ansatz` and `geometry_kind` per row.

### 9.2 Comparison report summary (new, FR-32/FR-34)

```json
{
  "molecule": "H6",
  "gap_observed": true,
  "max_ccsd_t_error_mha": 41.7,
  "max_vqe_error_mha": 1.1,
  "bond_length_of_max_gap_angstrom": 2.6,
  "n_det_fci": 400,
  "note": "FCI solved directly in <1s; this demonstrates algorithm accuracy, not hardware advantage (see PRD §3)."
}
```
- `gap_observed`: boolean, stated explicitly per molecule — the H₂/LiH calibration case is reported with `gap_observed: false`, not omitted.
- `note`: the honest-framing statement from §3/NFR-05 is a **required field**, not prose added after the fact — a PR that adds a summary row without it should fail review.

### 9.3 Dashboard input contract (new, FR-39)

No new schema. The visualization layer (EP-5) reads the exact JSON shapes in §9.1/§9.2 unchanged, including the `note` field, which it renders on-screen rather than re-deriving. If a view needs a field the data doesn't have yet, that's a bug in the upstream scan/report script to fix there — not a reason to grow a second, possibly-inconsistent data path feeding the dashboard.

---

## 10. Risks

| Risk | Mitigation |
|---|---|
| UCCSD itself degrades at strong correlation, same as CCSD(T), erasing the comparison's interest. | This is treated as an expected possible outcome, not a failure — Gate P2-3 (§11) and the ADAPT-VQE fallback (FR-33) exist specifically for this case, and "UCCSD also struggles here" is itself reported as a finding (§3's "what a win looks like" + FR-34), not hidden. |
| N₂ (20 qubits) pushes past what the current VQE pipeline can optimize in reasonable wall-clock time. | N₂ is explicitly stretch (§2) — H₄ and H₆ alone already test the strong-correlation hypothesis against two system sizes; N₂ is additive, not load-bearing for Phase 2's core claim. |
| A reader (or the project itself) overstates the result as quantum advantage once a real VQE/CCSD(T) gap is found. | NFR-05 and the required `note` field (§9.2) make the honest-framing statement a structural part of every report, not a disclaimer that can be dropped under deadline pressure. |
| Classical methods (DMRG, selected-CI) keep closing whatever gap this phase finds, the same risk the foundation-phase PRD already flagged for the long-run "crossover point." | Unchanged from the prior PRD: the comparison is re-benchmarked as classical methods improve, and the claim stays scoped to "CCSD(T), as commonly used, at this system size" rather than "no classical method could ever do this." |
| Barren plateaus or optimizer stalling at H₆/N₂'s larger parameter counts (UCCSD's parameter count grows with excitation-operator count, not just qubit count). | Carried over from the foundation-phase PRD's risk list — this needs to be measured on the new molecules, not assumed safe because it held at LiH's 12 qubits. |
| A flashy chart buries the honest-framing caveat (small footnote, easy to miss on a conference monitor) even though the underlying JSON has it. | NFR-07 requires the `note` field rendered directly on the chart (FR-41), reviewed and blocking merge the same way NFR-05 already does for wording. |
| The live demo breaks at CTS — missing dependency, slow cold start, no network — because it was only ever run on a dev machine. | NFR-08 requires an offline, precomputed demo bundle (FR-44); VZ-06 is rehearsed against that bundle before the event, not against a live recompute. |

---

## 11. Roadmap and gates

Two phases from here. Phase 3 starts once Phase 2's gates pass — not on a fixed date.

### Phase 2 — Strong-correlation benchmark
- FR-30 through FR-34 (VQE-pipeline tests, H₄/H₆/N₂ geometry + scan definitions, comparison report, honest-framing fields, conditional ADAPT-VQE).
- **Gate P2-1:** H₄ and H₆ bond-length (or ring-side-length) scans run end-to-end through both the classical (HF/CCSD(T)/FCI) and VQE (UCCSD) pipelines, with every point either converged or explicitly flagged — no silent failures.
- **Gate P2-2:** The comparison report (FR-32/FR-34) exists and states, per molecule, whether a VQE/CCSD(T) gap was observed, with the honest-framing note (§9.2) present on every row.
- **Gate P2-3 (decision gate):** if UCCSD misses chemical accuracy on more than a defined share of H₄/H₆ scan points (team sets the exact threshold before running the scan, so it isn't picked after seeing the data), ADAPT-VQE (FR-33) is built and the affected points are re-run under it before the phase is called done.
- **Gate P2-4 (stretch):** N₂'s 20-qubit scan completes under the same rules as Gate P2-1.
- **Gate P2-5:** The dashboard (EP-5) renders every Phase 2 molecule's comparison — including H₂/LiH's `gap_observed: false` calibration case — with its honest-framing `note` visible on-chart, runs standalone from precomputed JSON with no live recompute, and a matching static figure set exists for the slide deck.

### Phase 3 — Hardware-readiness
- FR-35–38 (noise modeling, real-hardware run, qubit reduction, CI).
- **Gate H1:** A noise model calibrated to a cited, real device error-rate profile reproduces a measurably different (and reported, not just assumed) accuracy curve from the noiseless result on the Phase-2 molecule that showed the largest VQE/CCSD(T) gap.
- **Gate H2:** A real-QPU run completes for at least one molecule, with its result recorded alongside — not instead of — the matching noiseless-simulator result.
- **Gate H3:** A qubit-reduction technique is benchmarked on at least one Phase 2 molecule and its qubit-count/accuracy trade-off is reported.
- **Gate H4:** CI runs the full pytest suite (FR-30's tests plus the classical-pipeline tests) on every pull request, red/green, blocking merge on failure.

---

## 12. Ownership

MoleQule is a small team project (contributors to date: Ahsan Raja, Kareem Aljazairi, Khadigha Osman, Liza Mehrali, Sanad Nassar), built for the Canadian Tech Summit. Area ownership to date, from commit history:

| Area | Primary contributors so far |
|---|---|
| `chem/` (classical reference pipeline, cost instrumentation) | Liza Mehrali, Khadigha Osman |
| `quantum/` (qubit mapping, VQE runner, ansatz/optimizer comparisons, scans) | Ahsan Raja, Sanad Nassar, Kareem Aljazairi |
| `tests/` (pytest suite) | Liza Mehrali |
| `viz/` (interactive dashboard, CTS demo packaging — new, v2.1) | Khadigha Osman, Liza Mehrali, Sanad Nassar, Kareem Aljazairi |

The table above is legacy area ownership (who's touched each directory historically, per `git log`) — it is no longer a 1:1 map to who owns which Phase 2/3 ticket. **v2.2 rebalances Phase 2/3 ticket ownership across all five contributors**, instead of concentrating it on whoever already owned the area (the v2.1 split above had Sanad and Ahsan absorbing all of EP-5 between them, while Kareem had zero Phase 2 tickets):

| Person | Phase 2/3 tickets | Points* |
|---|---|---|
| Khadigha Osman | KO-02, KO-03, SN-03 | 7 |
| Liza Mehrali | LM-01, LM-02, VZ-04, VZ-06 | 10 |
| Sanad Nassar | SN-01, SN-02, VZ-01, VZ-02, VZ-03, KO-01 | 18 |
| Ahsan Raja | AA-01, AA-02, AA-03 | 12 |
| Kareem Aljazairi | KA-01, SN-04, VZ-05 | 13 |

*Story points (S=2, M=3, L=5), for scale only — not a commitment. See JIRA.md §6/§7 for the full per-ticket breakdown and every cross-person dependency this split creates. There are more of them than the old, area-pure split had — spreading EP-2 and EP-5 across five people instead of two necessarily means more handoffs — and each one is listed explicitly in JIRA.md §7, not discovered mid-sprint.

**Correction (2026-12-07 bug hunt, MOLEQ-62):** the table above states what actually happened, not the original v2.2 plan. KO-01 and VZ-02 were meant to move to Khadigha, but her Jira assignment was never applied, and git history confirms Sanad authored both — so he kept and completed them himself. See docs/JIRA.md §1/§5–§7 for the corresponding fix.

**Phase 2/3 feature ownership is a team decision to be made before work starts**, not assigned by this PRD — unlike a feature with one obvious owner, the strong-correlation benchmark (FR-31/32/34) and the conditional ADAPT-VQE work (FR-33) both touch `chem/` and `quantum/` together, so splitting them cleanly by today's area lines may not be the right call. Whatever split is chosen, record it in `docs/strong-correlation-benchmark.md` (§13) so the next person doesn't have to reconstruct it from `git log`.

---

## 13. Documentation that must exist alongside the code

This PRD says *what* to build and *why*; *how it actually works* goes in its own doc in `docs/`, next to this file, written by whoever builds the feature, in the same PR as the code — continuing the existing project convention (`docs/OPTIMIZER_COMPARISON.md`, `docs/ANSATZ_COMPARISON.md` — moved from `quantum/` in the v2.2 repo restructuring, regenerated by `quantum/scripts/analyze_optimizers.py`/`analyze_results.py`).

| Doc | Covers | Written when |
|---|---|---|
| `docs/strong-correlation-benchmark.md` | H₄/H₆/N₂ geometry and scan-grid definitions, the CCSD(T)-vs-VQE-vs-FCI comparison methodology, and the actual result (gap observed or not, per molecule) | FR-31/32/34 |
| `docs/adapt-vqe.md` | The operator pool, selection criterion, and convergence behavior of the ADAPT-VQE fallback — written only if Gate P2-3 triggers it | FR-33 (conditional) |
| `docs/testing.md` | What the extended pytest suite covers (classical pipeline + VQE/scan pipeline) and how to run it locally and in CI | FR-30, FR-38 |
| `docs/noise-model.md` | Which device error-rate profile was used, how it was calibrated, and how the noisy results compare to the noiseless baseline | FR-35 |
| `docs/hardware-run.md` | How the real-QPU run was configured and executed, and its result alongside the matching simulator result | FR-36 |
| `docs/visualization.md` | Dashboard architecture, which JSON files it reads, how to run it locally and in offline/demo mode, and the CTS rehearsal checklist | FR-39–44 |

If a new feature area isn't on this list by the time it ships, that's a gap in the PR, not something to leave for later.

---

## 14. Agent working rules

- Read §3 (locked decisions) before touching anything in `chem/`, `quantum/`, or a new `bench`-type module — the honest-framing rule is a contract, not a suggestion, and applies to every plot, report, and doc string this phase produces.
- **Be self-documenting.** Every PR that adds or changes a core function creates or updates the matching doc in §13 in the same PR — not a follow-up ticket.
- Never silently drop or "fix" a scan point that misses chemical accuracy — flag it (`converged: false`), the way `run_scan.py` already does. A flagged point is data; a dropped one is a lie by omission.
- Run `pytest` from the repo root before opening a pull request (per `SETUP.md`) — and once FR-30 lands, that includes the VQE/scan pipeline tests, not just the classical ones.
- Never word a result as implying quantum hardware advantage during Phase 2 (NFR-05) — if in doubt, state the exact numbers (error vs. FCI, in mHa) and let them speak, rather than reaching for "quantum wins" language. This binds a dashboard chart or a CTS slide exactly as it binds a doc string (NFR-07) — see the visualization-framing row in §3.
- Don't add a fourth benchmark molecule, a different basis set, or noise modeling mid-Phase-2 without updating this PRD first — §2's non-goals exist to keep the comparison readable, not because those ideas are bad.
- Pin dependency versions (`requirements.txt`); don't commit `.venv`, generated `__pycache__`, or any credentials (not expected in this project, but the rule carries forward regardless).

---

## 15. References

- Alexeev, Batista, et al., "A Perspective on Quantum Computing Applications in Quantum Chemistry Using 25–100 Logical Qubits" (defines *quantum utility*; JCTC 2025) — [arXiv:2506.19337](https://arxiv.org/abs/2506.19337)
- Chemically decisive benchmarks on the path to quantum utility (N₂ bond-breaking, FeS, [2Fe-2S], U₂ benchmark systems; Jan 2026) — [arXiv:2601.10813](https://arxiv.org/abs/2601.10813)
- Fixing the Catastrophic Break-down of Single Reference Coupled Cluster Theory for Strongly Correlated Systems — [arXiv:2304.01703](https://arxiv.org/pdf/2304.01703)
- Addressing Strong Correlation by Approximate Coupled-Pair Methods with Active-Space and Full Treatments of Three-Body Clusters — [arXiv:2111.13787](https://arxiv.org/pdf/2111.13787)
- Grimsley et al., "An adaptive variational algorithm for exact molecular simulations on a quantum computer" (the ADAPT-VQE paper, linear H₆ as its strongly correlated benchmark) — [arXiv:1812.11173](https://arxiv.org/pdf/1812.11173)
- Multi-Reference UCCSD Variational Quantum Algorithm for Molecular Ground State Energies (single-reference UCCSD degrading at stretched H₆) — [arXiv:2408.16523](https://arxiv.org/pdf/2408.16523)
- Symmetry breaking slows convergence of the ADAPT Variational Quantum Eigensolver (H₄ dissociation, UHF/UCCSD symmetry breaking) — [arXiv:2207.03063](https://arxiv.org/pdf/2207.03063)
- Exploring Hilbert space on a budget: benchmark set for strong correlation — [arXiv:2005.11349](https://arxiv.org/pdf/2005.11349)
- Project's own repository: `chem/`, `quantum/`, `tests/`, `SETUP.md`, and the foundation-phase PRD this revises (`git log` for the full history).
