# JIRA.md: Ticket brief for the Jira agent

Companion to **PRD.md** (v2.0). PRD.md is the source of truth for *what* we build. This file lists *who does what* and *how to set up*. Every ticket links back to PRD sections, written as §N.

---

## 0. Instructions for the Jira agent

1. **Connect.** Use the Atlassian connector and find the Jira site and project **`MOLEQ`** (the key already in use — see existing commit messages like `MOLEQ-28`, `MOLEQ-29`). If `MOLEQ` doesn't exist or you can't write to it, stop and ask the human. Don't create a project.
2. **Find the people.** Look up the account IDs of **Ahsan Raja, Kareem Aljazairi, Khadigha Osman, Liza Mehrali, Sanad Nassar** by display name. If a name matches more than one user, or none, stop and ask. Never guess an assignee.
3. **Avoid duplicates.** Before creating any issue, search `project = MOLEQ AND summary ~ "<Ref>"` (for example `"KO-01"`). If it exists, skip it and record the existing key.
4. **Create epics first** (§3), then every ticket in §5 as a **Task** whose parent is its epic.
   - Summary: `<Ref> · <Title>`, for example `KO-01 · H4/H6 geometry and scan-grid definitions`.
   - Assignee: the ticket's owner.
   - Priority: Phase 2 → Highest, Phase 3 → High, stretch → Medium.
   - Labels: the area label, `phase-2`/`phase-3`/`stretch`, and any `gate-*` listed.
   - Story points, if the field exists: S = 2, M = 3, L = 5.
   - Description: use the template below.
5. **Link dependencies.** After every issue exists, add an **"is blocked by"** link for each ID in a ticket's *Blocked by* list. *Soft/conditional deps* go in the description only; don't link them. Pay special attention to the tickets flagged **⚠️ cross-person** in §5 and listed in §7 — these are the only hard blockers between different people's work, and they must be linked correctly so nobody starts blocked work early by accident.
6. **Don't change workflow status.** Everything starts in **To Do**. Sprints already exist on the board (`MOLEQ`, board 1): **Sprint 1** (active, goal = the Phase 2 strong-correlation benchmark) and **Sprint 2** (future, goal = Phase 3 hardware-readiness). Assign every ticket to whichever sprint matches its Phase label — `phase-2` (including `stretch`) → Sprint 1, `phase-3` → Sprint 2 — via `assignToSprint` on create or a sprint move after. Don't create additional sprints; two is the whole plan.
7. **Report back.** Finish with a table of Ref → Jira key → assignee, plus any failures.

**Description template**

```
Ref: <Ref>  ·  PRD: <sections>  ·  Size: <S|M|L>
Soft/conditional deps: <refs or "none">

<Description paragraph(s) from this file>

Acceptance criteria
- [ ] ...

Setup: see JIRA.md §2 (<subsection>) if relevant.
```

---

## 1. Team and areas

**Proposed split for Phase 2/3**, consistent with today's area ownership in PRD §12 (`chem/` vs `quantum/` vs `tests/`). PRD §12 explicitly leaves Phase 2/3 feature assignment as a team decision rather than something this PRD fixes — confirm this split with the team before assigning tickets, and update this table if it changes. Five people, five areas, each owned end to end wherever possible so the strong-correlation benchmark (PRD §2 Phase 2) and hardware-readiness (Phase 3) can move in parallel.

| Person | Area | Area label |
|---|---|---|
| **Khadigha Osman** | Strong-correlation geometries & classical scans (H₄/H₆/N₂, classical cost instrumentation) **+ the N₂ scan+comparison stretch ticket (v2.2 rebalance)** | `area-chem` |
| **Liza Mehrali** | Test coverage for the VQE/scan pipeline, CI wiring **+ the convergence/circuit-cost view and CTS demo packaging (v2.2 rebalance)** | `area-testing`, `area-viz` |
| **Sanad Nassar** | CCSD(T)-vs-VQE-vs-FCI comparison report **+ the dashboard shell, the PES view, and its own headline accuracy-gap chart** (VZ-02/KO-01 were planned to move to Khadigha under the v2.2 rebalance but were never reassigned in Jira, so Sanad completed both himself — confirmed by commit authorship) | `area-benchmark`, `area-chem`, `area-viz` |
| **Ahsan Raja** | ADAPT-VQE fallback, qubit-reduction (unchanged — already a full load on its own) | `area-ansatz` |
| **Kareem Aljazairi** | Noise modeling **+ the real-hardware run and the 3D molecule/circuit viewer, so Phase 2/3 work isn't zero for him (v2.2 rebalance)** | `area-noise`, `area-viz` |

**v2.2 note:** the plan was for every row above to carry roughly the same load (10–13 story points). In practice Khadigha's dropped to 7 and Sanad's rose to 18 once KO-01/VZ-02 stayed with him (PRD §12 has the full corrected table — see its 2026-12-07 correction note, MOLEQ-62). EP-5 is deliberately spread across people rather than concentrated on one or two, and SN-03/SN-04 moved off Sanad for the same reason. §7 below lists every cross-person dependency this creates.

---

## 2. Setup guide

The setup tickets point here.

### 2.1 Accounts

| Account | Who | Purpose | Notes |
|---|---|---|---|
| GitHub (`MoleQule` repo) | All | Code | Already exists; everyone has push access |
| Jira `MOLEQ` | All | Tasks | Already exists (see commit history) |
| IBM Quantum Platform account + API token | Kareem Aljazairi (moved from Sanad, v2.2 rebalance — he now owns SN-04) | Real-QPU run (FR-36) | Phase 3 only — not needed until Gate H1/H2 work starts. Store the token in `.env` (already gitignored), never hardcode it in `quantum/` scripts, never commit it. |

Everything else in Phase 2 runs entirely on a laptop against PySCF/Qiskit's noiseless simulator — no mainframe-style shared training resource, no LLM provider, nothing billed.

### 2.2 Local machine (everyone)

- Follow [SETUP.md](../SETUP.md) top to bottom first — Python 3.10+, a virtual environment, and `pip install -r requirements.txt` are prerequisites for anything in `chem/` or `quantum/`.
  ```bash
  python -m venv .venv
  source .venv/bin/activate
  pip install -r requirements.txt
  ```
- Run `pytest` from the repo root (not from inside `chem/` or `quantum/`) before opening a pull request — this is already the project's rule (SETUP.md §6) and stays true once FR-30 adds VQE/scan-pipeline tests.
- Read [CLAUDE.md](../CLAUDE.md) for the repo layout (`chem/` vs `quantum/` vs `tests/`) before adding new files.
- **No `.env` exists yet.** Phase 3's IBM Quantum API token (FR-36) will be the first one added — when that ticket starts, add it to a local `.env` (gitignored) and document the variable name in this file's §2.3, don't invent more than that.

### 2.3 Environment variables — additions this phase

Nothing is required for Phase 2. As Phase 3 tickets land, add (don't invent more than listed):

```
# Phase 3 -- real-hardware run (SN-04)
IBM_QUANTUM_API_TOKEN=
IBM_QUANTUM_INSTANCE=
```

### 2.4 Read before building

- **Everyone:** [docs/PRD.md](PRD.md) in full, especially §3 (locked decisions — the honest-framing rule is not optional), §6 (functional requirements), §9 (result/data schema — the `note` field in §9.2 is required, not decoration), and §13 (which doc in `docs/` your feature needs).
- **Sanad:** PRD §5.2 (the strong-correlation benchmark workflow) before starting KO-01 or SN-01/02 — the classical and VQE scans have to agree on the same geometry/grid definitions, or the comparison report in §9.2 can't join them correctly.
- **Ahsan:** PRD §11 Gate P2-3 — ADAPT-VQE (AA-02) only gets built if the decision check (AA-01) triggers it from real data, not a guess made before the H₄/H₆ scan finishes.
- **Kareem:** PRD §11 Phase 3 gates before starting KA-01 (noise model) or SN-04 (hardware run, moved to him in v2.2) — both depend on knowing which Phase 2 molecule actually showed a VQE/CCSD(T) gap; don't pick one arbitrarily. Also read PRD §5.5 before starting VZ-05 — it reuses `qubit_mapping.py`'s ansatz builders directly, and VZ-01 (Sanad's dashboard shell) has to exist first.
- **Sanad:** also read PRD §2's new visualization scope and §11 Gate P2-5 before starting VZ-01/VZ-02/VZ-03 — VZ-03 renders your own SN-02 comparison-report JSON verbatim, including the `note` field, so it can't start until SN-02 lands; VZ-02 plots your own KO-01 geometry/classical data.
- **Khadigha:** SN-03 (N₂ scan+comparison, stretch, moved to you in v2.2) extends your own KO-02 geometry but needs Sanad's SN-02 pattern — read PRD §5.2 for that half.
- **Liza:** also read PRD §5.5 before starting VZ-04/VZ-06 (both moved to you in v2.2) — both depend on VZ-01 (Sanad's shell), and VZ-06 additionally needs every other view (VZ-02/VZ-03/VZ-05) finished before it can package the demo.

---

## 3. Epics

| Epic ref | Name | Owner | PRD refs |
|---|---|---|---|
| EP-0 | Test coverage & CI | Liza Mehrali | FR-30, FR-38, Gate H4 |
| EP-1 | Strong-correlation geometries & classical scans | Khadigha Osman (KO-01 completed by Sanad Nassar — see §5) | FR-31, NFR-06, Gate P2-1, Gate P2-4 |
| EP-2 | Comparison report & honest framing | Sanad Nassar (lead), Khadigha Osman (SN-03), Kareem Aljazairi (SN-04) | FR-32, FR-34, FR-36, Gate P2-2, Gate P2-4, Gate H2 |
| EP-3 | ADAPT-VQE fallback & qubit reduction | Ahsan Raja | FR-33, FR-37, Gate P2-3, Gate H3 |
| EP-4 | Noise modeling | Kareem Aljazairi | FR-35, Gate H1 |
| EP-5 | Interactive visualization & CTS demo | Sanad Nassar (lead, VZ-01/VZ-02/VZ-03), Liza Mehrali (VZ-04/VZ-06), Kareem Aljazairi (VZ-05) | FR-39–44, NFR-07, NFR-08, Gate P2-5 |

Epic description: "See PRD.md. Tickets under this epic: `<refs>`."

## 4. Gates

Gates are tracked as labels. A gate passes when every ticket carrying its label is Done and the check below is met (PRD §11).

| Label | Pass condition |
|---|---|
| `gate-P2-1` | H₄ and H₆ scans run end-to-end through both the classical (HF/CCSD(T)/FCI) and VQE (UCCSD) pipelines, with every point either converged or explicitly flagged — no silent failures |
| `gate-P2-2` | The comparison report exists and states, per molecule, whether a VQE/CCSD(T) gap was observed, with the honest-framing `note` field present on every row (PRD §9.2) |
| `gate-P2-3` | The UCCSD-failure threshold (set by the team before the scan runs, not after seeing the data) is checked against the H₄/H₆ results; if it's crossed, ADAPT-VQE is built and the affected points are re-run under it |
| `gate-P2-4` | N₂'s 20-qubit scan completes under the same rules as Gate P2-1 (stretch) |
| `gate-H1` | A noise model calibrated to a cited, real device error-rate profile reproduces a measurably different, reported accuracy curve from the noiseless result on the Phase 2 molecule with the largest gap |
| `gate-H2` | A real-QPU run completes for at least one molecule, recorded alongside — not instead of — the matching noiseless-simulator result |
| `gate-H3` | A qubit-reduction technique is benchmarked on at least one Phase 2 molecule and its qubit-count/accuracy trade-off is reported |
| `gate-H4` | CI runs the full pytest suite (FR-30's tests plus the classical-pipeline tests) on every pull request, red/green, blocking merge on failure |
| `gate-P2-5` | The dashboard renders every Phase 2 molecule's comparison (including H₂/LiH's `gap_observed: false` case) with its honest-framing `note` visible on-chart, runs standalone from precomputed JSON, and a matching static figure set exists for the slide deck |

---

## 5. Tickets

Every ticket's **Blocked by** says exactly what it waits on. Plain refs (e.g. `KO-01`) are same-person, sequencing-only — expected, not a problem. Anything marked **⚠️ cross-person** is a real dependency on someone else's work; these are also summarized in §7.

### EP-0 · Test coverage & CI

#### LM-01 · VQE/scan pipeline regression tests
- **Owner:** Liza Mehrali · **Phase 2** · Size M · Labels: `area-testing`, `phase-2` · Blocked by: none · PRD §6 FR-30
- Cover `run_vqe` (restarts, analytic gradient, parallel workers), the ansatz builders (`build_hf_ansatz`, `build_uccsd_ansatz`), and the scan scripts' resume/flagging logic — today only the classical pipeline (`tests/test_chemistry.py`) has coverage.
- **Acceptance:**
  - [ ] A deliberately-stalled optimizer path is caught by a test, not just observed manually.
  - [ ] A resumed scan run (`--resume`) doesn't re-run or duplicate already-saved points, verified by a test.

#### LM-02 · Wire CI to run the full test suite on every PR
- **Owner:** Liza Mehrali · **Phase 3** · Size S · Labels: `area-testing`, `phase-3`, `gate-H4` · Blocked by: LM-01 · PRD §6 FR-38
- A GitHub Actions workflow running `pytest` from the repo root on every PR, blocking merge on failure.
- **Acceptance:**
  - [ ] A PR with a deliberately broken test is blocked from merging.

### EP-1 · Strong-correlation geometries & classical scans

#### KO-01 · H₄ (square) and H₆ (linear chain) geometry + bond-length grid definitions
- **Owner:** Sanad Nassar (planned for Khadigha Osman under the v2.2 rebalance, but never reassigned in Jira; Sanad completed it himself alongside SN-01 — confirmed by commit authorship, MOLEQ-62) · **Phase 2** · Size M · Labels: `area-chem`, `phase-2`, `gate-P2-1` · Blocked by: none · PRD §6 FR-31, §9.1
- Extend `chem/chemistry.py`'s molecule-building path (and `chem/run_classical_scan.py`'s grid pattern) to square H₄ and a uniform-spacing linear H₆ chain, STO-3G, each grid spanning from near-equilibrium out past the point CCSD(T) is expected to visibly degrade. `classical_references()` must return HF/CCSD(T)/FCI for every new point without changing any existing H₂/LiH result (NFR-01-style regression guarantee).
- **SN-01 (below) is blocked on this ticket (same owner).**
- **Acceptance:**
  - [ ] Every new grid point's energy ordering (`HF ≥ CCSD(T) ≥ FCI`, within numerical tolerance) is checked the way `run_classical_scan.py` already checks it for H₂/LiH.
  - [ ] Existing `classical_scan_results.json` entries for H₂/LiH are byte-for-byte unchanged.

#### KO-02 · N₂ geometry + bond-length grid (stretch)
- **Owner:** Khadigha Osman · **Phase 2, stretch** · Size S · Labels: `area-chem`, `phase-2`, `stretch`, `gate-P2-4` · Blocked by: KO-01 · PRD §6 FR-31, §2
- Same pattern as KO-01, for the N₂ diatomic (20 qubits) — only picked up if H₄/H₆ land with time to spare.
- **Acceptance:**
  - [ ] Grid spans N₂'s equilibrium bond length out to a clearly stretched point, same scan-order convention as `scan_config.py`'s `scan_order()`.

#### KO-03 · Classical cost instrumentation for H₄/H₆/N₂
- **Owner:** Khadigha Osman · **Phase 2** · Size S · Labels: `area-chem`, `phase-2` · Blocked by: KO-01 · PRD §7 NFR-06
- Run `chem/cost_instrumentation.py` against the new molecules: wall-clock, peak memory, and `N_det` for HF/CCSD(T)/FCI. This is the measured basis for the honest-framing claim in PRD §3/§4.3 ("FCI is cheap here") — it must be a real number, not the PRD's projected estimate.
- **Acceptance:**
  - [ ] `chem/data/classical_costs.json` gains H₄/H₆ (and N₂ if KO-02 lands) entries in the same schema as the existing H₂/LiH rows.

### EP-2 · Comparison report & honest framing

#### SN-01 · Extend the VQE bond-length scan to H₄/H₆
- **Owner:** Sanad Nassar · **Phase 2** · Size M · Labels: `area-benchmark`, `phase-2`, `gate-P2-1` · Blocked by: KO-01 (self — Sanad ended up owning both; see KO-01's note) · PRD §6 FR-31 (VQE side), §5.2
- Extend `quantum/scripts/run_scan.py` / `quantum/scan_config.py`'s `BOND_LENGTHS` and `build_point` to H₄/H₆, running the existing UCCSD pipeline unchanged. Flag (don't hide) any point that misses chemical accuracy — same convention the H₂/LiH scan already follows.
- **Acceptance:**
  - [ ] Every H₄/H₆ point appears in `vqe_bond_scan_results.json` with `converged` set correctly; a flagged point still has a saved energy and iteration count, not a missing row.

#### SN-02 · CCSD(T)-vs-VQE-vs-FCI comparison report generator
- **Owner:** Sanad Nassar · **Phase 2** · Size M · Labels: `area-benchmark`, `phase-2`, `gate-P2-2` · Blocked by: SN-01, KO-01 · PRD §6 FR-32, FR-34, §9.2
- Reuses the existing classical-scan and VQE-scan JSON outputs (no recomputation) to produce, per molecule and per point, `|VQE − FCI|` next to `|CCSD(T) − FCI|`. Must include the **existing H₂/LiH data** as the "no gap expected" calibration case (PRD §3's locked decision), and the required `note` field (PRD §9.2) on every summary row — a PR without it should fail review.
- **Acceptance:**
  - [ ] A summary row exists for H₂, LiH, H₄, and H₆, each with `gap_observed` stated explicitly (`true` or `false`, never omitted).
  - [ ] The H₂/LiH rows report `gap_observed: false` and the comparison is not silently dropped just because it's a non-result.

#### SN-03 · N₂ scan + comparison (stretch)
- **Owner:** Khadigha Osman (moved from Sanad, v2.2 rebalance) · **Phase 2, stretch** · Size M · Labels: `area-benchmark`, `area-chem`, `phase-2`, `stretch`, `gate-P2-4` · Blocked by: KO-02 (self) · **⚠️ cross-person: SN-02 (Sanad) — needs his comparison-report generator pattern** · PRD §6 FR-31/32, §2
- Same as SN-01/02, for N₂ — only picked up if H₄/H₆ land with time to spare. Reassigned to Khadigha since she already owns KO-02's N₂ geometry/grid — running the full scan+comparison for the molecule she defined keeps that half of the work with one person.
- **Acceptance:**
  - [ ] N₂ appears in the comparison report with the same fields and honest-framing `note` as every other molecule.

#### SN-04 · Real-hardware VQE run
- **Owner:** Kareem Aljazairi (moved from Sanad, v2.2 rebalance) · **Phase 3** · Size L · Labels: `area-benchmark`, `area-noise`, `phase-3`, `gate-H2` · Blocked by: Phase 2 gates passing (team-level — not a single ticket) · Soft/conditional dep: an IBM Quantum account + token (§2.1, now Kareem's) · PRD §6 FR-36
- Run VQE on real quantum hardware for at least one molecule (likely H₂ or LiH, per PRD §5.4 — a credibility milestone, not the strongly correlated systems, which are expected to need AA-03's qubit reduction first). Record the result alongside, not instead of, the matching noiseless-simulator result. Reassigned to Kareem — running on real, noisy hardware pairs naturally with his noise-modeling work (KA-01/EP-4), and gives him a Phase 3 ticket beyond KA-01 alone.
- **Acceptance:**
  - [ ] The hardware result and the matching simulator result for the same molecule/geometry are both saved and both reported.

### EP-3 · ADAPT-VQE fallback & qubit reduction

#### AA-01 · Decision check: does UCCSD hold chemical accuracy across H₄/H₆?
- **Owner:** Ahsan Raja · **Phase 2** · Size S · Labels: `area-ansatz`, `phase-2`, `gate-P2-3` · **Blocked by: SN-02 ⚠️ cross-person (needs the comparison report's real numbers, not a guess)** · PRD §6 FR-33, §11 Gate P2-3
- The team sets the exact failure-rate threshold **before** this ticket starts (so it isn't picked after seeing the data — PRD §11's explicit instruction). Check SN-02's H₄/H₆ results against that threshold and record the outcome either way, even if it doesn't trigger ADAPT-VQE.
- **Acceptance:**
  - [ ] The threshold used is recorded in `docs/strong-correlation-benchmark.md` (PRD §13) before the check runs, with a timestamp or commit reference proving it predates the result.

#### AA-02 · ADAPT-VQE ansatz implementation (conditional)
- **Owner:** Ahsan Raja · **Phase 2** · Size L · Labels: `area-ansatz`, `phase-2`, `gate-P2-3` · Blocked by: AA-01 — **only created/started if AA-01's check triggers it** · PRD §6 FR-33
- Operator pool of single/double excitations (the same space UCCSD draws from), gradient-based operator selection, grown one operator at a time until convergence or a pool-exhaustion/iteration cap. Re-run only the molecule(s)/points that failed under UCCSD; report both ansatzes side by side in SN-02's comparison report, not as a silent replacement.
- **Acceptance:**
  - [ ] Every re-run point records which ansatz (`uccsd` or `adapt_vqe`) produced it (PRD §9.1).
  - [ ] SN-02's comparison report is updated to show both ansatzes' results for the affected molecule(s).

#### AA-03 · Qubit-reduction technique
- **Owner:** Ahsan Raja · **Phase 3** · Size L · Labels: `area-ansatz`, `phase-3`, `gate-H3` · Blocked by: SN-02 (needs to know which molecule is the qubit-ceiling case worth reducing) · PRD §6 FR-37
- Symmetry/parity-based qubit reduction or active-space selection, benchmarked against the un-reduced qubit count on at least one Phase 2 molecule.
- **Acceptance:**
  - [ ] The qubit-count/accuracy trade-off is reported as numbers (qubits before/after, error before/after), not a qualitative claim.

### EP-4 · Noise modeling

#### KA-01 · `qiskit-aer` noise model calibrated to a cited device profile
- **Owner:** Kareem Aljazairi · **Phase 3** · Size M · Labels: `area-noise`, `phase-3`, `gate-H1` · **Blocked by: SN-02 ⚠️ cross-person (needs to know which Phase 2 molecule showed the real gap, to know what's worth noise-modeling)** · PRD §6 FR-35
- Substitute a `qiskit-aer` noise model, calibrated to a stated and cited real-device error-rate profile, for the noiseless `StatevectorEstimator` in `run_vqe`, on the Phase 2 molecule with the largest observed VQE/CCSD(T) gap. Tag every result by which backend (noiseless vs. noisy) produced it.
- **Acceptance:**
  - [ ] The noisy accuracy curve is reported directly alongside the noiseless curve for the same molecule, not as a separate, hard-to-compare report.
  - [ ] The device error-rate profile used is cited by name/source in `docs/noise-model.md` (PRD §13).

### EP-5 · Interactive visualization & CTS demo (new, v2.1; ownership rebalanced v2.2)

Planned across four of the five people, not concentrated on two, so nobody — Kareem specifically — is left with zero Phase 2 work: **Sanad Nassar** (VZ-01 dashboard shell, VZ-03 headline chart — his own SN-02 data), **Khadigha Osman** (VZ-02 PES view — her own classical data), **Liza Mehrali** (VZ-04 convergence view, VZ-06 CTS packaging — testing-flavored), **Kareem Aljazairi** (VZ-05 3D/circuit viewer). In practice, VZ-02's Jira assignment was never moved off Sanad, so he completed it himself alongside VZ-01/VZ-03 (confirmed by commit authorship, MOLEQ-62) — three of the five within this epic, not four; Khadigha's Phase 2 work is KO-02/KO-03/SN-03 instead, 7 points rather than the planned 13 (PRD §12). All labeled `area-viz` in addition to their existing area label. Core Phase 2 scope, not stretch — PRD §2 v2.1. VZ-03/VZ-04/VZ-05 are cross-person blocked by Sanad's VZ-01 shell; VZ-02 is now same-owner sequencing; VZ-06 is cross-person blocked by the others — see §7.

#### VZ-01 · Dashboard scaffold & data layer
- **Owner:** Sanad Nassar · **Phase 2** · Size M · Labels: `area-benchmark`, `area-viz`, `phase-2` · Blocked by: none · PRD §6 FR-39
- Stand up the `viz/` dashboard app (data-loading layer + navigation shell) against the JSON outputs that already exist today (`chem/data/classical_scan_results.json`, `quantum/data/vqe_bond_scan_results.json`) — no recomputation, no new schema (PRD §9.3). The molecule/ansatz selector works for H₂/LiH immediately; later tickets (VZ-02–05) plug views into this shell, and it should pick up H₄/H₆/N₂ automatically once KO-01/SN-01 land, with no shell changes.
- **Acceptance:**
  - [ ] The app runs standalone and lists every molecule currently present in the scan JSON, without hardcoding H₂/LiH.
  - [ ] Adding a new molecule's rows to the existing JSON files (no code change) makes it selectable in the app.

#### VZ-02 · Potential-energy-curve view (HF / CCSD(T) / FCI / VQE)
- **Owner:** Sanad Nassar (planned for Khadigha Osman under the v2.2 rebalance, but never reassigned in Jira; Sanad completed it himself alongside VZ-01 — confirmed by commit authorship, MOLEQ-62) · **Phase 2** · Size M · Labels: `area-chem`, `area-viz`, `phase-2` · Blocked by: VZ-01 (self) · Soft/conditional dep: SN-01 (H₄/H₆ scan data, for full molecule coverage) · PRD §6 FR-40
- Per-molecule view plotting HF/CCSD(T)/FCI/VQE energy against bond length (ring-side length for H₄), with a slider or point selector matching the existing scan grid. Ships against H₂/LiH today; H₄/H₆/N₂ appear automatically once SN-01/KO-02/SN-03 add their rows to the same JSON shape (PRD §9.1).
- **Acceptance:**
  - [ ] Every curve states which tolerance/reference it's measured against (PRD NFR-03), matching the underlying JSON row.
  - [ ] A flagged (`converged: false`) point is visibly marked on the curve, not silently omitted (PRD NFR-02).

#### VZ-03 · Accuracy-gap headline view
- **Owner:** Sanad Nassar · **Phase 2** · Size M · Labels: `area-benchmark`, `area-viz`, `phase-2`, `gate-P2-5` · Blocked by: VZ-01, SN-02 (same-owner sequencing — needs the comparison report's real `gap_observed`/`note` fields, not a guess) · PRD §6 FR-41, §9.2
- The single most important chart in the project: `|VQE − FCI|` plotted against `|CCSD(T) − FCI|` per molecule, reusing SN-02's comparison-report JSON verbatim. The honest-framing `note` field (PRD §9.2) is rendered directly on the chart — not a tooltip, not a footnote — per the new locked decision in PRD §3. Includes the H₂/LiH `gap_observed: false` calibration case exactly as SN-02 reports it.
- **Acceptance:**
  - [ ] Every molecule's `note` text is visible on-screen without hovering or scrolling, for both `gap_observed: true` and `gap_observed: false` rows.
  - [ ] A screenshot of this view, by itself, could not reasonably be read as a hardware-advantage claim (reviewed against PRD §3/NFR-05 the same way a doc string is).

#### VZ-04 · Optimizer-convergence & circuit-cost view
- **Owner:** Liza Mehrali (moved from Ahsan, v2.2 rebalance) · **Phase 2** · Size M · Labels: `area-testing`, `area-viz`, `phase-2` · **Blocked by: VZ-01 ⚠️ cross-person (Sanad's dashboard shell has to exist before this plugs in)** · Soft/conditional dep: SN-01 (H₄/H₆ runs, for full coverage) · PRD §6 FR-42
- Plots the VQE optimizer's iteration-by-iteration energy trace next to `circuit_cost()`'s gate-count/two-qubit-gate-count/depth/qubit-count figures for the same run, so the audience can see *why* a bigger molecule costs more, not just that it does. Owned by Liza — close to the regression/diagnostics work she already does in LM-01.
- **Acceptance:**
  - [ ] Both UCCSD and (if AA-02 lands) ADAPT-VQE runs for the same molecule/point can be compared side by side.
  - [ ] Circuit-cost figures shown match `circuit_cost()`'s output exactly — no separate, hand-maintained copy of those numbers.

#### VZ-05 · 3D molecule geometry + ansatz circuit viewer
- **Owner:** Kareem Aljazairi (moved from Ahsan, v2.2 rebalance) · **Phase 2** · Size L · Labels: `area-noise`, `area-viz`, `phase-2` · **Blocked by: VZ-01 ⚠️ cross-person (Sanad's dashboard shell has to exist before this plugs in)** · PRD §6 FR-43
- A 3D view of the molecule's geometry at the currently selected bond length, shown next to a circuit diagram of the ansatz (UCCSD, or `efficient_su2`/ADAPT-VQE if selected) actually being run for that point — the "this is a quantum computation" visual anchor for a non-specialist CTS audience, built from data the pipeline already computes rather than a separate illustration. Owned by Kareem to give him a real Phase 2 stake alongside his Phase 3 work (KA-01, SN-04).
- **Acceptance:**
  - [ ] The 3D geometry updates when the bond-length selector changes, for every molecule in the dashboard (including non-diatomic H₄/H₆).
  - [ ] The circuit diagram reflects the actual qubit count and ansatz for the selected point (reuses `qubit_mapping.py`'s builders, not a redrawn approximation).

#### VZ-06 · CTS demo packaging & static figure export
- **Owner:** Liza Mehrali (moved from Sanad, v2.2 rebalance) · **Phase 2** · Size S · Labels: `area-testing`, `area-viz`, `phase-2`, `gate-P2-5` · Blocked by: VZ-04 (self) · **⚠️ cross-person: VZ-02 (Sanad), VZ-03 (Sanad), VZ-05 (Kareem) — every other view has to exist before the full demo can be packaged** · PRD §6 FR-44, §7 NFR-08
- Packages the dashboard (VZ-01–05) as an offline bundle against precomputed JSON — no live PySCF/Qiskit call required to run the demo — and exports a matching set of static figures for the CTS slide deck. Writes `docs/visualization.md` (architecture, data flow, how to run locally/offline, CTS rehearsal checklist). Owned by Liza — packaging/offline verification is close to her test-engineering role.
- **Acceptance:**
  - [ ] The offline bundle runs with network access and PySCF/Qiskit both disabled, using only the precomputed JSON files.
  - [ ] Every static figure exported for the slide deck carries the same honest-framing note its on-dashboard counterpart does (PRD NFR-07).

---

## 6. Summary by owner

| Owner | Phase 2 | Phase 2 (stretch) | Phase 3 |
|---|---|---|---|
| Khadigha Osman | KO-03 | KO-02, SN-03 | — |
| Liza Mehrali | LM-01, VZ-04, VZ-06 | — | LM-02 |
| Sanad Nassar | SN-01, SN-02, VZ-01, VZ-02, VZ-03, KO-01 | — | — |
| Ahsan Raja | AA-01, AA-02 | — | AA-03 |
| Kareem Aljazairi | VZ-05 | — | KA-01, SN-04 |

**Correction (2026-12-07 bug hunt, MOLEQ-62):** KO-01 and VZ-02 were planned to move to Khadigha under the v2.2 rebalance, but the Jira assignment was never applied, and git history confirms Sanad authored both — so this table shows what actually happened, not the original plan.

**Critical path to Phase 2's main result:** KO-01 (geometry/grids) → SN-01 (VQE scan) → SN-02 (comparison report) → AA-01 (decision check, and AA-02 if triggered). VZ-03 (the presentation layer for that same result) starts in parallel once SN-02 lands. Everything else runs in parallel (KO-03, LM-01, VZ-01/02/04/05) or is stretch/Phase 3 (KO-02, SN-03, SN-04, AA-03, KA-01, LM-02) — v2.2 planned to spread that parallel work across all five people instead of two (in practice KO-01/VZ-02 stayed with Sanad — see the correction above); see §7 for every cross-person dependency it introduced.

---

## 7. Cross-person dependency map (read this before starting Phase 2)

This is the complete list of places one person's ticket is blocked by a *different* person's ticket. Everything not listed here has no cross-person blocker — start it whenever its own phase is open.

| Blocked ticket | Owner | Waits on | Owner | Why |
|---|---|---|---|---|
| AA-01 (UCCSD decision check) | Ahsan | SN-02 (comparison report) | Sanad | The decision to build ADAPT-VQE must come from the real comparison data, not a guess made before it exists |
| KA-01 (noise model) | Kareem | SN-02 (comparison report) | Sanad | Noise modeling targets whichever molecule showed the real gap — that's only known once the comparison report exists |
| AA-03 (qubit reduction) | Ahsan | SN-02 (comparison report) | Sanad | The qubit-ceiling case to optimize is a finding, not a guess |
| SN-03 (N₂ scan + comparison, stretch) | Khadigha | SN-02 (comparison report) | Sanad | Reuses Sanad's comparison-report generator pattern, not a guess at the format |
| VZ-04 (convergence/circuit-cost view) | Liza | VZ-01 (dashboard shell) | Sanad | The view plugs into Sanad's dashboard shell — can't be built before that shell exists |
| VZ-05 (3D molecule + circuit viewer) | Kareem | VZ-01 (dashboard shell) | Sanad | Same reasoning as VZ-04 |
| VZ-06 (CTS demo packaging) | Liza | VZ-02, VZ-03, VZ-05 | Sanad, Sanad, Kareem | Packaging needs every other view finished, not just Liza's own VZ-04 — the most cross-cutting ticket in the epic |

**Not a hard blocker:** SN-04 (real-hardware run, now Kareem's) waits on Phase 2's gates passing as a whole, not on one specific person's ticket — it's a phase-level gate, not a cross-person ticket dependency.

**Correction (2026-12-07 bug hunt, MOLEQ-62):** this table used to list SN-01←KO-01 and VZ-02←VZ-01 as cross-person edges (Sanad waiting on Khadigha). Both turned out to be the same person — Sanad completed KO-01 and VZ-02 himself after the planned move to Khadigha was never applied in Jira — so per this doc's own convention (§5: "plain refs are same-person, sequencing-only"), they're no longer cross-person and are removed from this table. See KO-01/VZ-02 in §5 and the corrected tables in §6 and PRD §12.

**Practical takeaway:** Sanad's SN-02 (the comparison report) is still the single highest-leverage ticket in Phase 2 — four other tickets across three different people (AA-01, AA-03, KA-01, SN-03) wait on its numbers, plus every VZ ticket transitively through his VZ-01 shell. **v2.2 trade-off, stated plainly:** spreading EP-2/EP-5 across all five people — so nobody has zero Phase 2/3 tickets and no two people carry the whole load — means more handoffs than the old two-person split had (seven cross-person edges here versus four before, down from a planned nine — two of the planned nine turned out to be same-person once KO-01/VZ-02 stayed with Sanad). Every remaining one is listed above rather than discovered mid-sprint. Where one person owns both halves of a dependency (KO-01→SN-01, VZ-01→VZ-02, KO-02→KO-03, LM-01→LM-02, AA-01→AA-02, VZ-04→VZ-06), it's deliberately kept that way so it's an internal priority call, not a blocker on someone else.
