# CI (LM-02 · MOLEQ-37 · Gate H4)

**What runs:** `.github/workflows/tests.yml` runs `pytest` from the repo root, the same command as SETUP.md §6, on every pull request, on every push to `main`, and on manual runs (Actions tab → tests → Run workflow).

**Environment:** `ubuntu-latest`, Python 3.12, `pip install -r requirements.txt` (pinned versions, pip cache keyed on `requirements.txt`). `MPLBACKEND=Agg` because the runner has no display. `OMP_NUM_THREADS=2` so PySCF doesn't oversubscribe the runner's CPUs. Timeout: 45 min.

**Blocking merges:** since Dec 25, 2026, `main`'s branch protection requires the `pytest` check to pass, on a branch that is up to date with `main`. This applies to admins too. The setting is under Settings → Branches → the rule for `main`, and only the repo owner can change it. To read it: `gh api repos/sharibmasum/MoleQule/branches/main/protection/required_status_checks` (needs admin access).

**Acceptance check (Gate H4, not done yet):** open a throwaway PR that adds a failing test, for example `def test_ci_should_fail(): assert False` in `tests/`. Confirm the `pytest` check goes red and the merge button is blocked. Then close the PR without merging.

**Gotchas**
- Every merge to `main` puts the other open PRs out of date. Click *Update branch* on the PR and wait for `pytest` to pass again before merging.
- The rule matches the check by name. If you rename the `pytest` job in `tests.yml`, update the rule too, or every PR waits for a check that never reports.
- If a test is too slow for CI, don't skip it silently. Mark it and say why in the test, the same way flagged scan points are kept rather than dropped.
- Bumping a pinned version in `requirements.txt` changes the cache key, so the next run reinstalls everything and is slower.
