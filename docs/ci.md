# CI (LM-02 · MOLEQ-37 · Gate H4)

**What runs:** `.github/workflows/tests.yml` runs `pytest` from the repo root, the same command as SETUP.md §6, on every pull request, on every push to `main`, and on manual runs (Actions tab → tests → Run workflow).

**Environment:** `ubuntu-latest`, Python 3.12, `pip install -r requirements.txt` (pinned versions, pip cache keyed on `requirements.txt`). `MPLBACKEND=Agg` because the runner has no display. `OMP_NUM_THREADS=2` so PySCF doesn't oversubscribe the runner's CPUs. Timeout: 45 min.

**Blocking merges (one-time, repo owner only):** the workflow alone only turns a PR red. To block the merge button:
Settings → Branches (or Rules → Rulesets) → the rule for `main` → *Require status checks to pass before merging* → add **`pytest`**. Also tick *Require branches to be up to date before merging*. The check only shows up in that list after the workflow has run once.

**Acceptance check (Gate H4):** open a throwaway PR that adds a failing test, for example `def test_ci_should_fail(): assert False` in `tests/`. Confirm the `pytest` check goes red and the merge button is blocked. Then close the PR without merging.

**Gotchas**
- If a test is too slow for CI, don't skip it silently. Mark it and say why in the test, the same way flagged scan points are kept rather than dropped.
- Bumping a pinned version in `requirements.txt` changes the cache key, so the next run reinstalls everything and is slower.
