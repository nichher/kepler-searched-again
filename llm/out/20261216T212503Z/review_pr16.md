Under the stated assumptions (same-repo PR branches only, no forks, trigger branches never used as PR heads), there is no blocking correctness bug in removing `pull_request`. But there are two coverage/concurrency caveats and one cache issue.

### Issues by severity

**High / conditional — PR head branches in `branches-ignore` get no CI**
`push` is now the only PR-related trigger. If a PR can ever be opened from a branch whose name is in `branches-ignore` (e.g. one of the `*-run` branches), that push does not start `tests` or `cuda-build`, and there is no `pull_request` fallback. Code changes on that PR would go untested.

Fix: ensure no branch that can be a PR head is in `branches-ignore`, or add a narrowly scoped `pull_request` workflow/job for those branches. Do not add the self-hosted RockPro64 workflow to `pull_request`.

**Medium — `cancel-in-progress: false` on `main` does not preserve every main run**
GitHub concurrency groups allow at most one running and one pending run. Even with `cancel-in-progress: false`, a newer queued run replaces an older pending run. So with group `tests-${{ github.ref }}` on `main`, pushes A(running), B(pending), C(new) can drop B. The comment “not on main, where every commit keeps its result” is not guaranteed.

Fix: make the concurrency group unique per run on `main`, e.g.:
```yaml
group: tests-${{ github.ref }}-${{ github.ref == 'refs/heads/main' && github.run_id || 'branch' }}
cancel-in-progress: ${{ github.ref != 'refs/heads/main' }}
```
Do the same for `cuda-...`. The unchanged RockPro64 workflow has the same `group: rockpro64`, `cancel-in-progress: false` behavior for `main`/`nasa-gpu`, if preserving every pending run there matters.

**Medium / conditional — fork PRs on a public repo**
For fork PRs there is no `push` event in the base repository, so removing `pull_request` means no checks at all. Context says no forks currently, so this is not a current regression. If forks are ever allowed, add hosted `pull_request` triggers for `tests`/`cuda-build` only, never for the self-hosted runner. Dedupe same-repo runs if desired by grouping on PR head SHA or by limiting the fork workflow with a job condition.

**Low — pip cache key is constant**
`key: pip-${{ runner.os }}-tests-v1` is immutable. The first cache wins; later new packages are downloaded but not saved, and changes in installed packages do not bust the cache. It also lacks Python version/dependency hash.

Fix: include a dependency/workflow hash and restore key, e.g.:
```yaml
key: pip-${{ runner.os }}-tests-${{ hashFiles('.github/workflows/tests.yml', 'requirements*.txt', 'pyproject.toml') }}
restore-keys: |
  pip-${{ runner.os }}-tests-
```
If there are no requirements files, hashing the workflow file at least busts when inline `pip install` lines change.

**Low — cuda `branches-ignore` list is not synchronized with `tests`**
`cuda-build.yml` omits several newer ignored names (`collect-run`, `collected`, `analysis-run`, etc.). If those branches can touch `src/**`, the CUDA compile check can still run there. Not necessarily wrong, but likely unintended inconsistency. Align the lists if those branches should be excluded everywhere.

**Low — job token permissions**
`tests.yml` and `cuda-build.yml` have no `permissions:` block. Public-repo workflows should generally set `permissions: contents: read` unless they need more. Not a correctness issue.

### Direct answers

1. **Concurrency expression**: valid. `cancel-in-progress: ${{ github.ref != 'refs/heads/main' }}` evaluates to a boolean. `group: tests-${{ github.ref }}` and `cuda-${{ github.ref }}` isolate branches correctly because `github.ref` is `refs/heads/<branch>` for push/workflow-dispatch on a branch. Manual dispatch on a branch shares the same group as pushes to that branch, so it can cancel/queue against them; usually acceptable. Main caveat: the group on `main` still coalesces pending runs as above.

2. **PR checks after removing `pull_request`**: yes, for same-repo branches. The push-triggered run is attached to the same commit SHA as the PR head, so its check runs/status appear on the PR head commit. The run is a `push` event, not a `pull_request` event, but the status is still associated with the SHA. Code changes go untested only in the caveats above: PRs from `branches-ignore` names, fork PRs, or a branch whose commit predates the workflow file.

3. **`paths-ignore` + `branches-ignore`**: valid. For a given event, branch filters and path filters are both applied; the workflow runs only if the branch is not ignored and the changed paths are not all ignored. `'**.md'` does match nested Markdown (and root `README.md`) in GitHub path-filter glob syntax. A push changing both code and docs is **not** skipped: it runs because at least one changed file is not ignored. Only changes entirely under `docs/**`, ending in `.md`, or exactly `LICENSE` are skipped. Risk is only if code/fixtures live under `docs/**` or in `.md` files.

4. **NVCR image**: yes, `nvcr.io/nvidia/cuda:12.6.3-devel-ubuntu24.04` is a valid public NGC CUDA devel image and can be pulled anonymously as a job container without registry login, assuming the tag exists (it does for CUDA 12.6.3). No `docker login` needed. For reproducibility, consider pinning by digest; the devel image is large, so pull time remains a CI cost.

5. **Pip cache key**: see Low issue above. Constant key means stale/immutable cache and no saving of new downloads.

6. **Other**: main concurrency behavior, conditional branch-ignore coverage hole, fork-PR caveat, inconsistent cuda branch ignores, and missing least-privilege permissions. Otherwise the path filters and image switch are fine.
