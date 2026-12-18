# Big background-star run: plan, launch and gates (branch `bigrun`, 2026-12-17)

This bundles everything that benefits from running next to the big KBonus background-star search into one per-source
job, so each light curve is **downloaded once**: on the normal pass about half of the Vast bill was hosts' download
fees (docs/background_stars_normal_pass.md: GPU $14.2, downloads $15.4, storage/upload $2.2).

Status: B02 approved on interruptible Vast (section below); stage 1 launched 2026-12-18. B02a (below) fits the ≤ $20 Nick approved on 2026-12-17.
B03 is **not approved**.

## What one source does (`scripts/bigrun_star.sh`)

| Step | What | Output |
|---|---|---|
| download | KBonus file -> `tools/kbonus/kbonus_to_llc.py` (KB_FLUX=flat, PSFFRAC ≥ 0.5, ≥ 2 good quarters) into `BR_CACHE/<pid09>/`; a source with < 2 good quarters stops here | `stars/PID.txt` status `fail kb-few-good-quarters` |
| normal | unchanged `scripts/search_star.sh` (NASA stitch + kr_search) on the cached quarters (`scripts/bigrun_cached.sh` hook: same period cap and pass count as `kbonus_download.sh`) | `p_normal/stars/PID.txt` |
| flip | same, `KR_INVERT=1` | `p_flip/...` |
| scramble | same, `KR_SCRAMBLE=1` (season-preserving year scramble) | `p_scramble/...` |
| inject | same, `KR_INJECT_RANDOM=1 KR_INJ_PMIN=0.5 KR_INJ_PMAX=30 KR_INJ_MES=5.5,12`, for 1 source in 4 (`cksum(pid) % 4 == 0`, reproducible) | `p_inject/...` (injmes lines) |
| anomaly add-on | `tools/bigrun/anom_addon.py`: anom-v2 `weird_features.features()` on the cached light curve (CPU) | `anom/PID.json` |
| single-transit add-on | `tools/bigrun/single_addon.sh`, **off** (`BR_SINGLE=0`): the box-detector pilot (single-transit 45f45695) did not validate; no run time spent | — |
| summary | one `pass NAME STATUS secs` line per pass, add-on lines, timings | `stars/PID.txt` |

Search grid: `BR_LONGDUR=1` adds 18, 21, 24, 30 h to DR25's 14 trial durations (`KR_DURATIONS`; stretch-ext
docs/extensions_longdur.md). **P max (~720 d; 30 d for KBonus by the existing cap), the 3-transit minimum
(minses=3) and the 7.1 threshold are unchanged**, so the search stays NASA-equivalent apart from the extra durations.
Checks: kr_search accepts 0.25-72 h and ≤ 64 durations; the 16 % duty-cycle limit is kept, so 18-30 h trials
only run at P ≥ 4.7-7.8 d (inside the 30-d KBonus cap: giants and subgiants). Memory: per-duration arrays grow by
18/14; fine on 24 GB cards. Vetter: no duration cap; for duty cycles near 0.16 the ±3-duration wing test's
detrend has too few points and returns NaN, so that one test is silently skipped there (the others run).
**Caveat:** KB_FLUX=flat is KBonus's 2-day-flattened PSF flux, which suppresses transits lasting more than ~1 d
before the search sees them, and injections are added after the flattening, so the injection pass will not show
that loss. The long-duration gain measured on Kepler PDC (stretch-ext) is therefore an upper bound here. Set
`BR_LONGDUR=0` to save the ~10 % GPU if that matters more.

Resume: on the same machine, a rerun skips a source whose summary is complete. A source whose summary lists a pass
as `no-result` or `not-started`, or that failed to download or convert, is redone, and `search_star.sh` skips the
passes already `ok`, so nothing is searched twice. The workflow's retry list adds those sources to the unstarted ones.
A retry runs on a new machine, so a partial source's finished passes are searched again there (a small fraction).

Cache: kept only for sources with a detection at MES ≥ 7.1 (on-machine vetting), else deleted at once.

## Shared-glitch mask: post-search veto, not cadence masking

`tools/bigrun/glitch_veto.py` flags a detection when ≥ 50 % of its transit epochs inside the data span fall in a
mask interval, or fewer than 3 unmasked epochs remain (mask: glitch-mask e8cdcfc3; BKJD 996.3 and 1446.1 stay
unmasked per the review e0e8e3de). Default: the 32 mid-data intervals only (2.5 % of the mission); the 114 gap-edge
intervals (12.6 %) are where the search's edge handling already acts, and using them would flag ~15-20 % of epochs of any
signal (`--gap-edges` to include them). **Why a veto:** masking cadences inside the search changes the whitening
input, so results would no longer match NASA's TPS on the same data, and the new passes would not be comparable
with the 63,278 sources already searched. A veto on the output costs nothing and can be undone.

## Post-processing (`tools/bigrun/postprocess.sh`; on the machine with `KB_VET=1`, or later on a free runner)

1. `pilot_summary.py --chance-coinc` per pass, known signals from `scripts/analysis/known_signals_all.sh`
   (single-transit branch: adds the confirmed-planet table, which the old list was missing 39 Kepler planets from).
   The default `data/known/all_known_signals.csv` is used until that table is regenerated. **Do not use the
   single-transit script before its fix lands** (MAI-2 review 2026-12-17: `pl_tranmid` BJD not converted to BKJD,
   `$OUT` unset under `set -u`, HTTP errors saved as data). Meanwhile the match is robust to a bad list
   (`pilot_summary.py`): full-BJD and MJD epochs are converted; a known signal whose epoch is missing or absurd
   (outside BKJD -3000..6000: 207 Kirk EBs in the current file, 205 blank + 2 at about -49,340) matches on period or
   harmonic alone (`:epoch-unknown`), but only after every usable epoch on that KIC failed; off-mission reference
   epochs (pre-launch or follow-up mid-times) are kept and phase-checked; a blank/`NA` duration or epoch no longer drops
   the row (DeepSeek + Gemini review of the epoch fix, 2026-12-17); and any `new` row at a known period with a
   different epoch is listed in `post/<pass>/new_at_known_period.csv` (EB secondaries are not in the list, and Kirk
   durations are blank)
   for a look before anything is claimed. Tests: `tests/py/test_kbonus_known_epochs.py`.
2. Vetter caches built from the big-run cache **with the same transformation the pass searched**
   (`tools/bigrun/cache_variant.py`: normal / invert / scramble), so nothing is downloaded again and a false-alarm
   pass is never vetted on the real light curve (the 2026-12-16 bug).
   `vet_pilot.sh` gained `KB_VET_MODE` (a scramble cache is never downloaded).
3. `vet_periodic.py` v2.4 `--kbonus`. The vetter-queue fixes (TTV depth test, eccentric secondaries; the
   secondary test currently divides by sqrt(scale), which lets an eccentric EB through) are on their own branch:
   pull them in when they merge into nasa-gpu, before post-processing B02a.
4. `glitch_veto.py`, injection table (`injmes` lines), `tools/bigrun/gostop.py` (below). Off-machine, a source whose
   cache is gone is downloaded and converted once more with the same settings. `gostop.py` reports INCOMPLETE if
   any pass has candidates that could not be vetted (`fetch_failed.txt`), so a control is never undercounted.
5. Self-lensing: `tools/bigrun/slb/slb_filter.py` + `slb_shape.py` on the vetted flip pass, off-machine.
   They need stellar mass and radius per source: build `STELLAR.csv` (kepid=pid, radius, logg) from Gaia DR3
   `radius_gspphot` / `logg_gspphot` for the list's `gaia_source_id` (free TAP query).

## Go/stop gates

| Gate | Test | If it fails |
|---|---|---|
| G0 (free) | dry run on free runners (`bigrun-dry.yml`, 20 sources) completes every pass; tests pass; DeepSeek + Gemini findings fixed | fix, rerun |
| G1 (free) | perf-opt reports output equivalence -> merge perf-opt into bigrun (see below) | launch without it (costs below assume no speed-up) |
| G2 (≤ $1, RunPod only; needs Nick's OK as it spends money) | launcher ported (done: `scripts/launch.sh` from pilot-launch 1766edb), then the two-pod trial `bigrun-runpod-trial.conf`: shard 1's pod is deleted uncollected at 40 min; pass = `results/brtrial/missing_all.txt` holds exactly the sources without a verified result, all batches sha256-verified, no pod left, ledger ≤ $1 | use Vast |
| G3 (B02a) | `gostop.py`: some period bin has real vetted passes clearly above max(flip, scramble) (Poisson p < 1e-3 / 3, Bonferroni over 3 period bins) **and** injection completeness at expected MES 8-12 ≥ 0.5 -> GO | STOP: background search adds nothing beyond the controls; record in the README "didn't work" table; no B03 |
| G4 | Nick approves B03 with a cap | nothing launched |

## Stages and cost

Unit costs from the normal pass (Vast, invoices): GPU ≈ $0.11 per 1,000 listed sources per pass, downloads ≈
$0.11 per 1,000 listed sources (once), storage/upload ≈ $0.015 per 1,000 per pass-equivalent. Calibrated bundle =
3.25 pass-equivalents of GPU (normal + flip + scramble + 0.25 inject), 1 download. Long durations: about +10 % GPU
under the 30-d cap. RunPod: community RTX 3090 at $0.22/h vs Vast 3090s at $0.15-0.20/h (about +20 % GPU), **no download
fees**, plus a 25 % rerun allowance for RunPod's record (main06 lost ~$15 of results, FREEZE Dec 16 07:00).
These estimates come before any perf-opt speed-up (the screen kernel is 87 % of GPU time, and 45 % of its samples are zero-weight).

| Stage | Sources | Vast with long durations | Vast without | RunPod with (incl. 25 % rerun allowance) | RunPod without |
|---|---:|---:|---:|---:|---:|
| G2: RunPod two-pod kill trial (`bigrun-runpod-trial.conf`) | 400 | — | — | ≤ $1 (2 × $0.30/h × 1.25 h reserved = $0.75) | — |
| B02a: calibrated bundle on `kbonus_full_flip25_pids.txt` (25 % random subsample of the 131,784 list) | 32,946 | ~$18 (~$16 with cheap-bandwidth hosts) | ~$16.5 | ~$19.5 | ~$17.5 |
| B02a without the normal pass (only valid with `BR_LONGDUR=0`: the normal pass exists for these sources) | 32,946 | — | ~$13 | — | ~$14 |
| B02 full calibrated set (131,784 list) | 131,784 | ~$66-72 | ~$61-66 | ~$78 | ~$71 |
| B03: remaining background sources (not in any searched list; list to build, below), full bundle | ~238,000 | ~$130 | ~$120 | ~$140 | ~$128 |
| B03 normal pass only | ~238,000 | ~$56 | ~$52 | ~$43 | ~$39 |

How the columns are built: Vast = GPU $0.11 per 1,000 sources per pass × 3.25 (× 1.10 with long durations) + downloads
$0.11 per 1,000 (once) + storage $0.015 per 1,000 per pass; RunPod = the same GPU part × 1.2 (dearer 3090s) × 1.25
(rerun allowance), no download fees. perf-opt's gap skipping measured 1.16x on the fold alone (v1, 60 sources; v2 not
reported yet) and the fold is only part of a source's GPU-slot time, so these numbers are not lowered for it.

Download note for B03: 45 % of listed sources failed the ≥ 2-good-quarter gate **after** a full 6-8 MB download
(retry-2 profile). Build the B03 list with the catalog's per-quarter PSF fraction (`make_stage_list.py --min-q 2`)
so hopeless sources are never downloaded; this cuts B03's download fees by up to ~45 %.

**Recommendation: Vast** (the default). The normal pass ran 131,784 sources on Vast with live pulls every 10 min;
the only losses were machines that never booted, and those sources were retried from `retry.txt` without rework.
RunPod has no download fees, but its launcher lost data in production and its fixes (pilot-launch 1766edb) have
little mileage. With the rerun allowance RunPod is not cheaper, so it stays an option behind gate G2.

## Launch

Vast (default): branch `bigrun-launch` from `bigrun`, edit `bigrun-vast.conf`, push → `.github/workflows/bigrun-vast.yml`.

```
# bigrun-vast.conf for B02a (approved ≤ $20)
ACTION=bench
GPUS="RTX_3090 RTX_3090 RTX_3090 RTX_3090 RTX_3090 RTX_3090 RTX_3090 RTX_3090 RTX_A5000 RTX_A5000"
NUM_GPUS=1
STAGE=br02a
LIST=data/lists/kbonus_full_flip25_pids.txt
MIN_CPU=16
MIN_INET=100
MAX_RATE=0.20
RUN_MIN=210
HOURS=5.5
MODE=c
PIPELINE=bigrun
PULL_MIN=10
PUSH_MIN=15
EXTRA_Q="inet_down_cost<=0.003"
POD_ENV="KB_LIST=data/lists/kbonus_full.txt KR_GPU_SLOTS=2 KB_FLUX=flat KB_MIN_PSFFRAC=0.5 KB_MIN_QUARTERS=2 BR_LONGDUR=1 BR_ANOM=1 BR_SINGLE=0 STAR_TIMEOUT=3600 KB_VET=1"
BUDGET_TAG=research
```

Ceiling: 10 machines × 5.5 h × $0.20 = $11 GPU, plus download fees capped by `inet_down_cost ≤ 0.003` (≤ ~$0.7 for
33k × 7 MB) and storage. `RUN_MIN` is sized so setup + search + last source + copy + vetting (15 + 210 + 60 + 20 + 30
= 335 min) stays inside the workflow's 360-min job limit; a longer run would let GitHub kill the controller before
the final copy. Throughput check: 32,946 sources × ~48 % searchable × 3.25 passes ≈ 51k searches at ~1,400 per hour
per 3090 ≈ 37 GPU-hours, against 10 × 3.5 h = 35 h of search time, so expect a small retry stage (`retry.txt`,
same settings). Either way the total stays ≤ $20 (~$9-12 GPU + fees); the cost table above uses invoiced unit costs,
which include idle and setup time.

Every 10 min each machine's results are pulled to the runner (`kbonus_vast_machine.sh`). Every 15 min the runner
commits and pushes `res/` to branch `pilot-results` (flock-serialised). Each machine's batches are sha256-verified
(a bad one is re-copied once) and pushed **before** its trap destroys it. Unverified sources land in
`results/<STAGE>/retry.txt`, and the next stage is `LIST=…/retry.txt` with the same settings. The workflow needs
`contents: write` for these pushes; the token never reaches a rented machine (code goes as a `git archive`).

Resume (both platforms): `scripts/stage_missing.sh STAGE` writes `results/STAGE/missing_all.txt` = every listed source
without a result file in any verified batch or live copy, plus partial sources (a pass with no result, a transient
download/convert failure) that have no complete copy. It also covers a machine that vanished before its shard was
listed (lost host, kill trial), which the per-pod `missing.txt` cannot. The next stage is the same conf with
`LIST=…/missing_all.txt` (copy it to `data/lists/` first: lists must live there). Vast's `retry.txt` is the same list.

RunPod (option, after G2): branch `pilot-launch`, `pilot.conf` = `bigrun-runpod-trial.conf` with STAGE/LIST/PODS/HOURS
changed (`PODS=8`, the account limit; `HOURS` so a shard finishes: ≤ ~2,500 listed sources per pod at 4.5 h;
`BUDGET`/`BUDGET_TAG` set to the approved cap; drop `KILL_TRIAL_MIN`). `KB_VET=0` on RunPod: the collector copies
only result batches (`scripts/pod_batch.sh`: summaries, every pass, anomaly JSON), so vetting runs afterwards with
`tools/bigrun/postprocess.sh`, which refetches. The ported launcher collects every 10 min, verifies each batch's
sha256, pushes to `pilot-results`, and deletes a pod only after that push (or after its unfinished stars are written to
`missing.txt`); pods have `stopAt` = HOURS and restarts NEVER. The launch workflow (`runpod-pilot.yml`) needs
`contents: write` to push results, like `bigrun-vast.yml`.

## B02 on Vast interruptible (approved by Nick 2026-12-17 18:44 PT: up to $50 total, start small)

What: the calibration passes (flip + scramble + 25 % injections) on sources the normal pass already searched, so real
detections get a false-alarm and completeness baseline. **No normal pass and no long durations**: the controls must use
the same grid as the normal pass they calibrate (DR25's 14 durations); long durations would need a new normal pass.

List: `data/lists/bigrun_cal_pids.txt`, 77,987 sources = the 131,784 `kbonus_full` list minus the 53,797 sources the
normal pass found to have < 2 good quarters (deterministic from the file, so never downloaded again: saves ~41 % of
the downloads). Shuffled (crc32) and cut into stages: `bigrun_cal_s1.txt` 2,000, `_s2.txt` 20,000, `_s3.txt` 55,987.
The 20,512 sources of the earlier KBonus stages (pilot, stage10k, stage2_10k) bring the searched set to ~152k (the
168,071 in docs/background_stars.md is the catalog count before list cuts); they are a possible stage 4 only if
budget remains and their normal-pass settings match `kbonus_full`'s.

Launcher changes (`scripts/kbonus_vast_machine.sh`, `.github/workflows/bigrun-vast.yml`):
- `INTERRUPTIBLE=1`: bid offers (`--type=bid`), bid = max(min_bid × `BID_MULT` 1.3, min_bid + $0.01), never above
  `BID_MAX` ($0.15/h); offers ranked by bid + disk storage + `KB_GB_PER_H` × inet_down_cost (perf-opt); the
  `inet_down_cost<=0.003` filter and `SKIP_GEO` stay.
- Preemption: every 2 min the provider status; not running twice in a row, or 3 failed pulls, = preempted: what was
  pulled is kept, the machine is destroyed (trap), exit 6, and the shard wrapper rents a replacement for the shard's
  sources that have no result (up to `MAX_ATTEMPTS` 3 machines per shard). `PREEMPT_TEST_MIN` stops machine 0 on
  purpose (stage 1: at 30 min) to exercise this path.
- Results: live pulls every `PULL_MIN` 10 min, each a tarball whose sha256 is computed on the machine and checked on the
  runner; final batches sha256-verified before the destroy. `permissions: contents: read`: results stay on the runner
  and go to the run's artifact (90 days); nothing is pushed. `scripts/stage_missing.sh` writes
  `results/STAGE/missing_all.txt` (= `retry.txt`) for the next stage.
- Gates before anything is rented: credit ≥ `MIN_CREDIT` (another agent's ≤ $18 Vast run shares the balance) and the
  stage's worst case (machines × attempts × HOURS × BID_MAX + $1 downloads) ≤ `STAGE_CAP`. After the stage: every
  instance with the run's label destroyed and confirmed (the step fails if one is still listed), credit printed.
- `tools/bigrun/stage_cost.py`: per-machine rate × uptime + billed download (from the instance record written just
  before the destroy), total and $ per 1,000 sources; the credit change is the cross-check.

Stages (projection before each from the previous stage's actual $/1,000; stop if the running total would pass $50):

| Stage | Sources | Machines | Projection | Actual |
|---|---:|---:|---:|---|
| s1 (with preemption test) | 2,000 | 3 | ~$0.5-1 (worst case gate $5) | not launched: the push of ACTION=bench to bigrun-launch was blocked by the auto-mode permission check (2026-12-18); needs Nick's explicit OK in the session |
| s2 | 20,000 | ~10-15 | from s1 | — |
| s3 | 55,987 | ~20 | from s1+s2 | — |

Estimate before s1: GPU ~2.5 searches per searchable source (flip ran 1.24× a normal pass in the perf-opt bench),
~1,400 searches/h per 3090, interruptible 3090s at ~$0.08-0.12/h → ~$0.2 per 1,000 sources GPU, + downloads ≤ $0.02
per 1,000 (7 MB × ≤ $0.003/GB) + storage: **~$15-25 for all 77,987**, well under $50.

## Rebase onto perf-opt

perf-opt (Fable, in progress) independently added a per-machine download share (`KB_SHARE`) and a variants runner
(`KB_VARIANTS_FILE`) with the same effect as `bigrun_star.sh`'s one-download design, plus gap skipping in the screen
kernel and download-fee-aware offer ranking (`KB_GB_PER_H`). A trial merge conflicts only in
`scripts/kbonus_vast_machine.sh` (offer query and the pull line: keep both). When perf-opt reports equivalence:
merge it into bigrun and set `KB_GB_PER_H` in `bigrun-vast.conf`. The passes are ready in perf-opt's format:
`data/bigrun_variants.txt` (main / flip / scramble / inject with the long-duration grid; injections on
`data/lists/bigrun_inject25.txt`, the same cksum rule, 33,103 of the 131,784 list). Two ways to run, same searches:
(a) `PIPELINE=bigrun`: `bigrun_star.sh` also does the anomaly add-on and the summary lines, and keeps the cache for
on-machine vetting; (b) `PIPELINE=kbonus KB_VARIANTS_FILE=data/bigrun_variants.txt`: perf-opt's runner, with the
add-ons and vetting done afterwards by `tools/bigrun/postprocess.sh`, which refetches as needed. Prefer (a) for
B02a; use (b) if perf-opt's runner is the one its equivalence test covered.

## What Nick needs to approve

- **B02a: already covered** by the ≤ $20 approval (2026-12-17): `bigrun-vast.conf` as above on the 32,946-source subsample.
  Launch only after gate G0, and after G1 if perf-opt lands within the day.
- **RunPod trial (G2): only if RunPod is wanted.** ≤ $1; it would count against the same ≤ $20 B02 approval
  (B02a on Vast ~$16-18 + trial ≤ $1 stays under $20). Not needed for the Vast default.
- **B03: not approved.** The ask, only after G3 says GO: "B03 on Vast, list built with `--min-q 2`, cap $X"
  (estimate ~$130 with the full bundle before any speed-up, ~$56 for a normal pass only).

## Reviews

Known-signal epoch fix (5859b740), DeepSeek + Gemini (`llm/out/bigrun_known_ds.md`, `bigrun_known_gem.md`), all fixed in
bcabd208: the BKJD 100-1600 window also threw away valid off-mission reference epochs (now -3000..6000); MJD epochs are
converted; an epoch-unknown row no longer hides an exact epoch match on the same KIC; a blank/`NA` duration or epoch no
longer drops the known signal. Tests extended (the old code fails the pre-launch-epoch case).

Bundle review:

DeepSeek Flash and Gemini 3.6 Flash (llm-run db3ebad1; outputs `llm/out/bigrun_review_ds.md`, `bigrun_review_gem.md`).
Fixed:
- a retry of a source with an unfinished pass exited early on the old summary (both reviewers);
- `gostop.py`'s Poisson tail overflowed for counts above ~170 (both); it is now summed in log space and checked against `scipy.stats.poisson.sf`;
- the push credential is held in step-scoped `GIT_CONFIG_*` variables, not written to `.git/config`;
- an off-machine scramble pass with missing caches undercounted the control (now refetched, and gostop says INCOMPLETE);
- transient download and convert failures are retried;
- Bonferroni correction over the period bins;
- the glitch veto's data span comes from the cached TIME column.

Checked and not changed:
- `cache_variant.py` scramble does write NaN when the source quarter is missing, and keeps Q0/Q17 as `export_tps.py` does (tested on a real source);
- `KB_FULL_QUARTERS=99` is the same default as `kbonus_download.sh`;
- `injmes` lines are in the per-pass results;
- the anomaly add-on finds `KEPLERID` (ran on a real source).
