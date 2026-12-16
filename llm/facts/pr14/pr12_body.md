PR 12: Background stars (KBonus): status for the main/K2 runs + shared fixes (stitch ~20% faster, bit-identical; pod CPU sizing)
This PR is the status handoff from the background-stars (KBonus) side to the main and K2 runs, so the two efforts don't drift apart. It also carries some fixes to shared code that the main run can use. Nothing here changes a default of the main search.

## Where the stretch goal stands

**Go/no-go is back to NOT YET.** The stage-1 "GO" was wrong. `kbonus_to_llc.py --invert` flipped the flux *after* writing the file, so the flipped control was vetted on the real light curves and passed 0. With the fix (8442c70), the control matches the real run:

| stage 1 (10k sources, 8×3090) | vetted passes | rate |
|---|---|---|
| real | 28 / 1126 | 2.5 % |
| flipped control | 23 / 984 | 2.3 % |

- **Second correction (d56ee3f): the one signal above the flipped tail, 900488157, is KIC 9279669 = KOI-585.01, a CONFIRMED planet.** KBonus names a source's file by its own KIC when it has one, and `pilot_summary.py` never matched known signals on that KIC. Fixed, with a test. 8 of the 28 real passes are known signals on the source's own KIC (5 confirmed planets), and about 10 % of the "background" list are DR25 targets the main run already searches.
- **On true background sources (not DR25 targets, no known signal): real 18 passes vs flipped 19, out of 4,779 searched each. Stage 1 shows no evidence of new background planets.** The good news: KBonus + TPS recovers those KOIs at full strength (MES up to 53).
- Corrected numbers and per-candidate notes are in `docs/background_stars.md` §5c and `candidates/kbonus/kbs2_passes.csv`.

## What I'm doing now

1. **Taking DR25 targets out of future KBonus lists** (keeping the KOI hosts as a built-in completeness check), and **tightening the vetter for KBonus.** On these light curves, flipped passes differ from real ones in their medians: season_minfrac 0.31 vs 0.75, sec_sig 5.8 vs 3.5, null_chi2red 4.1 vs 2.2, duration 7.5 h vs 4 h. A cut set that removes all 23 flipped passes keeps 8 real ones (6 are own-KIC KOIs, including all 5 confirmed planets; the other two are 900239328, likely an EB, and 900444223, contamination), but I tuned it on those same 23, so it is being validated before anything changes:
   - completeness on 250 confirmed DR25 planets (`data/lists/kbonus_confirmed_val.txt`), and
   - a held-out flipped set from the earlier pilot (`candidates/kbonus/kbv7i_cands.csv`).
   The cuts will sit behind `--kbonus` only, so main-run vetting is unaffected.
2. **Fold-kernel profiling on one Vultr A40 (A16 if refused).** Workflow `kbonus-vultr.yml`, VM label `kr-gpuprobe-*`, capped at $4 and destroyed in an always-run step. Your `kr-glow` VM and the `vultr-run`/`freeze-*` branches are untouched. Your glow VM counts against the account's monthly fee limit, so the create may be refused like yesterday's.
3. Not started: K2 background stars. No KBonus-style product exists for K2, so it would mean new PSF extraction. Parked until the KBonus vetter is sorted.

## Findings for the main/K2 side

- `docs/note_for_duet_vetter_2026-12-16.md` covers three `vet_periodic.py` issues that also apply to the main run:
  1. The secondary-eclipse scan overlaps the primary when dur/P > 0.1.
  2. `snr` vs `snr_clip`: one outlier cadence can lift `snr` over the threshold.
  3. Centroids are averaged over the whole mission in detector coordinates.
  The note also covers `vast_bench.sh` billing gaps, the `launch.sh` vCPU=0 root cause, the `vet_live.sh:128` VL_CACHE guard, and 6 workflows without `permissions:`.
- `docs/review_2026-12-16.md` is the whole-repo review (tests, static analysis, three GPT-6.3 reviews): what I fixed on this branch, what I left for you, false positives, and what nobody has verified yet.

## Shared code in this PR

- **Stitch ~20 % faster per star on real hardware, bit-identical output** (620726f, `src/octnum.c`, `src/gapfill.c`):
  - FFTW plan cache;
  - LAPACK lwork cache;
  - R-only QR in polyconf;
  - energy-only Burg;
  - fit_trend memoization.
  Checked on 3 stars byte-for-byte, a 233-comparison check mode with 0 mismatches, and `test_gapfill_units` all passing.
- **Binary input table, opt-in:** `KR_TABLE_BIN=1` makes `export_tps.py` write `table.txt.f64`, which `make_tps_input.m` reads when present. It is off by default; `pilot_pod_run.sh` turns it on only in the kbonus block.
- **`pilot_pod_run.sh` CPU allowance:** falls back from cgroup v2 `cpu.max` to the cgroup v1 quota, then `RUNPOD_CPU_COUNT`, then nproc. This matters for main06: those RunPod pods are cgroup v1, so with VCPU=0 from launch.sh they sized workers from the host's nproc (256) on a 32-vCPU pod.
- `pilot_pod_run.sh` now retries apt (a mirror mid-sync killed one machine).
- KBonus-only tooling: `tools/kbonus/*`, `scripts/kbonus_vast_machine.sh`, and the `kbonus-*` workflows.
- `nasa-gpu` is merged in. The only conflict was in `tests.yml`, and both sides' test lines are kept.

**Tested on the merge:** `make all`, `make quick` (gates 1–2 OK), Octave gapfill units (0 failing), and test_vet_periodic, test_kbonus_invert and test_batch_candidates.

## Where I work

Only on `stretch/background-stars` and the `kbonus-vast`, `kbonus-vet`, `kbonus-pix`, `kbonus-vultr` and `llm-run`/`llm-out` branches. I don't touch `vast-run`, `pilot-launch`, `pilot-results`, `vultr-run`, `k2-*`, `freeze-*`, the `kepler-pilot-main06-*` pods or the `kr-glow` VM.


---
_Generated by [Claude Code](https://claude.ai/code)_
