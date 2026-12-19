# Combined pass: real + inverted search, 14 + 18 durations, one download per star

Branch `combined-pass` (off nasa-gpu). One GPU pass over Kepler targets that, per star, downloads once and runs:

| result dir | search | durations | used for |
|---|---|---|---|
| `p_real` | real light curve | DR25's 14 (1.5-15 h) | identical to `scripts/search_star.sh` (main run / coverage stages) |
| `p_ext` | real | 14 + 18, 21, 24, 30 h | long-duration extension (branch glitch-mask, docs/long_duration.md); no glitch-mask cut (the mask is a vetting flag only) |
| `p_flip` | inverted | 14 | noise calibration, comparable with fainv10k / fainv29k |
| `p_flipx` | inverted | 18 | self-lensing (white-dwarf magnification) search and calibration of `p_ext` |

Summary `stars/KIC.txt`: `status KIC ok combined ...`, one `pass NAME STATUS tce_det N fold_s .. whiten_s .. gpu_wait_s ..`
line per result, `reuse real|flip ... reused_folds N`, `timing download .. export .. stitch .. search .. total ..`.

## Detection flags (no effect on the search)
The summary carries `data quarters N baseline_d X` and, per detected TCE of every result, `flag RESULT pass P dur D
period P mes M events N f1 F few 0|1 dom1 0|1 carried12 0|1` (f1 = largest single event / (MES x sqrt(events)); carried12
= 1-2 events, MES without the largest event below threshold, or f1 >= 0.5). `tools/combined/flags.py` adds the star flag
giant_short (DR25 logg < 3.5 and baseline < 2 quarters). Reason: KIC 7059987 (K giant, Q0-Q1 only) gave a false MES 17
from two correlated dips. Not written for redacted real passes.

## The flip
Exactly the earlier flipped runs (fainv10k, fainv29k; `tools/export_tps.py KR_INVERT=1`): the PDC flux is reflected
about each quarter's median **before** NASA's stitching. Inverting after the stitch would not be equivalent (TPS's
positive-outlier haircut and outlier/gap handling are not sign-symmetric), so each star is stitched twice (real and
inverted tables from the same downloaded files) and whitened twice. Download and FITS reading are shared.

## Optimizations (all proven output-identical)
1. **One download** per star for both searches (was: one per run, as for fainv10k).
2. **Both stitches in one Octave session** (`scripts/combined_star.sh`): saves Octave start-up and the NASA code's
   first-call parsing (~1-2 s per stitch). Dumps byte-identical to separate fresh sessions (KOI-3278, real and inverted).
3. **KBonus speed shims for the Kepler stitch** (no-op `pause`: NASA's CDPP progress report sleeps 1 s per star; C
   `piecewise_robustfit_timeseries`; docs/background_stars.md 5b). Main-run v2 pods did not use them. KOI-3278: stitch
   13.8 s -> 9.4 s single core, dumps byte-identical.
4. **One whitening, two sections** (`tools/kr_search.cu KR_EXTRA_DURATIONS`): the 14 DR25 durations are whitened
   once; section 1 is the 14-duration search, section 2 (`x ` lines) the 18-duration search, which reuses section 1's
   folds of the 14 shared durations for every pass whose earlier winners are the same (same masks -> same fold
   inputs), so only the 4 long durations are folded again. KOI-3278 (CPU fold, P 80-95 d): section 2 cost 7 % of
   section 1's fold time instead of a second full search; sections and KR_DUMP records byte-identical to separate
   14- and 18-duration runs. `tests/py/test_extra_durations.py` covers reuse on/off, a long duration winning a pass,
   injections, SES lines and bad values.
5. Overlap of CPU and GPU work: unchanged design (`scripts/pilot_pod_run.sh`: one star per CPU, `KR_GPU_SLOTS=1`
   GPU lock taken after the whitening), so stitches and whitenings of other stars run while one star folds.

## Correctness gate on the rented GPUs
`CMB_EQUIV_LIST=data/lists/cmb_equiv.txt` (known-planet / self-lensing hosts): those stars also run the unchanged
`scripts/search_star.sh` four times (own downloads, no shims) with `KR_DUMP`; `tools/combined/equiv_check.py` compares
every dump and printed result byte for byte.

## Public runners
Launcher results land in a GitHub artifact of a public repo. `CMB_REDACT_REAL=1` reduces the real-pass result files to
their status / `star` lines (timings) for every star not in `CMB_EQUIV_LIST`; inverted results (control data) are kept.

## Launch
`.github/workflows/combined-vast.yml` (copy of the coverage launcher, labels `cmb<run id>-`), settings in
`combined-vast.conf` (`PIPELINE=combined`), pushed to branch `combined-pass`.
