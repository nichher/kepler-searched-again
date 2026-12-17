# Background stars: full normal pass (uncalibrated), 2026-12-17

This closes the normal (unflipped) pass of the KBonus background-star search started in `docs/background_stars.md`.
It is **uncalibrated**: there is no flipped, scrambled or injection run on these sources, so the false-alarm rate and
the completeness of this pass are not measured. **No candidate claims are made from it.** The calibrated pass
(flipped + scrambled + injections, ~$45-70 with download fees) is on the task list, after the vetter work.

## What was searched

List `data/lists/kbonus_full.txt`: 131,784 KBonus background sources, G < 18, PSF photometry in >= 4 quarters, with
the pilot, stage 1 and stage 2 sources excluded and DR25 targets dropped except KOI hosts. Same pipeline as stage 2
(KBonus flattened PSF flux, PSFFRAC >= 0.5 gate, NASA stitch + GPU fold, 3 passes, periods 0.5-30 d).

| | Sources |
|---|---:|
| Listed | 131,784 |
| With a result | 122,914 |
| Searched (status ok; 3 more by the fallback path) | 63,278 |
| Not searchable (< 2 quarters pass the PSFFRAC gate) | 59,633 |
| No result (machines lost; left in `retry.txt` or never written) | 8,870 (6.7 %) |

Runs: part A 49908173244, part B 49975537279, part B retries 50064389126 (7,757 of 15,884 retried sources came back;
the rest failed to find or keep a host). 8,870 sources have no result; a second retry would cost ~$1-2 and was not run.

## Cost (Vast, from invoices)

| Run | GPU | Downloads | Storage | Upload | Total |
|---|---:|---:|---:|---:|---:|
| Part A | $4.49 | $5.39 | $0.62 | $0.11 | $10.61 |
| Part B | $9.70 | $10.04 | $1.20 | $0.15 | $21.09 |
| Part B retries | | | | | ~$1.14 (credit change; invoices not posted yet) |
| **Normal pass** | | | | | **~$32.8** |

Download (bandwidth) fees were about half of the cost: hosts charge per GB for the KBonus files. The retries used
`inet_down_cost <= 0.003` in the offer query. Vetting ran on free GitHub runners ($0). All Vast instances were
destroyed (checked 2026-12-17: no instances).

## Classification: the coincidence rule does not scale

`tools/kbonus/pilot_summary.py` calls a detection *systematic* when 2 or more other sources show the same period
(0.5 %) and epoch (0.5 d). At stage scale (5,000 searched sources) that is rare by chance. At 63,278 searched
sources it is the norm: the default rule called **62,077 of the 62,899 detections that are not leaks or targets (98.7 %) systematic** and left 822 as
*new*. At P < 3 d the median coincidence count was 11, which is also the number expected by chance.

New option `--chance-coinc` (default unchanged; output byte-identical without it): a detection is systematic only if
its coincidence count is unlikely by chance, from an analytic binomial null per row (every other source in the period
window matches the epoch with probability 1 - (1 - min(1, 1 d / P))^k, k its detections in the window;
p < 1e-3), or if it sits in a period pile-up (a log-period bin over 0.5-30 d more than 3x its 31-bin running median
and >= 20 detections). The first version used 3 epoch shuffles. A DeepSeek Flash review showed that was too noisy for a 1e-3
tail, and that the pile-up median could never flag the edge bins, so both were fixed before the final classification.

Detections at MES >= 7.1 (65,665 on 40,722 sources):

| Class | Default rule | `--chance-coinc` |
|---|---:|---:|
| leak (known signal on the source, its stamp's target or the neighbouring KOI host) | 2,364 | 2,364 |
| target (DR25 target, kept KOI hosts) | 402 | 402 |
| systematic | 62,077 | 41,242 |
| new | 822 | **21,657** (on 17,248 sources) |

The detections pile up at long periods: 56,000 of 65,665 have P = 20-30 d, with spikes at 22.9 d and against the
30-d cap. These are artifacts of the light curves, not planets.

The speed-ups in the same file (per-source leak index, period-window search instead of all pairs) give byte-identical
output on 5,000- and 20,000-source subsets (29 s -> 4 s on 20,000).

## Vetting (free runners)

All 21,657 *new* rows were vetted with `vet_periodic.py --kbonus` (v1 KBonus cuts, unchanged since stage 2; today's
SAP/CROWDSAP change does not apply because `--kbonus` skips the SAP/PDC test). Runs 50105062356 (24,119 rows from
the first, shuffle-based classification) and 50107781483 (the 316 rows the corrected rule added; the 2,778 it
removed are not counted). 0 sources failed to download; 573 rows had no usable data.

| Period | Vetted | Pass |
|---|---:|---:|
| 0.5-3 d | 1,510 | 30 |
| 3-10 d | 1,340 | 45 |
| 10-20 d | 3,249 | 13 |
| 20-30 d | 15,558 | 8 |
| **All** | **21,657** | **96 on 96 sources (0.44 %)** |

Most common failures: snr-clipped (19,495), snr (15,023), one-event (12,752), kb-seasonal (11,804). Of the 96 passes,
42 are deeper than 1,000 ppm (6 deeper than 1 %), which on faint background stars usually means eclipsing binaries;
22 carry warnings (wide-dip 11, no-season 9, centroid-check 4). Passes: `candidates/kbonus/kbfull_passes.csv`.

## What this does and does not show

**The false-alarm comparison is not like-for-like.** No flipped run exists for these sources. The only flipped
references are from the stages:
- **Stage 1:** after the v1 cuts, 0 flipped passes among ~10,600 flipped candidates vetted.
- **Stage 2:** 2 passes among 1,037 vetted flipped background candidates (0.19 %), against 1 among 1,185 real.

Both stages were classified with the default coincidence rule at stage scale, which keeps a different mix of
candidates. The full pass under `--chance-coinc` keeps many more short-period detections, the kind most likely to pass.

So the 0.44 % pass rate cannot be compared with the stage rates. It says nothing yet about how many of the 96 are
real. Expected contents include:
- background eclipsing binaries;
- focal-plane contamination from known signals elsewhere on the CCD (not matched by `pilot_summary`, which checks
  only the source, its stamp target and the nearest KOI host);
- systematics that the chance-corrected rule no longer removes.

**Conclusion:** the full normal pass ran (63,278 sources searched, ~$32.8 including downloads), and the classifier now
works at this scale. No new background planet is claimed. Next steps, in order:
1. A flipped pass of the 25 % subsample (`data/lists/kbonus_full_flip25_pids.txt`, part of the calibrated set),
   classified and vetted exactly like this.
2. Focal-plane contamination matching against all known signals.
3. Difference images for any passes above the flipped tail.
