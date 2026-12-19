# Vetter v3 prototype (branch `vetter-v3`, not merged)

A second-stage, calibrated noise score on top of `vet_periodic.py` v2.6.3. A detection passes v3 when it passes v2.6.3
**and** `score >= thr`. Code: `tools/analysis/vet_v3/` (`events.py`, `combine.py`, `run_rows.py`), tests
`tests/py/test_vet_v3.py`, feature run workflow `.github/workflows/vet-v3.yml`.

## What it adds

1. **Per-event and single-event-statistic features** (`events.py`), measured on the light curve as the vetter prepares it:
   - Non-Gaussian SES correction: a two-Gaussian mixture is fitted to the star's own out-of-transit SES at the detected
     duration; each event's SES is mapped to the Gaussian value with the same tail probability (`cmes`, `cmes_drop1`,
     `ses_kurt`). After Robnik & Seljak 2021 and the "CMES" of Ivashtenko & Zackay 2025.
   - The same fold at other phases of the same period as a star- and period-specific null (`mes_phase_z`,
     `mes_nullmax_ratio`, `mes_absmin_ratio`). This is a fixed-period phase scan, not the per-transit jitter of the Null
     Signal Templates (Robnik & Seljak 2025), which is a separate piece of work.
   - Per-event transit versus artefact shape fits by BIC (step, sudden drop with exponential recovery, one-cadence
     spike) on the un-detrended flux (`ms_dbic_w`, `ms_art_share`, `mes_clean`). After Mullally et al. 2016.
   - Instrument features: flagged cadences and gap or quarter edges near the events, distance of the period from
     fractions of the 372.5 d Kepler year (`flag_share`, `gap_share`, `p_year_frac`). After Thompson et al. 2018,
     Kunimoto et al. 2023.
   - Vetting-stage proxies of the search-stage statistics (MES without the largest event, per-event scatter, median-based
     depth) are computed but are **not** in the chosen feature set; the real search-stage veto loop is ported on branch
     `tps-veto`.
2. **A calibrated, monotone combination** (`combine.py`): every feature may only move the score in its physical
   direction. Two models with the same constraints: gradient-boosted trees (`fit_gb`, scikit-learn
   `HistGradientBoostingClassifier(monotonic_cst=...)`, chosen) and a sign-constrained logistic regression (`fit`, a JSON
   file, numpy only). The duration-versus-density ratio of v2.6.3 enters as a soft feature in addition to its hard cut.

## Training and evaluation

- Rows: held-out DR25 KOIs (confirmed = positive), inverted-light-curve controls and the 715 flipped robust detections
  (negative), split by star. Training uses positives with SNR >= 6 and negatives with SNR >= 5 (near the threshold).
- Model choice and threshold on 5-fold out-of-fold scores, folds by star, on the dev + val splits and the flipped rows.
  Threshold rule fixed before the test: the largest value that keeps at least 99 % of the confirmed planets v2.6.3 passes.
- The locked test split (25 % of stars) was scored once, after the model, feature set and threshold rule were fixed.
- Injections (run_rows.py, `inj = 1`) must be among the positives: a model trained on confirmed planets alone lost about a
  quarter of the SNR 7-10 injections that v2.6.3 passes; with injections as positives the loss is about 1 %.
- Trained models, row labels and scored rows are not in this repository.

Results are in the project notes (not in this repository, as they sit next to private candidate work); the summary table
is reproduced in the pull-request description when one is opened.

## Use

    python3 tools/analysis/vet_v3/run_rows.py ROWS.csv feat.csv --cache lc_cache      # metrics + e_* features
    python3 tools/analysis/vet_v3/combine.py apply MODEL feat.csv                      # score and v3 verdict

## Limits

- The noise sets are small (a handful of passers), so differences of one or two rows are not significant.
- Stars with other deep signals not in the known-signal list inflate the out-of-transit SES and can sink a real planet.
- Periods below about 1 d have too few null phases; those features are missing there and the trees fall back on the rest.
- The score is trained with balanced classes on near-threshold rows: it ranks planet-like against noise-like, it is not
  a probability that a candidate is real.

## v3.1 retrained on the full feature run (workflow run 50443115296, 16/16 shards)
All 5,763 labelled rows and 1,785 injections now have the full `e_*` features. Same model class (monotone boosted trees, 25
features, v2.6.3 pass AND score >= thr), injections as positives (1,144 injection + confirmed positives, 780 noise negatives),
development + validation + flipped only, out-of-fold by star; the locked DR25 test split was not used (injections on
test-split stars are held out and only scored). Threshold rule as before: largest out-of-fold threshold losing at most 3 of
the 305 v2.6.3-passing confirmed planets (thr 0.535).

| dev+val+flipped, out-of-fold | v2.6.3 | v3 | v3.1 (partial run) | v3.1 full |
|---|---|---|---|---|
| Confirmed kept (of 305 v2.6.3 passes) | 305 | 302 | 302 | 302 |
| FPs passed | 54 | 41 | 44 | 43 |
| Inverted false alarms passed | 9 | 1 | 2 | 2 |
| Flipped passed (of 715) | 4 | 2 | 3 | 4 |
| Injections kept (976 pass v2.6.3) | 976 | 913 | n/a | 963 |
| Injections SNR < 12 and P >= 50 d kept (of 79) | 79 | 49 | 19/20 | 75 |
| Held-out test-split injections kept (of 312) | 312 | 290 | n/a | 308 |

With more injection positives the model gives up the flipped-pass gain at the same planet-loss budget: flipped 4 (21.4 per
200k stars, Garwood 5.8-54.8), the same as v2.6.3. Inverted and FP passes still fall (9 -> 2, 54 -> 43). Raising the threshold to
0.8 gives flipped 1 (5.4 per 200k, 0.1-29.8) but loses 7 more confirmed planets and 6 more injections. The exported trees are
`tools/analysis/vet_v3/data/model_v31.json` (`combine.export_gb_json` / `predict_gb_json`, numpy only, matches scikit-learn to
1e-16). NST and the search-stage veto outputs are not features yet.
