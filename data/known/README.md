# Published long-period / single-transit Kepler candidates (stars only)

known_longperiod_kics.csv: KIC numbers found in the table sources (arXiv e-print .tex) of
- 1512.02559 Wang et al. 2015 (Planet Hunters long-period candidates)
- 1602.07848 Uehara et al. 2016 (visual inspection beyond the snow line)
- 1607.08237 Foreman-Mackey et al. 2016 (long-period single transits)
- 1901.01974 Herman, Zhu & Wu 2019 (long-period single transits)
- 1904.04980 Kawahara & Masuda 2019 (67 candidates, P >~ 2 yr; includes their stellar and flagged tables)
Any 6-8 digit number in a table row within the KIC range is taken, so the list is conservative (a few
non-target numbers may be in it). Used to label candidates as already published before any claim.

## dr25_koi_ephem.csv

All DR25 KOIs (any disposition) from the NASA Exoplanet Archive `q1_q17_dr25_koi` table:
kic, period_d, epoch_mjd (koi_time0bk + 54832.5), duration_h, name. Used by
`tools/analysis/vet_periodic.py --known` to cut other known transits (other planets, EBs) out of a
star's light curve before a candidate is vetted.
- all_known_signals.csv (fetched 2026-12-15 by scripts/analysis/known_signals_all.sh): cumulative KOI table
  (9,564 KOIs, every delivery), Q1-Q16, DR24 and DR25 TCE tables, and the Kirk et al. 2016 Kepler EB
  catalogue. Use it (tools/analysis/xmatch_known.py) before calling a detection new: dr25_koi_ephem.csv
  lacks ~1,500 earlier KOIs.

## independent_searches.csv

Candidate tables from searches of Kepler data outside the Kepler pipeline, so `tools/analysis/lit_check.py`
can match our periods against them (columns source, kic, label, period_d, ref):
- ARPS_Caceres2019: the 97 new candidates (KACT 1-97) of Caceres et al. 2019, AJ 158, 58 (arXiv 1905.09852), Table 5.
- Millholland2017_nontransitingHJ: the 60 non-transiting hot Jupiter candidates found from phase curves by
  Millholland & Laughlin 2017, AJ 154, 83 (arXiv 1706.06602).
Both were transcribed from the arXiv PDFs on 2026-12-16 (the VizieR copies are on CDS, which GitHub's runners
cannot reach); spot-checked rows: KACT 55 (KIC 7592165, 2.235186 d), KACT 73 (KIC 8867434, 5.069553 d),
KIC 5566612 (2.7099 d). Add more tables here as they come up.
