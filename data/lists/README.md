# Star lists
Drawn from the 200,038 KIC IDs of the NASA Exoplanet Archive DR25 stellar table (keplerstellar,
st_delivname = q1_q17_dr25_stellar; branch `data`, data/dr25_stellar_kepid.csv) by
`random.Random(20261213).shuffle(sorted(ids))`:
- stage2.txt: the 10 stage-1 known-planet hosts + the first 100 shuffled IDs (check mode run)
- pilot10k.txt: shuffled IDs 101..10100 (stage 4 pilot)
- s20k.txt: shuffled IDs 10101..30100; s20k_shards789.txt: its lines with (line-1) mod 10 in 7..9 (relaunch)
- main01.txt .. main09.txt: shuffled IDs 30101..200038 in blocks of 20,000 (main01 = 30101..50100, ..., main09 = 190101..200038, 9,938 IDs): the rest of the full run, in frozen order

- `rw_koi1012.txt` (2026-12-15): the 1,012 stars of pilot10k + s20k that host a DR25 KOI of any
  disposition (data/known/dr25_koi_ephem.csv), in frozen order. Stage rwk1 searches them again with
  KR_REWHITEN=1 and 10 passes, to measure later-planet recovery against the masked passes.

- `main0102_retry1.txt` (2026-12-15): the 22,614 stars of main01 + main02 with no result (report
  reports/main01+main02, retry.txt), in frozen order. Five of the 20 machines never came up or failed at
  start-up, and each machine has a fixed share of the list, so their shares were not searched. Stage
  main0102r1 searches them with the main01 settings.
- main03_retry1.txt: the 8,549 main03 stars without a result (reports/main03, retry.txt), in frozen order.
  Stage main03r1 searches them with the main settings.
- main05_retry1.txt: the 10,020 main05 stars without a result after run 49572943218 (reports/main05/retry.txt).
- main03_retry2.txt: the 2,175 main03 stars still without a result after main03 + main03r1 (reports/main03+main03r1/retry.txt).
- `nasa_cmp150.txt` (2026-12-15): 150 KIC IDs drawn from main01.txt by
  `random.Random(20261215).sample(ids, 150)` (ids in main01's file order), sorted by number. Stage nasacmp1
  runs NASA's own TPS on them (.github/workflows/vultr.yml, ACTION=nasa, docs/vultr_nasa.md) to compare
  the GPU rewrite star by star on a larger sample than nasa_test20.
- `glow_quiet340.txt` (2026-12-15): 340 "quiet" stars for the glow (BEER phase-curve) search pilot
  (docs/glow_pilot.md): from the first 3,500 IDs of pilot10k.txt, those whose Q9 long-cadence header gives KIC
  logg >= 4.1, 4,800 <= Teff <= 6,500 K, Kp <= 14.5, CROWDSAP >= 0.95 and CDPP6_0 <= 62.36 ppm (the median of the
  dwarfs so selected among the first 2,000 IDs). First 2,000 IDs: a random 187 of 187 (seed 20261215, all kept);
  IDs 2,001-3,500: all 153. Sorted within each block.
- `cmb500.txt` (2026-12-19): combined-pass price test (docs/combined_pass.md). 500 KIC IDs drawn from the DR25 stellar
  table stratified by Kepler magnitude (bins <10, 10-11, ..., 15-16, >=16; allocation proportional to the bin sizes;
  `random.Random(20261219).sample` per bin, sorted), then 8 fixed stars: the correctness-gate stars of `cmb_equiv.txt`
  and 3 stars with flipped detections in fainv10k (10001116, 10001440, 10005361; their flipped pass must reproduce it).
- `cmb_equiv.txt`: 5 known-planet / self-lensing hosts (KOI-3278 = 3342467, KIC 3835482, Kepler-10 = 11904151,
  Kepler-90 = 11442793, Kepler-22 = 10593626) on which the rented machines also run the unchanged scripts/search_star.sh
  four times (real, inverted, each with 14 and 18 durations) and keep KR_DUMP records: the combined pass must match
  them byte for byte (tools/combined/equiv_check.py).
