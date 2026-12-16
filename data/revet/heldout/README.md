Held-out vetter sets (rebuilt 2026-12-16 for vet-v24, Duet Task A (c); recipe from FREEZE.md 2026-12-15 15:10):
main01 + main02 det = 1 TCEs (stars not in s20k) matched to a DR25 KOI in data/known/all_known_signals.csv
(period within 1 %, epoch within half the summed durations), the highest-MES TCE per KOI.
- main0102_orig_*: main01 + main02 results only (as in FREEZE): 207 CONFIRMED (same count as FREEZE), 319 FALSE
  POSITIVE (FREEZE: 312; dispositions may have been updated since).
- main0102_all_*: plus the main0102r1 retry stage: 438 CONFIRMED, 590 FALSE POSITIVE. The orig sets are a subset.
make_heldout.py rebuilds them from the pilot-results batch tarballs extracted under /tmp/ho/<stage>/.
