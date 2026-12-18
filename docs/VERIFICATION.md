# Verifying a run: the 10,000-star pilot, and then all of Kepler

Rules for judging the pilot were fixed before it ran ([FREEZE.md](../FREEZE.md)). This page says what
we want to learn from the pilot, how each result is checked, and how the same checks scale to the
full ~200,000-star run (or a 500,000-star one).

## What the pilot has to tell us

| Question | How it is answered | Go / no-go for the full run |
|---|---|---|
| Did every star get searched? | accounting: frozen list vs result files; failures by stage; retry list | failures understood, retries < ~2 % |
| Are the numbers NASA's? | gates on every pod (bit-exact gap filling; GPU fold vs CPU, ties included) + a 200-star rerun with NASA's own code in check mode, compared star by star | every gate passes; every difference explained |
| Do we find what DR25 found? | DR25 TCE recovery by FREEZE.md's rules, by MES bin and by pass, every miss categorised | misses explained (vetoes, multi-planet masking, harmonics), recovery of MES > 20 TCEs near 100 % |
| What does it cost? | stars per pod-hour and $ per 1,000 stars from the ledger and pod logs, per GPU type | projection for 200,000 stars fits the $200 |
| How noisy is it without NASA's vetoes? | best-MES distribution of stars without DR25 TCEs; single-event-dominated detections | tells us which vetoes to port first |
| Anything new? | detections matching no DR25 TCE or KOI, with robustness flags | input for vetting only; no claims from the pilot |

## The workflow

1. **Run** (`pilot-launch`): every pod first checks itself (CUDA, GPU fold vs CPU, gap-filling unit
   test bit-exact) and stops if anything fails.
2. **Collect** (`pilot-collect`, also scheduled every 30 min): result batches copied with sha256
   checks; finished pods deleted only after the push; missing stars listed.
3. **Verify a sample** (`pilot_verify.conf`): 100 random stars + 100 DR25 TCE hosts
   (`tools/analysis/sample_list.py`, seed 20261214) rerun with NASA's Octave code up to the fold,
   every gap-filling call compared with NASA's m-file.
4. **Report** (`report-run`, settings in `report.conf`): `tools/analysis/pilot_report.py` writes
   `report.md`, figures, `retry.txt`, `misses.txt` and `candidates.csv` to branch `reports`.
5. **Retry** the stars in `retry.txt` as a new stage; the report takes several result sets, later wins.

Tested end to end on the 110-star stage-2 runs: all 6,022 checked gap-filling calls were
bit-identical to NASA's m-file. Against the DR25 TCE table (31 TCEs on 14 of those stars), 15 were
recovered, 14 as the star's best detection (see FREEZE.md and the README, Stage 2). This is not a
comparison with NASA's full TPS result: the pipeline runs NASA's Octave code only through quarter
stitching.

## At 200,000 or 500,000 stars

- The same report runs per shard and on the whole; nothing in it is pilot-specific.
- The NASA-code sample stays at about 1 % (2,000 stars for 200,000), spread over pods and GPU types,
  so a bad host or library shows up as a cluster of differences.
- Injection and recovery (goal 2) and inverted / scrambled light curves (goal 3) are separate
  stages through the same pipeline and report, to measure completeness and false alarms directly.
- Candidates need vetting beyond this report: NASA's vetoes (to port), the Kepler eclipsing-binary
  catalogue, centroid tests, and independent checks against TESS and Gaia, before anything is
  called a planet candidate.
