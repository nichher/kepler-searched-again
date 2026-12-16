{{COMMON}}

## This review: candidate vetting and the KBonus background-star tools, as of 2026-12-16
tools/analysis/vet_periodic.py decides which periodic detections pass (it turns search output into candidates; a bug
here either hides real planets or lets artifacts through). tools/kbonus/kbonus_to_llc.py converts KBonus (Martinez-
Palomera et al. 2023) PSF light curves of background stars into per-quarter Kepler-format files; pilot_summary.py
classifies detections (leakage from a neighbour's known signal, systematics repeated on other sources, Betka matches,
new); vet_pilot.sh runs the vetter on a machine in parallel. Look for science errors: time systems (BKJD = BJD -
2454833, MJD = JD - 2400000.5; which offset each file uses), epoch/phase folding and period-harmonic matching, unit
mistakes (ppm vs fraction, hours vs days), statistics on clipped vs unclipped events, thresholds with the wrong sign
or comparison, quality-flag handling, NaN handling that silently passes or fails a candidate, the --kbonus and
--invert paths, and CSV handling that drops or duplicates rows.
