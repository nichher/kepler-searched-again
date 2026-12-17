You reviewed a Kepler "weirdness search" pilot earlier. The attached patch fixes your findings; weird_score is attached whole.
Check only the patch, citing file:line, high/medium/low:
1. Quality bits now follow the Kepler Archive Manual (1 attitude tweak, 2 safe mode, 4 coarse point, 8 Earth point,
   16 zero crossing (kept), 32 desat, 64 Argabrightening, 128 aperture cosmic, 256 manual exclude, 1024 sensitivity
   dropout, 2048 impulsive outlier, 4096 Argabrightening on CCD, 8192 collateral cosmic, 16384 detector anomaly,
   32768 no fine point, 65536 no data, 131072/262144 rolling band). Any mistake?
2. Periodic model with bin medians and empty bins interpolated: any indexing bug (prof[k], prof[filled], bowley)?
3. events(): minlen now counts above-threshold cadences: correct?
4. slow_dip: correct sign and units?
5. The rewritten shared-moment test (per-bin unique-star counts, own bins and the event's neighbour bins
   excluded, empty bins skipped, self removed): any off-by-one in the bin index ranges, or a case where it
   wrongly flags a real one-star event or misses a spacecraft event seen in many stars?
6. pr() mid-rank and the non-finite filter: any misalignment between rows, X, n, ref after filtering?
Be concise; no praise; one line for each point that is fine.
