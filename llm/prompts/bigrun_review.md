{{COMMON}}

## This job
Review the "big run" bundle for a search of ~400,000 KBonus background-star light curves on rented GPU machines
(Vast.ai or RunPod). Design: each source is downloaded and converted ONCE (scripts/bigrun_star.sh into a cache);
then the unchanged per-star search (scripts/search_star.sh -> Octave stitching -> kr_search GPU fold) runs several
times on that cached light curve through a download hook (bigrun_cached.sh): normal, flipped (KR_INVERT=1),
season-scrambled (KR_SCRAMBLE=1) and, for 25 % of sources chosen by cksum(pid), injected (KR_INJECT_RANDOM=1);
long trial durations 18-30 h are added through KR_DURATIONS. CPU add-ons: anomaly features (anom_addon.py).
Post-processing: classify (pilot_summary.py), prepare vetter caches holding the SAME transformation each pass
searched (cache_variant.py: invert = reflect PDCSAP/SAP about the per-quarter segment median; scramble = year
1<->4, 2<->3 data move into same-season slots), vet, shared-glitch veto after the search (glitch_veto.py), go/stop
(gostop.py). runner_changes.diff shows edits to the existing pod runner, batcher, Vast machine driver and vetting
driver; bigrun-vast.yml pushes verified results every 15 min and before each machine is destroyed.
Find real bugs: data loss or silent skips (a source or pass whose result is never written, retried or pushed),
wrong resume behaviour (rework, or skipping unfinished passes), a false-alarm pass vetted on the real light curve,
transformations that differ from the search's, wrong column/field indices (tce line: tce kic pass dur_h mes
period_d epoch_mjd n_events ...), BKJD/MJD mix-ups (MJD = BKJD + 54832.5), statistics errors in gostop.py,
shell quoting/race problems (concurrent sources on one machine, flock'd git pushes), and anything that could
leak the GitHub token to a rented machine. List findings by severity with file:line and the smallest fix.
