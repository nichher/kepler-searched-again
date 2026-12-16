# Note for Duet: three vetter issues in the main run (vet_periodic.py v2.3, nasa-gpu 3689d9c)

Found in today's whole-repo review (GPT-6.3 review, each checked by hand against the code). None is changed on
`nasa-gpu`; all three are yours to decide, since they change main-run selection. Full review:
`docs/review_2026-12-16.md` on `stretch/background-stars`.

1. **The secondary-eclipse scan overlaps the primary transit at short periods.** `vet_periodic.py:301`
   scans box centres from phase 0.1 to 0.9 with half-width 0.5·dur/P, and does not exclude the primary. When
   dur/P > 0.1 (P = 1 d with a transit longer than 2.4 h; P = 2 d with one longer than 4.8 h) the first and last
   boxes contain part of the primary. The "secondary" then measures part of the planet's own transit, and line
   422 can fail it as `secondary`. This affects the USP and short-period work.
   Smallest fix: skip windows that touch the primary, e.g. `if min(p0, 1 - p0) * P < dur: continue`. Check on
   injected P < 2 d, 3-6 h transits without a secondary.

2. **The SNR test counts events that the clip rejected.** Line 417 tests `snr` (all events), while
   `chi2_p_clip` and `max_frac` use the clipped events. `snr_clip` (same clipped events) is required only with
   `--kbonus` (line 428). One deep glitch can lift a sub-threshold signal past `min_snr` while the consistency
   tests ignore it. For example, 99 events at 0.65σ and one at 8σ give snr 7.2, but 6.5 on the clipped events.
   Smallest fix: require `snr_clip >= min_snr` in every mode, keeping `snr` as a diagnostic. This changes the
   main-run selection, so re-check completeness and false positives on the held-out confirmed/FP sets
   (main01+main02) before adopting it.

3. **Centroid shifts are averaged over the mission in detector coordinates.** Lines 326-345 detrend
   MOM_CENTR1/2 per quarter, then take one in-transit vs out-of-transit mean over all quarters. Kepler rolls 90
   degrees each quarter, so the same sky offset points in four detector directions and can average towards zero.
   A contaminating eclipsing binary can then pass the `centroid-offset` veto (line 433). Smallest fix: measure
   the shift per season (or per CCD module/output group, as `diff_image_periodic.py` does) and combine on the
   sky, or test the season shifts jointly.

Also for you (lower priority, details in the review): `vast_bench.sh` has the billing and silent-failure gaps I
fixed in `kbonus_vast_machine.sh`. `launch.sh` reads the RunPod vCPU count as 0, the root cause of main06's 256
parallel stars; `pilot_pod_run.sh` on my branch now reads the cgroup v1 quota and `RUNPOD_CPU_COUNT`. In
`vet_live.sh:128` an empty `VL_CACHE` would `rm -rf` under `/`. Six workflows have no `permissions:` block.
