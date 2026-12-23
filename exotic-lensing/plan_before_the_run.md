# Foldspace pilot plan (frozen before any pilot star was searched)

Purpose: a TEST OF THE METHOD on 1,000 Kepler + 1,000 TESS light curves. Step 1 (out/feas.log) shows that a null from
this pilot has NO physical meaning: it only excludes lenses at 100+ times the density of stars. No scale-up in this plan.

Seen before freezing: search output for debug stars only (Kepler list indices 0-5, TESS indices 0-19). They are excluded.

## Sample
- src/fetch.py lists(), seed 20261223. Kepler: indices 6-1005 of the shuffled Berger+ catalogue, all quarters, long cadence.
- TESS: indices 20-1019 of the shuffled QLP star-sector sample, one sector each. Missing files are counted, not replaced.

## Flux and detrending
- NO detrending before the search. Every filter and fit solves for the event AND a quadratic baseline together over +-3T.
- Kepler: search PDCSAP, and the same shape must be in raw SAP. TESS: raw SAP_FLUX; QLP detrended flux is not used.
- Cuts: lightkurve default quality bits (Kepler), QUALITY==0 (TESS); lone single-bin spikes; quarters / orbits never joined.
- TESS is averaged to 30 min. Models are averaged over each exposure or bin.

## Templates and grid
- E = Ellis wormhole (Abe 2010), N = negative point mass, P = ordinary microlensing; all with finite source and limb darkening.
- Stage 1: 27 shapes (out/bank.pkl, 94% match). T (95% energy width) = 2 h x 1.4^n: 15 steps to 9.3 d (Kepler), 10 to 1.7 d (TESS).
- Event amplitude is limited to 1.1 x the undiluted template (stage 1) and 0.3-1.05 (stage 2).

## Statistic
- S = matched-filter SNR / max(1, robust scatter of that filter in that quarter or orbit). Trigger: S >= 10, kind E or N.
- D = [chi2(best ordinary model) - chi2(best of E, N)] / max(1, reduced chi2 of the exotic fit).
- Ordinary models: P, box/U/V-shaped dip or bump, two-sided flare, step with decay, Gaussian, sinusoid. Same baseline.

## Automatic cuts, in order
1. At most 4 distinct peaks per light curve; at most 2 other peaks with >= half its S (variables, pulsators, EBs, flare stars).
2. >= 70% of the core and of each wing (one T on each side) observed.
3. Reduced chi2 of the exotic fit <= 1.8.
4. Kepler: SAP / PDCSAP amplitude ratio 0.5-1.5.
5. Background: at least 50% of the chi2 gain survives with the background as an extra regressor.
6. Same time on many stars: reject if >= max(4, Poisson p<1e-3) Kepler stars have an S>=8 peak within T/2 in that quarter.
   TESS: the same rule within a sector, but only ~10 stars per sector, so this is weak and must be redone with neighbours.
7. D >= D_thr.

## Threshold
- D_thr = max(16, the lowest D for which all controls pooled leave <= 1 light curve after cuts 1-6).
- Controls: every light curve flipped (2 - flux); block-scrambled residuals (3-h blocks; all TESS, a random 35% of Kepler).
- Limit: flips miss one-sided effects (transits, flares). Those are covered by the injected transits and flares.

## Injections (multiplied into raw SAP and PDCSAP before any cut)
- Per star: Kepler 1 lens + 1 ordinary; TESS 2 + 2. Lens kinds E:N:P = 2:2:1; ordinary = transit:flare 2:1.
- T log-uniform 2.5 h - 6 d (Kepler) / 1.5 d (TESS); rho 0.1-20 log-uniform; u0 uniform; time uniform including gaps.
- False-shoulder rate = fraction of injected transits (no shoulders) that pass all cuts as E or N.
  Separate test: the same transits after a running-median or spline detrend, to show what detrending would do.
- Efficiency = fraction of E / N injections that pass everything, versus T, depth, expected SNR and rho.
- PDC refits its trend vectors to the data, which this multiplication skips. Checked on a subset by refitting PCA trends.

## Vetting and candidate rule
- Survivors: eyeball raw flux, pixels / centroid shift, momentum dumps, scattered light, asteroids (SkyBoT), rolling band,
  sensitivity dropouts, neighbours, other quarters / sectors, catalogues (EB, KOI/TOI, VSX, self-lensing), second code path.
- Centroid shifts are recorded and judged here, not cut on, because the apertures are crowded.
- Lens parameters must give 5-1500 km/s for the star's radius.
- Default verdict is "ordinary explanation". A candidate must fail every ordinary explanation. By-products listed separately.

## Reported whatever happens
Efficiency, false alarms per light curve, false shoulders, realistic limits for all Kepler / all TESS QLP, cost of a full run,
comparison with OGLE and Roman bulge data.
