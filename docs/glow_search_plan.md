# Glow search: non-transiting planets seen by their own light (plan, 2026-12-15)

Goal: find companions that do not transit but modulate the star's Kepler flux at the orbital period P, the BEER
signal (Faigler & Mazeh 2011; Kepler-76b, Faigler et al. 2013). In the transit phase convention
`flux = -A_refl cos(phi) + A_beam sin(phi) - A_ellip cos(2 phi)`, phi = 2 pi (t - T0) / P:
reflection/thermal (cos at P, maximum at superior conjunction), Doppler beaming (sin at P), ellipsoidal (cos at
P/2). Hot Jupiters give 5-60 ppm; Kepler noise for a Kp 12-13 dwarf is 60-150 ppm per 30-min cadence, so four
years (~60,000 cadences) reach ~1 ppm per amplitude. Code: `tools/analysis/glow_search.py`; tests:
`tests/py/test_glow_search.py`; pilot: `docs/glow_pilot.md`.

## Method (per star)
- Data: DR25 long-cadence PDCSAP, quality 0, Q1-Q17, fetched like the rest of the repo (`vet_events.fetch`, MAST
  S3 mirror); each quarter divided by its median.
- Mask known transits and their phase-0.5 occultations (DR25 KOIs, `data/known/dr25_koi_ephem.csv`) over
  +-(0.75 T14 + 1 cadence).
- Detrend: per segment (quarter, split at gaps > 1 d) a Legendre polynomial of degree floor(length / 15 d), fit,
  5-sigma clip, refit. On Kepler sampling it keeps > 99 % of a sinusoid's amplitude for P <= 5 d, 97 % at 10 d,
  93 % at 15 d, and removes PDC's quarter-scale drifts. No running median shorter than ~30 d anywhere.
- Statistic: weighted least squares of the two-harmonic model (P and P/2, 4 parameters + mean) on a frequency
  grid 0.1-2 c/d (P = 0.5-10 d; below 0.5 d the cadence smears the P/2 term and contact binaries dominate,
  above 10 d BEER amplitudes fall below ~2 ppm for a Jupiter), oversampled 5x over the 1,470-d baseline
  (~14,000 grid frequencies, ~3,000-6,000 independent; astropy `LombScargle(nterms=2, method='fastchi2')`). dchi2 against a constant is turned
  into `z` by the red-noise factor of the residual periodogram within +-0.05 c/d (the peak's own fit removed),
  so white noise gives z ~ chi2(4 dof) and a strong signal does not inflate its own noise estimate. Harmonics and
  aliases (frequency ratios n/d, n <= 6, d <= 3) are merged into one family, keeping the member with the most
  variance; half and a third of each peak frequency, and known ephemerides, are always tried.
- Top 3 families per star are refit with harmonics 1-3 and the subharmonic (P/2 and 3P/2 frequencies) and split
  into BEER amplitudes: blind (phase zero from the ellipsoidal minimum, reflection >= 0 picks the half-period
  branch) and, for a known ephemeris at P, in the transit convention.

## Discriminators and thresholds (a candidate needs all)
| test | rule (fail when) | why |
|---|---|---|
| weak | z < 30 (pilot); production z < 100 unless scrambled light curves support lower | white noise alone passes z >= 30 on ~1-3 % of stars (chi2_4 tail x independent frequencies) and red noise more; the other tests remove most of it, but all 3 noise-level passes of the pilot had z = 31-93 (`docs/glow_pilot.md`) |
| one-harmonic | first or second harmonic < 3 sigma | a single sinusoid (pulsation, rotation, beat) mimics "ellipsoidal only" at 2Ps |
| incoherent | per-quarter complex amplitude of the dominant harmonic: chi2/dof > 3, unless amplitude CV <= 0.3 and circular phase std <= 30 deg | spots drift and evolve on 10-100 d |
| half-mission | first vs second half of the mission differ by > 5 sigma and > 30 % | slow spot-cycle / systematics changes |
| harmonic3 | third harmonic > 0.35 x the larger of the first two | spot light curves are peaked; BEER's third harmonic is a few % (KOI-13: 6.7 of 61 ppm) |
| subharmonic | power at f/2 or 3f/2 > 0.35 | true period is 2P: rotation with two spots, or an EB |
| beaming-sign | blind beaming < -3 sigma | beaming must lead the reflection maximum by a quarter orbit |
| mass | ellipsoidal or beaming mass (sin i = 1, Faigler & Mazeh 2011 eqs.) >= 80 MJ, or both > 3 sigma and > 10x apart | stellar companion, or phases that BEER cannot produce; 10x because a hot-spot offset inflates the beaming (Kepler-76: ~6x) |
| reflection | A_refl > (2 RJ / a)^2 | more light than a 2-RJ albedo-1 planet can reflect at that period (kills large spot signals at long P) |
| rotation | P, P/2 or 2P within 5 % of a rotation period: catalogue (`--prot-csv`: McQuillan, Mazeh & Aigrain 2014; Santos et al. 2019, 2021) or the stand-in (strongest residual period after the coherent fit is removed, when at least half the fitted amplitude) | spot modulation at the rotation period; tidally synchronised hosts (tau Boo-like) are lost to this cut on purpose |

The coherence, harmonic and rotation cuts are the starspot defence; mass, reflection and beaming-sign check that
the three amplitudes fit one planet-mass companion around a star of the KIC mass and radius.

## Star selection ("quiet stars")
Dwarfs and early subgiants with KIC logg >= 4.0 (pilot used >= 4.1), 4,800 <= Teff <= 6,500 K (cooler stars are
spotted, hotter ones are gamma Dor / delta Sct pulsators), Kp <= 14.5, CROWDSAP >= 0.95, CDPP6 below the
median of that set, and no detected rotation or a rotation amplitude < 1,000 ppm (McQuillan R_per) when a
catalogue is available. In the pilot's header sample (first 3,500 pilot10k stars, KIC values from the FITS
headers) 340 of 2,885 readable stars (12 %) met the pilot cuts (logg >= 4.1), so ~20,000-25,000 of the 200,038
DR25 targets are "quiet"; the full run
still processes every star (cheap) and reports the quiet flag as a column, so the cut can be changed later.

## Expected false positives
Starspots (the main one); coherent stellar pulsation (gamma Dor at 0.3-3 d, also in the quiet Teff range at its
hot end; multi-frequency, often fails one-harmonic); background or bound ellipsoidal/reflection binaries diluted to
ppm level (pass the BEER shape; the mass is underestimated by the dilution: need pixel-level centroid and RVs);
PDC residuals and Kepler's ~372-d / quarterly systematics (fail coherence); aliases of known transiting signals
through the transit mask (merged into the known signal's family); cross-talk from bright neighbours; and the
grid's look-elsewhere effect (z threshold, checked on the quiet-star pilot and on scrambled-phase light curves
next).

## Compute
Measured in the pilot on this machine (4 CPUs): 340 stars in 431 s with 4 processes, i.e. ~5 CPU-s per star
(reading 17 FITS, the periodogram ~1 s, candidate re-scoring and fits the rest), < 1 GB RAM per process,
7.2 MB of FITS per star. For ~150,000 stars: ~210 CPU-hours plus ~1.1 TB of downloads from the public MAST S3
mirror (AWS open data: no egress charge to us; inbound traffic is free on both providers).
- Oracle Always-Free Ampere A1 (4 cores, 24 GB): ~2.2 days wall time, $0. The paid E5.Flex of `oracle.conf`
  (24 vCPU) would take ~9 h.
- Vultr `voc-g-32c` (32 vCPU, $1.315/h, `vultr.conf`): ~7 h of CPU with downloads overlapped (they need
  ~40 MB/s sustained, ~5 stars/s), about $9-12 for all stars; nothing needs a GPU. The quiet subset alone
  (~25,000 stars) is ~35 CPU-hours: ~1.1 h, ~$2.
Only the candidate tables (~3 rows per star, ~0.5 GB of CSV) are kept; the light curves are cached and deleted.

## What a detection claim needs
1. Passes every test above, with z >= 30 and each of the BEER components it relies on at >= 5 sigma.
2. Same period, phases and amplitudes (within 2 sigma) in each Kepler year separately and in SAP flux
   (not only PDCSAP), and with a different detrending (e.g. `--trend-scale 30`).
3. Not in a rotation catalogue at P, P/2 or 2P; no second independent coherent frequency (pulsator).
4. Pixel level: difference images / centroid of the modulation on the target (`tools/analysis/diff_image_periodic.py`).
5. False-alarm calibration: the candidate's z beyond everything found in the quiet-star pilot and in
   phase-scrambled light curves (quarters shuffled in time, which destroys coherence but keeps spots).
6. Radial velocities: K predicted from the beaming/ellipsoidal mass, then measured (Kepler-76b: K ~ 0.3 km/s,
   SOPHIE/TRES-class). Without RVs it is a candidate, not a planet. Check the TESS light curve for a transit or the
   same modulation.
