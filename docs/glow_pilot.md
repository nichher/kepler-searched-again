# Glow search pilot (2026-12-15): known BEER planets and 340 quiet stars

Code `tools/analysis/glow_search.py` (defaults: P 0.5-10 d, trend scale 15 d, z >= 30, top 3 families per star),
plan `docs/glow_search_plan.md`. Run locally on a 4-CPU machine, no paid cloud. Light curves: DR25 long-cadence
PDCSAP from the public MAST S3 mirror (`vet_events.fetch`), cached outside the repository. Transits and
occultations of DR25 KOIs masked (`data/known/dr25_koi_ephem.csv`). The rotation catalogues (McQuillan et al.
2014, Santos et al. 2019/2021) could not be fetched from this machine (VizieR and the NASA Exoplanet Archive are
not reachable here), so the rotation test used only the code's own stand-in; `--prot-csv` takes them later.

## 1. Known cases: all three recovered at the top of their star's list, and pass every test

Amplitudes in the transit convention (phase zero at the DR25 transit epoch), ppm. "Expected" turns the published
fits into the sinusoid coefficients this code measures: reflection = A_p/2 for a Lambertian phase function of
peak-to-peak A_p (Esteves et al. 2013 Table 5), beaming = A_d, and the P/2 cosine = -A_e + 0.090 A_p (a Lambert
sphere also puts +0.090 A_p into the second harmonic). Errors here are the code's (red-noise scaled).

| star | P found (d) | DR25 P (d) | z | reflection obs / exp | beaming obs / exp | cos(2 phi) obs / exp | ellipsoidal (Lambert-corrected) obs / published | M sin^2 i (ellip., MJ) |
|---|---|---|---|---|---|---|---|---|
| Kepler-76 (KIC 4570949) | 1.54497 | 1.544929 | 814 | 49.8 / 55.1-56.0 | 10.8 / 15.6 (+-10 from the 10 deg hot-spot shift) | -12.7 / -11.4 | 21.6 / 21.5 +- 1.7 | 1.5 (published 2.0 +- 0.26) |
| HAT-P-7 (KIC 10666592) | 2.20489 | 2.204735 | 409 | 30.6 / 32.9 | 6.7 / 5.8 | -12.9 / -13.2 | 18.5 / 19.1 +- 0.3 | 1.7 (published ~1.8) |
| KOI-13 (KIC 9941662) | 1.76358 | 1.763588 | 2532 | 38.6 / 63.0 undiluted, 32.9 diluted | 5.0 / 7.2, 3.8 | -31.4 / -49.6, -25.9 | 38.7 / 61.0, 31.9 | 1.7 (not meaningful: see below) |

Errors: Kepler-76 +-1.8 (first harmonic) / +-1.7 (second); HAT-P-7 +-1.8 / +-1.6; KOI-13 +-1.1 / +-0.9.
Published: Kepler-76 Faigler et al. 2013 (Table 1, Q2-Q10, reflection phase shift 10.3 +- 2.0 deg); HAT-P-7 and
KOI-13 Esteves et al. 2013 (Table 5; KOI-13 with the third harmonic, corrected for 48 % dilution, factor 1.913).
- HAT-P-7 and Kepler-76: every coefficient within ~1-3 sigma of the published fits, except Kepler-76's reflection
  (49.8 vs ~55, 3 sigma low; the published fit used Q2-Q10 and a different filter). Kepler-76's blind beaming
  (16.4 ppm) includes the hot-spot offset, which is why its beaming mass (9.3 MJ) is ~6x the ellipsoidal mass.
- KOI-13: the PDCSAP files carry CROWDSAP = 0.9997, so PDC did not remove the companion star's light and the
  amplitudes should be the published ones / 1.913. The measured ones lie in between (0.61-0.69 of the undiluted
  values, 1.2-1.3 of the diluted ones); either the companion's share in this aperture is ~35 % rather than 48 %, or
  DR25 PDC differs from the earlier processing. The KIC parameters in the header (Teff 9,107 K, R 3.0 Rsun, a
  blend of the two stars) make its masses meaningless.
- The three planets' phases are stable: per-quarter chi2/dof 0.39-0.94, phase scatter 5-18 deg, third harmonic
  2-11 % of the larger of the first two.
- Other peaks on these stars are correctly rejected: KOI-13's 1.06-d stellar signal appears as an
  ellipsoidal-only sinusoid at 2.12 d (z 305) and fails one-harmonic; Kepler-76's 4.48 d (z 62) also fails
  one-harmonic. The transit masks alias each planet's signal to n/d of its frequency (e.g. P/3 at z ~400 on
  HAT-P-7); the family merge keeps the fundamental.

## 2. Quiet stars: false-alarm rate

Sample: the first 3,500 stars of `data/lists/pilot10k.txt` (random DR25 targets, frozen order), KIC values read
from the Q9 file header (2,885 had one); kept KIC logg >= 4.1, 4,800-6,500 K, Kp <= 14.5, CROWDSAP >= 0.95,
CDPP6 at or below 62.4 ppm (the median of the first 2,000 stars' dwarfs): 340 stars, all analysed (431 s with 4
processes).

| | stars |
|---|---|
| analysed | 340 |
| strongest peak z >= 30 | 162 (median strongest z 29.7: the noise is heavier-tailed than chi2_4) |
| strongest peak z >= 100 | 28 |
| any candidate passing all tests (z >= 30) | **4 (1.2 %)**: 3 at noise level + 1 real coherent signal |
| passing, z >= 50 | 2 |
| passing, z >= 100 | 1 (KIC 3851707, not a planet) |

Of the 308 rows with z >= 30, the tests failed (a row can fail several): one-harmonic 271, incoherent 200,
subharmonic 148, rotation 105, beaming-sign 103, mass 31, half-mission 28, reflection 21, harmonic3 6. The rows
failing only one test: one-harmonic 28, incoherent 2, harmonic3 2, mass 1, subharmonic 1, beaming-sign 1.

So the false-alarm rate at the pilot threshold z >= 30 is 3 of 340 quiet stars (0.9 %) from noise, i.e. ~200 per
22,000 quiet stars: too many to follow up. All three have z < 100 and per-quarter amplitudes too weak for the
coherence test to mean anything (phase scatter 32-62 deg but chi2/dof ~1). For production the threshold should be
z >= 100 (0 noise passes here; the three known planets have z 409-2,532) or a threshold set on phase-scrambled
light curves, decided before the full run. Note that the thresholds and the one-harmonic / family / rotation
logic were adjusted during this pilot after looking at the three known stars and the first quiet-star pass;
the numbers above are therefore not an independent test. The next quiet sample (any other pilot10k stars) is.

## 3. The passing candidates
| KIC | P (d) | z | A_refl / A_beam / A_ellip (ppm) | M sin^2 i ellip. | verdict |
|---|---|---|---|---|---|
| 3851707 | 3.12913 | 5,033 | 7.7 / 100.1 / 74.4 (+-1.8) | 42 MJ (beaming M sin i 76 MJ) | real and coherent, **not a planet**: same amplitudes and phases in all four Kepler years (first harmonic 97-107 ppm, phase -33 to -39 deg) and in SAP flux (93 / 68 ppm); no KOI, TCE or Kirk EB entry. Strong beaming with almost no reflection is a faint, massive companion: a non-eclipsing low-mass star (or a brown dwarf at 3 d, which would be rare). Worth a BEER-binary note, not a planet claim. |
| 12109451 | 0.57784 | 93 | 3.1 / 1.9 / 9.9 (+-1.1) | 0.2 MJ | probably noise/systematics: the P/2 term varies 7-18 ppm between years with drifting phase, and SAP flux shows nothing at this period. |
| 7890486 | 0.91574 | 37 | 4.2 / -0.8 / 4.2 (+-1.0) | 0.2 MJ | noise level (phase scatter 51 deg). |
| 7733217 | 1.71501 | 31 | 3.6 / -0.2 / 3.9 (+-1.0) | 0.5 MJ | noise level (phase scatter 62 deg). |

The strongest rejected coherent signal, KIC 5385548 (5.544 d, z 1,521, an ellipsoidal-like 140 ppm term, per-
quarter phase scatter 4 deg), fails only on mass (ellipsoidal mass 107 MJ): a stellar binary or a coherent
pulsation, not a planet. Typical spot stars fail several tests at once (e.g. incoherent + subharmonic +
one-harmonic + rotation).

## 4. Vetter check: are hot-Jupiter occultations thrown out as eclipsing binaries?
`tools/analysis/vet_periodic.py` (v2.3) fails `secondary` only when the best phase 0.1-0.9 box dip has
sec_sig / sqrt(max(1, null_chi2red)) >= 5 **and** sec_depth > 3 % of the transit depth. Run on the real light
curves at the DR25 ephemerides:

| star | transit depth (ppm) | secondary depth (ppm) / phase | sec_sig | ratio | verdict |
|---|---|---|---|---|---|
| HAT-P-7 | 5,600 | 53 / 0.504 | 31 | 0.95 % | pass (all tests) |
| KOI-13 | 3,911 | 80 / 0.512 | 59 | 2.0 % | pass (all tests) |
| Kepler-76 | 3,694 | 35 / 0.507 | 10 | 0.94 % | pass (all tests) |

The occultations are detected at high significance, so the 3 % depth ratio is what saves them; KOI-13 is within
a factor 1.5 of the cut. The ratio is Ag (R*/a)^2 plus thermal emission over (Rp/R*)^2, so the vetter would wrongly
fail hot Jupiters with a/R* below ~4-5 and a high Kepler-band albedo or strong thermal emission (the ratio
reaches ~6 % for Ag = 1 at a/R* = 4), and grazing transits, where the transit is shallower than (Rp/R*)^2.
The antiphase (phase-0.5) test does not fire (|ph05_frac| 0.01-0.02, cut 0.4). Suggestion, not done here: when a
secondary fails, compute the implied Fp/F* and geometric albedo from the transit fit and keep it as a
warning when it is physically possible for a planet (Fp/F* below (Rp/a)^2 plus a blackbody day side).

## Reproduce
```
python3 tools/analysis/glow_search.py --list KNOWN.txt --cache CACHE --out known3.csv --known KNOWN_EPHEM.csv --workers 3
python3 tools/analysis/glow_search.py --list QUIET.txt --cache CACHE --out quiet.csv --known data/known/dr25_koi_ephem.csv --workers 4
python3 tools/analysis/vet_periodic.py KNOWN_EPHEM.csv --outdir vet --cache CACHE
```
The quiet list is in `data/lists/glow_quiet340.txt`.
