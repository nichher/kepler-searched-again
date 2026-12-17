# Weirdness search pilot (Kepler long cadence)

Question from Nick (Dec 16): could Kepler's four years on one patch of sky have caught something that is not a
star, not a planet and not a glitch? This pilot ranks light curves by how unlike all the others they are, throws
out known instrument effects, and checks by eye what is left at the top.

Branch `claude/project-thread-mmc472`. Not merged, nothing published.

## How it works

1. **Data** (`tools/analysis/weird_fetch.py`): all long-cadence quarters for a star from STScI's public S3 mirror
   (free, no account). Keeps time, PDCSAP flux, SAP flux, quality flags and quarter.
2. **Glitch filter** (`weird_features.py: clean`): drops cadences with hard quality flags (attitude tweak, safe
   mode, coarse point, Earth point, momentum dump, manual exclude, stray light and three more), the half day after
   and before every gap longer than half a day (thermal settling, pre-safe-mode drifts), and lone one-cadence
   outliers (cosmic rays).
3. **Features** (about 20): overall amplitude and skew, how much of the variability one period explains
   (Lomb–Scargle then a fold), what is left after that, and the dips and brightenings in what is left (how many,
   how deep, how long, how uneven, whether they repeat).
4. **Score** (`weird_score.py`): each feature is turned into a rank-normal score against a random reference
   sample (the answer-key stars are kept out of it). Weirdness is the mean of two percentiles: an isolation forest,
   and the root-sum-square of the three most extreme features.
5. **Labels on the ranked list**:
   - `glitch?_shared`: the star's strongest events fall on the same day as events in many other stars more often
     than chance (local Poisson test). The spacecraft, not the star.
   - `glitch?_pdconly`: the event is in the cotrended PDC flux but not in the raw SAP flux.
   - `glitch?_ramp`: one quarter has a huge start-to-end step and the others are flat (a PDC failure).
   - `glitch?_rollband`: the events sit on cadences flagged for rolling-band noise.
   - `glitch?_q01`: most of the strongest events fall in Q0 or Q1, which carry early-mission settling (added Dec 17;
     it removes 3 of the missed instrument cases below and flags 54 of 9,890 stars).
   - `known_signal`: a DR25 KOI or TCE already explains the star.
   - `periodic_variable`: one period explains 80% or more of the variability.
   - `unexplained`: none of the above.

## Answer key

`data/weird_pilot/known.csv`: 30 stars that a good weirdness search should find: Boyajian's star, two
disintegrating planets, two exocomet hosts, five self-lensing binaries, KOI-54 and 17 other heartbeat stars, and
two Kepler supernova host galaxies.

## Pilot run (Dec 17)

9,890 stars scored: the 30 answer-key stars plus 9,860 random Kepler targets (120 of 10,028 downloaded had too
little clean data). Features took about 1.2 to 1.5 s per star per core. The top 300 are in
`data/weird_pilot/ranked10k_top300.csv`.

### Does it find the known oddballs?

Ranks below are among the 9,860 random stars (1st = weirdest).

| Star | What it is | Rank |
|---|---|---|
| KIC 8462852 | Boyajian's star | 6 |
| 18 heartbeat stars | eccentric binaries | 24, 39, 50, 67, 67, 155, 204, 229 (KOI-54), 261, 569, 683, 684, 813, 868, 1099, 1112, 1344, 3287 |
| KSN 2011a host | supernova galaxy | 313 |
| KIC 12557548 | disintegrating planet | 981 |
| KIC 3542116 | exocomet host | 1096 |
| KOI-3278 | self-lensing binary | 1301 |
| KSN 2011d host | supernova galaxy | 3160 |
| other self-lensing, exocomet, disintegrating | | 1934 to 9041 |

It is strong on big, irregular changes (Boyajian's star top 0.1%, most heartbeats top 3%) and weak on small
signals that repeat like a transit. Those are the planet search's job, so the two searches cover each other.

### What fills the top 300 (random stars only)

- 165 flagged as likely glitches: 121 shared-day events (the same moment in many stars), the rest PDC-only
  events, quarter ramps and rolling-band noise.
- 80 already explained by a DR25 KOI or TCE (eclipsing binaries, big planets).
- 23 strongly periodic variable stars.
- 22 unexplained.

### The unexplained ones, checked by eye

30 plots (the 22 above plus the next few) in plain words:

- **Flares, about 10** (10452840, 11752690, 4136992, 4554789, 5273125, 10538002, 10069378, 8278314, 3861049,
  5898706): a sudden spike that fades over an hour or two, in both SAP and PDC. 10538002 brightens by 40% for one
  cadence. Real and ordinary.
- **Large slow swings, 6** (2995888, 8265311, 10881429, 4164738, 11351036, 7551610): tens to hundreds of ppt over
  weeks. Red giants or semiregular variables; several have data in only a few quarters.
- **Missed instrument effects, 8** (10527172, 8351193, 8740359, 6889764, 5854092, 10131856, 6389215, 7662831):
  steps and jumps next to flagged cadences, early-mission settling in Q0 and Q1, and one very noisy segment. The
  glitch filter needs a stricter rule for Q0/Q1 and for flagged-cadence clusters.
- **Big repeating bursts, 3** (10652134, 8869302, 8525674): smooth brightenings of 50 to 100 ppt lasting about half
  a day, every 1 to 2 days, uneven in height. Most likely pulsating stars whose modes beat together (or Be stars).
  Not in a quick web search; worth a catalog check.
- **Worth a closer look, 3**:
  - KIC 8386982: a lopsided brightening of about 1 ppt that repeats every ~36.2 days, not in DR25. Shape of a
    heartbeat star (an eccentric binary), which would be a new one if no EB catalog lists it.
  - KIC 11953267: about 100 ppt flickering through Q3 to Q7 that stops near BKJD 720, also in SAP. Possibly a
    nearby star leaking into the aperture in some seasons.
  - KIC 8647629: sharp one-day peaks on a 2.5-day spotted star, also in SAP. Possibly two stars beating.

Nothing in this sample looks artificial or unexplainable. That is the expected result for 10,000 stars:
Boyajian's star was one in 150,000.

### Known problem elsewhere in the repo

`tools/make_ses.py` (the gate-3a stand-in, not the main search) keeps manual-exclude (256) and Argabrightening (64)
cadences because its quality-bit labels are shifted. It does not touch the main search's results. Not changed here.

## Cost of a full run (~200,000 stars)

- Download about 3 s per star per thread; features about 1.2 to 1.5 s per star per core.
- On 20 free GitHub Actions runners (4 cores each), streaming without keeping the cache: about 1.5 to 2 hours,
  **$0**. It has to wait until the comet full run frees the runners.
- Scoring and the shared-day test then take minutes on one machine.
- Alternative: Vultr or Oracle CPU, a few dollars. No GPU needed.

## Next steps if continued

1. Stricter glitch rules for Q0/Q1 settling and clusters of flagged cadences.
2. Check KIC 8386982 and the burst stars against the Villanova EB and heartbeat catalogs (not reachable from this
   sandbox).
3. Full run on the free runners, then eye-check the top 100 unexplained.
