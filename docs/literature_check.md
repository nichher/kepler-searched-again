# Literature and archive check of our candidates

Checked 16 Dec 2026, by `tools/analysis/lit_check.py` (its own stage after the vetter; see the README's
"Literature check" section). Full per-signal output: branch `lit-check-out`, `candidates/latest/lit_check.csv`
and `.md`.

## Short answer

**All five leading signals are still new.** No catalogue, archive table or paper that we could reach reports a
signal at their periods (or at 2x, 1/2, 3x, 1/3, 4x or 1/4 of them):

| Star | Our signal | What is already known on the star | Verdict |
|---|---|---|---|
| KIC 7287677 | 24.2479 d, ~1.1 Earth radii | NASA candidate K04815.01 at 18.3722 d (and its TCE); nothing at 24.25 d. Its 22 SIMBAD-linked papers are all surveys or KOI-sample catalogues. | still new |
| KIC 11259686 (Kepler-512) | 18.5238 d | Kepler-512 b at 34.4359 d; 18.52 d is not an alias of it. 56 linked papers, all KOI, CKS or TTV catalogues (one is Tenenbaum+2012's Q1-Q3 TCE list, which would hold the 34.4 d planet). | still new |
| KIC 12166755 | 22.9120 d | no KOI or TCE; 7 papers, all rotation or flare catalogues. | still new |
| KIC 11822200 | 41.0522 d | no KOI or TCE; 1 paper (an occurrence-rate sample). | still new |
| KIC 10284655 | single 15-hour transit | no KOI or TCE; 3 rotation and activity catalogues; not on any published long-period or single-transit list we hold. | still new |

The two downgraded long-period signals (KIC 8056914 at 495.5 d, KIC 4356441 at 472.6 d) are not in any catalogue
either. KIC 8056914 has six DR25 TCEs between 184 and 492 d, none at our periods.

## Everything else (245 signals on 236 stars)

| Label | Signals | Meaning |
|---|---|---|
| KNOWN | 5 | someone already reported this signal (table below) |
| EB_STAR | 7 | the star is a known eclipsing or spectroscopic binary at another period |
| IN_PAPERS | 208 | papers mention the star, but no catalogue or paper we reached has our period; nearly all are survey catalogues (4 of these had a source fail) |
| NEW | 25 | no catalogue entry and no paper at all (2 of these had a source fail) |

The 25 on stars nobody has written about: KIC 10029231 (3 glow signals near 0.77 d), 10412054, 10465268
(370.8 d, main run, over 50 days so likely noise), 11673668 (4.619 d, main run), 12216495, 2580645, 4953626,
5568100, 5824126, 6585606, 6630226, 6954041, 6954606, 7694531, 8044433, 8175049, 8196963, 8264198, 8289770,
8331180, 8396299, 9593536 and 9654946 (glow survivors unless marked).

## Already known: drop or relabel these

| Star | Our signal | Already reported as |
|---|---|---|
| KIC 7037405 | 207.11 d (passed main06-09 vetting) | a known red-giant eclipsing binary at 207.15 d (Kirk et al. 2016 catalogue; Gaulme et al. 2016; Brogaard et al. 2018). Our old cross-match missed it because of the catalogue bug below. |
| KIC 8867434 | 5.0697 d (main06-09 pass) | ARPS candidate KACT 73 at 5.069553 d (Caceres et al. 2019, AJ 158, 58). |
| KIC 7592165 | 8.9410 d (main06-09 pass) | 4x ARPS candidate KACT 55 at 2.235186 d (Caceres et al. 2019): likely the same signal, found by us at four times the period. |
| KIC 5566612 | 2.7104 d (glow survivor) | non-transiting hot Jupiter candidate at 2.7099 +/- 0.002 d from its phase curve (Millholland & Laughlin 2017, AJ 154, 83). |
| KIC 8016222 | 5.608 d (glow survivor) | already published binary star (known before this check). |

## Eclipsing binaries on the star (signal at another period)

KIC 9029486 (KOI-7126, EB at 6.2772 d), 7258889 (EB at 0.9039 d; TESS also flags it), 7257373 (KOI-6034, EB at
10.4669 d), 10026458 (KOI-6076, EB), 8016222, 7974841 (HD 187139) and 6344983 (spectroscopic binaries). Our
signals on these stars need an extra blend and binary check before anyone calls them planets.

## Hints worth a look (not verdicts)

Some of our periods are simple fractions of a known signal on the same star, which can mean we picked up a
harmonic: KIC 12105744 (6.7886 d is 1/5 of its TCE at 33.9433 d, to 3 parts in a million), 6277594 (2/9 of
false-positive KOI-5255 at 3.6612 d), 7541746 (3/7 of false-positive KOI-6886 at 4.1747 d), 5471688 (1/9 of
false-positive KOI-3499 at 12.428 d, an eclipsing binary that also contaminates neighbours 5385575 and 5385773).
With many signals per star, some of these will be chance.

KIC 12307455 (5.5976 d) was one of the targets of Kunimoto et al. 2020's search of all Kepler data, imaged with
adaptive optics and then dropped as not a planet candidate; the paper gives no period for it, and its VizieR
table cannot be reached from here. Treat it as previously looked at.

## The catalogue bug this check found

`tools/analysis/xmatch_known.py` read Kepler eclipsing-binary catalogue rows (Kirk et al. 2016) with zero-padded
KIC numbers ("07037405") and never matched them: 2,494 of the catalogue's 3,206 rows were invisible. Fixed on
this branch (it now compares `int(kic)`). Anything that used `xmatch_known` before this fix (vet outputs,
`tess_inputs.py`, `pilot_summary.py`, the false-alarm summary on branch `fa-analysis`) may have missed a known
eclipsing binary and should be rerun. `glow_summarize.py` converts KICs itself and was not affected.

## What each source gave (236 stars, 245 signals)

| Source | Answered for | Notes |
|---|---|---|
| Local catalogues | 236 | all KOI deliveries, Q1-Q16/DR24/DR25 TCEs, Kirk+2016 EBs, plus candidate tables from ARPS (Caceres+2019) and Millholland & Laughlin 2017, and published long-period lists |
| NASA Exoplanet Archive | 236 | KOI, TCE, TOI and planet tables; no candidate at a known period apart from those above |
| ExoFOP (TESS) | 230 | the Kepler ExoFOP site is retired; TESS ExoFOP finds no TOI or CTOI at our periods |
| SIMBAD | 236 | via the Harvard mirror (the CDS host turns GitHub's runners away); gives object types and every linked paper |
| arXiv | 236 | papers that name the star are listed with the others |
| OpenAlex | 236 | free tier is about 100 searches a day, so answers are saved between runs |
| ADS full text | not run | needs a free ADS token saved as repository secret `ADS_TOKEN` |
| Semantic Scholar | not run | answers 429 without a key; needs secret `S2_API_KEY` |

"IN_PAPERS" is the most common label because SIMBAD links almost every Kepler star to survey catalogues. For
the leads above, every linked paper title was read; none reports a transit at our period.

## Still open

- ADS full-text search would catch papers that mention a star only in a table that SIMBAD did not index. It
  needs a free ADS account and the token saved as the repository secret `ADS_TOKEN`.
- Independent searches whose candidate tables we have not loaded (Kunimoto+2020, Tenenbaum+2012's Q1-Q3 TCE
  list, Planet Hunters papers) are flagged in `lit_notes` for a by-hand comparison.
- For KIC 7287677, "Characterization of Low-mass Companions to KOIs observed with APOGEE-N" (2023ApJS..265...50C)
  includes KOI-4815; worth reading for any sign of a stellar companion.
