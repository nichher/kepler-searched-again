## High

- **1-minute status overstates a negative planet claim.** README: `no 1-minute planet` and table `Done; **no new planet**`. Source `short_cadence.md`: “two signals of interest left… both more likely stellar or a fainter neighbour than a planet. Nothing has been ruled a planet.”  
  **Change to:** `no 1-minute planet claim; two signals of interest remain unresolved` and table status `Done; two signals of interest remain unresolved; no planet claim`.

- **“Complete” stretch-goal list is contradicted.** README: `all are listed here, failures included, so the record is complete`; status: `everything else we tried… is under Stretch goals`. Sources contain omitted side projects: planet-host sub-threshold stage (`FREEZE.md` 16:47, 17:47), ultra-short-period `uspk1`/all-star USP pass (`FREEZE.md` 11:45, 15:35), vision/LLM triage calibration (`FREEZE.md` 09:05, 16:30), and Oracle/Vultr/RockPro64 NASA-path/hardware comparisons (`FREEZE.md` 15:35, 18:37).  
  **Change to:** `the main side projects are listed here; this list is not exhaustive` and status `the main side projects are under Stretch goals`; or add rows/links for those omissions.

- **K2 follow-up status contradicts source.** README: `Search done; Gaia, community catalogs (Kruse 2019, Zink 2021) and papers being checked`. `results/k2/README.md`: `Not done: Gaia DR3 neighbour/RUWE check… community K2 candidate catalogs… pixel-level centroid checks.`  
  **Change to:** `Search done; follow-up not done: Gaia, community K2 catalogs, pixel-level centroid checks.`

## Medium

- **K2 cost unsupported by given files.** README: `Within the $11 approved (exact figure on Vast's bill)`. No K2 cost or $11 approval appears in the given K2 README or PR #12 comments; the comments only ask for K2 cost.  
  **Change to:** actual Vast figure, or `Cost not stated in the given sources`.

- **K2 method omits reruns.** README: `10 RTX 3090s on Vast`. Source: `10 RTX 3090s on Vast plus two smaller reruns for chunks whose results did not copy back.`  
  **Change to:** `10 RTX 3090s on Vast plus two smaller reruns`.

- **Background-stars row says “planet hosts” for KOI hosts.** README: `38 of 50 known planet hosts were recovered`. Source: `38 of the 50 searchable DR25 KOI hosts… had their KOI recovered`.  
  **Change to:** `38 of 50 searchable DR25 KOI hosts were recovered`.

- **Background cost is stage-2 cost, not total as written.** README: `$4.70 of a $30 cap`. Source: stage-2 cost `about $4.70`; earlier spend includes about `$0.40` Vultr and `$0.30` `kbcost`.  
  **Change to:** `Stage-2 cost about $4.70; cap $30 (earlier spend not included here)`.

- **Short-period triage counts are unsupported.** README: `6 planet-like, 2 unclear, the rest blends, eclipsing binaries or the star itself`. No such 6/2 counts appear in the given PR #12 comments or candidates files; the supported part is that old centroid-based blend calls need rechecking.  
  **Change to:** remove the counts or replace with `triage result counts not stated in the given sources`; keep `blend calls using the old centroid score no longer hold`.

- **Glow result numbers and rerun wording are unsupported/contradicted.** README: `102 survivors, 55 of them known` and `run is being redone on the remaining stars with the fixed code`; cost `First run $4.86; rerun about $5…`. Given `FREEZE.md` supports `151,734-star run`, but says it `needs a rerun with this code, not only a rescoring (finding 1 can be rescored…)`; no 102/55 or those costs appear.  
  **Change to:** `151,734 of 200,038 stars covered; rerun with fixed code still required; earlier 102/55 counts not supported by given files` and `cost not stated in given sources`.

- **TESS/RV row overstates RV search.** README: `published RV surveys` and `No RV data decides any lead`. Given files support TESS checks and, for KIC 10284655, no spectra in listed surveys; they do not support a broad published-RV-survey search or a conclusion for every lead.  
  **Change to:** `Looked for leads in TESS data; no RV datum in the given files decides any lead.`

- **Literature row overstates coverage.** README: `for every signal of interest`. Source supports a literature/catalogue check of candidate/glow signals; K2 row says Gaia/catalog/papers still to check.  
  **Change to:** `Searched papers and NASA archive tables for the main/glow signals of interest (K2 follow-up pending).`

- **Self-lensing result overstates “pilot stars.”** README: `nothing new on the pilot stars`. Source: `No self-lensing candidate from the first 4,349 stars.`  
  **Change to:** `nothing new in the first 4,349 pilot stars searched`.

- **1-minute GPU-hours stale after merge correction.** README: `About $7 (15.8 GPU-hours)`. Source: `this moved the GPU fold total from 56,823 s to 60,223 s` = about 16.7 GPU-hours after merging.  
  **Change to:** `About $7 (about 16.7 GPU-hours after merging; 60,223 s)`.

## Low

- **Unsupported cost cells.** Given files do not support these cost claims: Glow `$4.86`/`about $5`; False-alarm `Small part of the main-run cost`; TESS/RV `Free`; Literature `Free`; Self-lensing `Small`; ExoMiner `Free`; Re-whitening `Small`; Short-period triage `Free` unless “free” means no paid spend stated elsewhere.  
  **Change to:** `Cost not stated in given sources` or cite the ledger/bill.

- **Glow description omits ellipsoidal modulation.** README: `Reflected light and Doppler beaming`. Source includes `reflection, beaming and ellipsoidal modulation`.  
  **Change to:** `Reflected light, Doppler beaming and ellipsoidal modulation`.

- **ExoMiner status “Dropped” is stronger than source.** README: `Dropped`. Source: `cannot score our new signals; we use the published DR25 per-TCE scores instead.`  
  **Change to:** `Not usable for new Kepler signals; used published DR25 per-TCE scores instead.`

- **“Glow rerun (last shard finishing)” not confirmed in given files.** Source comments say glow rerun is running/queued; no “last shard finishing” statement in given files.  
  **Change to:** `glow rerun in progress` or add the source for “last shard finishing.”

## No material issue found

- **Centroid check row:** matches PR #12 comments: v2.3 null medians 6–26σ, calibrated no star ≥3σ, errors 1.2–15″, `centroid inconclusive`.
- **False-alarm counts:** 17,856 stars, under-50 d 27 real vs at most 11.6/12 noise; over-50 d about noise; matches `FREEZE.md`/README.
- **K2 funnel counts:** 430,745/431,030; 172; 0 pure-noise; 79/49/6/38; matches `results/k2/README.md`.
- **1-minute counts:** 5,297 stars, 24,254 star-months, 3,448 detections, 1,498 known matches, 46 found/18 missed, 67 unflagged rows; matches `short_cadence.md`.
- **Re-whitening:** 54/129 vs 64/129 and `Not adopted` supported.
- **Faster fold:** rewritten kernel slower; supported by `FREEZE.md` (`2–3x slower`, not merged).
- **Background stage-2 result:** 1 real vs 2 flipped passes; 38/50 KOI-host recovery; supported.
