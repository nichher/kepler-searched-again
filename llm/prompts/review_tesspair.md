You are reviewing a small pilot that tests whether TESS full-frame images can pin down the period of a long-period planet that Kepler saw transit only once.
Method: tess_deep.py (excerpt attached, lines 440-560 of the file) scans trial periods P in [pmin, pmax] from the single Kepler transit time t1; for each P it stacks TESS data at t1 + n*P and gives a Bayes factor; periods are labelled Kepler-excluded, TESS-excluded (BF <= 1/100), TESS-supported (BF >= 100) or open.
The patch adds `_ranges()` so the JSON keeps all contiguous runs of supported / excluded periods (not just the first 50 periods).
tess_pair_list.py builds the test list: confirmed long-period Kepler planets as periodic "controls", the same planets re-entered as one transit ("pseudo-singles", the transit nearest MJD 55700, pmin = max(30, 0.55 P), pmax = min(5000, 2.5 P)), and 4 of our own single-transit leads.
tess_pair_eval.py scores it: for a pseudo-single, is the true period inside a supported range (within tol = duration / (2 n_cycles))? Is it wrongly inside an excluded range? Which P*n/m aliases are supported?

Questions:
1. Is `_ranges()` correct (off-by-one at the ends, the max_n trimming keeping original order)?
2. In tess_pair_list.py: is the pseudo-single epoch right (koi_time0bk is BKJD; MJD = BKJD + 2454833 - 2400000.5)? Is pmin = 0.55 P a sensible choice given that Kepler excludes P/2 by measurement, and does anything in analyse_single make pmin/pmax choices bias the result?
3. In tess_pair_eval.py: is the tolerance for "true period hit" sensible, and are there scoring errors (e.g. how `true_excluded` is defined, key matching between JSON and input.csv by (kic, kind, name) where tess_deep turns kind 'control' rows into name tags)?
4. Anything in analyse_single that would make the pseudo-single test pass or fail for the wrong reason (e.g. the attenuation factor, the depth used, the Kepler exclusion using the same event).
List bugs as high / medium / low with file:line. Be concise; no praise.
