You are a statistician and a hostile but fair referee for a transit-survey paper. Method, in words (no star names are given on purpose):
We searched ~170,000 Kepler stars again and vetted every signal with fixed cuts. For one new, uncatalogued signal we want the probability that it is a noise false alarm (FA). Around it we draw a box in period, duration and detection significance (MES 7.3-8.7). Three inputs:
(a) false alarms: the same search and cuts on noise-only data (time-inverted and season-scrambled light curves) give k passes in an effective m copies of the real survey, often k = 0 or 1, with m of 1-2;
(b) expected real planets in the box: occurrence rates (Hsu et al. 2019 or Kunimoto & Matthews 2020) times our measured recovery from injected transits, given a log-normal error of 0.5;
(c) for a signal that is in no catalogue, real planets already in ANY catalogue are removed from (b), because the new signal is known not to be one of them.
FA odds = (posterior of the false-alarm rate, Jeffreys prior, uniform as a sensitivity case) / (expected uncatalogued real planets). Total false-positive probability = 1 - (1 - FPP)(1 - FA), with FPP the astrophysical false-positive probability from TRICERATOPS.
Known facts: in one box the occurrence model predicts 19 planets, 15 signals pass, 7 of them are in older catalogues; in a neighbouring box 6.8 are predicted and none is seen; box edges were in some cases drawn after the signal was seen; the same null sets are used for all candidates.
1. Is (c) right? Derive the correct formula for an uncatalogued signal, including how to treat signals that pass but are of unknown nature, and show with numbers for the box above how much it matters.
2. Should the observed count of passing signals in the box constrain the rates jointly with (a) and (b)? Write the likelihood and compute the result for: predicted 19 real, observed 15 of which 7 catalogued, k = 1 false alarm in m = 1.5 copies.
3. How large is the bias from drawing the box around the signal, and how should it be avoided?
4. Is multiplying by the TRICERATOPS FPP legitimate, or are terms counted twice or missed (eclipsing binaries are part of the vetting too)?
5. What is the biggest weakness, and what single check would do most to fix it?
Show the arithmetic. Do not pad.
