Real issues found:

1. **Three shuffled epochs are not enough to estimate λ for a tail test at p < 1e-3 — line 149, used at 158.**  
   `lam` is the mean of only three random counts, then treated as the exact null expectation. Near the decision boundary this is wildly noisy. Concrete example: two eligible other sources at P ≈ 30 d give true λ ≈ 0.067 and observed `coinc = 2`; the true tail probability is about 2e-3 (Bernoulli about 1.1e-3), i.e. not significant. With probability `exp(-3*0.067) ≈ 0.82`, all three shuffles happen to give zero, so `lam = 0`, the floor makes it 0.001, and `poisson.sf(1, 0.001) ≈ 5e-7`, incorrectly reclassifying the row as systematic.  
   Fix: compute the null expectation analytically, or use many more shuffles and a proper permutation/Monte-Carlo p-value (with uncertainty correction); do not plug a three-sample mean into a 3-sigma tail formula.

2. **Poisson is not generally the distribution of a count of distinct sources — line 158.**  
   With one row per candidate source the count is a sum of Bernoulli variables, and with several rows per source it is a sum of “at least one row matched” Bernoulli variables. Poisson is only an approximation when there are many rare candidates. Example: two other sources each with match probability 0.025, so λ = 0.05; observing both has exact probability 0.025² = 6.25e-4, below the threshold, while `poisson.sf(1, 0.05) ≈ 1.2e-3`, so the code misses a systematic.  
   Fix: use a Poisson-binomial calculation from per-source match probabilities, or a Monte-Carlo/permutation null rather than relying only on the mean. Poisson can be retained only when the candidate count is demonstrably large and probabilities small.

3. **The edge bins can never be pile-ups because of `mode='nearest'` — line 153.**  
   At bin 0 or 299 the 31-bin window contains 16 copies of the edge value itself and 15 neighbours. Therefore the median is always the edge value, so `h > 3 * base` is false even if that bin is a huge spike. Concrete failure: 20 detections at exactly 30 d (or exactly 0.5 d), with zero neighbours, satisfy `>=20` and would satisfy `>3×median`, but `base` becomes 20 and the row remains `new`.  
   Fix: use a boundary treatment that does not duplicate the edge bin 16 times, e.g. `mode='reflect'`, zero padding, or an explicitly truncated running median.

4. **Periods outside [0.5, 30] are ignored by the histogram and then clipped onto its edge bins — lines 150–155.**  
   `np.histogram(np.log(_P), lb)` drops periods <0.5 or >30, and `np.clip(...)` maps them to bin 0 or 299 as if they belonged there. Thus a pile-up at e.g. 35 d can never be flagged, even if the rule is meant to apply to all detections. Exact 0.5 and 30 d are counted by `np.histogram` (last bin inclusive), and the interior `digitize()-1` indexing is correct. Currently the clipping does not create a false positive only because bug 3 makes both edge `pile` values always false; fixing bug 3 without masking would expose it.  
   Fix: either extend the histogram to cover the actual period range, or explicitly mark out-of-range rows as not in a pile-up (`valid = ...`) instead of clipping them into edge bins.

Correct parts:

- **Leak speed-up (lines 104, 113–123) is equivalent.** `leaks_by_pid[pid]` contains exactly the earlier rows that the old scan selected (`same pid`, `cls == 'leak'`), in the same order, including `repeat:` leak rows. It does not change the priority over direct known-signal matches.
- **Coincidence window speed-up (lines 130–133) is equivalent.** `[P/1.0051, P/0.9949]` is a slightly wider superset of the required `[P/1.005, P/0.995]`, and `_same()` still enforces the exact asymmetric `abs(P/Pother - 1) <= 0.005` test and epoch criterion. The distinct-`pid` rule and the symmetry of `_same` for the two members of a pair are preserved. With `--chance-coinc` off, the CSV output is byte-identical.
- **Shuffle mechanics (lines 139–149) are otherwise right.** Both members of every pair, including the row itself, are randomized; self and other detections of the same source are excluded via the same `pid` set rule; the window/period test matches `_same`. `poisson.sf(c-1, λ)` is the correct `P(X >= c)` convention. The `max(λ, 1e-3)` floor does not change the classification for `c >= 2` because the resulting p is already far below 1e-3; it does, however, make the p-value itself inaccurate.
- **Class changes are not lost.** Only `cls == 'new'` rows are promoted, after which sorting and output use the updated class. Leak/target/betka precedence is unchanged, and no detections are dropped.
- **Minor output claim:** line 173 changes stdout order (`sorted` roles: `field` before `nn`, plus additional roles such as `stage`). The candidate CSV is unchanged without `--chance-coinc`, but stdout is not byte-identical.
