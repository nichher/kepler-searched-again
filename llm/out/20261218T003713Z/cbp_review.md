Real bugs:

- **`cbp_search.py:221-223` — injection `cover` flag is inverted.** `masked=1` when the injection falls in an eclipse/glitch/gap, then `cover` is set to that value. Thus unmasked injected events get `cover=0` and fail `cover >= 0.75`, while masked injections get `cover=1` and pass. Fix: keep a separate `masked` column, or set `cover = 0 if masked else 1` (or remove `kind='inj'` from the same clean path).

- **`cbp_group.py:44-47` — control-star count is not “every searched star”.** With the status file, only lines containing `' ok '` are counted; stars returned as `eclipse-mask`, `fold-fail`, etc. (and no-event processed stars) drop out of `nctl`. Example: 100 `eclipse-mask` stars plus 10 `ok` stars gives `nctl=10`, not 110, so `k` and the flipped threshold are wrong. The fallback also counts only KICs with surviving events. Fix: define eligibility explicitly and count all non-known processed status rows in the denominator; at minimum include `eclipse-mask` rows. Do not derive `nctl` from event-bearing stars only.

- **`cbp_group.py:92` — periodic-string tolerance scales with the multiple, contrary to the 0.05 d stated test.** The right side is `0.05 * max(1, round(x/p0))`, so for a spacing near `10*p0` the allowed deviation is 0.5 d, not 0.05 d. Concrete: spacings `[1.0, 10.4]` with `p0=1.0` pass (`|10.4-10|=0.4 < 0.5`) and are labelled periodic although 10.4 d is not an integer multiple within 0.05 d. Fix: use `abs(x/p0 - round(x/p0)) * p0 < 0.05` (absolute days), or use a documented relative tolerance instead.

No other real bugs found in the checked areas.
