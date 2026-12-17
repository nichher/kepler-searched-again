**Severity: major — two correctness blockers plus one scaling gap.** The design direction is reasonable (use the stable pooled estimator where a sky offset cannot cancel), and for `0 < CROWDSAP <= 1` dividing by crowding only makes the pooled offset larger, so it does not generally weaken the v2.3 detector-frame catch. The implementation has holes.

1. **`_mirrored` is computed from the wrong quarters and treats missing WCS as “not mirrored”.**  
   Quote: `cds_seen.append(cd)` is done before `if k == 0 or C3 is None: ... continue`, before the `CROWDSAP <= 0` skip, and `_mirrored` starts with `if len(cds) < 2: return False` and compares only `cds_seen`.  
   Concrete failure: a module-13 star has transits in Q1, Q2, Q3; Q2 has the mirrored matrix but its WCS is missing (or Q2 has no usable in-transit cadences). Q1 and Q3 have the same orientation, so `_mirrored=False`; the pooled shift includes Q2, cancels part of the real offset, and the new verdict lets the blend pass. The old v2.4 sky fit could still have failed from Q1+Q3 if `n_fit>=2`. Conversely, a long-period star with one transit quarter but a mirrored WCS in a no-transit quarter gets `cen_mirrored=1`; `use_sky=True`, and the one-quarter branch only warns, although the pooled shift over the actual transit quarter cannot cancel and v2.3 could have failed it.  
   Fix: determine orientation only from quarters contributing in-transit cadences/WCS to the pooled shift, not every quarter with a finite header; if a contributing quarter lacks WCS, do not conclude “not mirrored” — mark orientation unknown and either use a conservative pooled rule with a named warning or handle the missing quarter conservatively.

2. **`CROWDSAP <= 0` makes the pooled offset NaN without marking it indeterminate.**  
   Quote: `if np.isfinite(cwi) and cwi <= 0: out['cen_offset_pix'] = np.nan`, followed by `out['cen_offset_pix_det'] = out['cen_offset_pix']`; no `cen_offset_indeterminate` is set.  
   Concrete failure: with missing WCS and in-transit `CROWDSAP<=0`, `sky is None`, `cen_*_indeterminate` remain unset, `pooled` is false, and verdict silently evaluates no centroid test (`nan > 3` is false). Old v2.3 compared the unscaled detector offset and could fail a contaminant here. The comment says “<=0 -> indeterminate”, but the code does not record that.  
   Fix: set a named indeterminate flag/warning whenever the pooled offset is invalidated by non-positive CROWDSAP, before the sky branch, so the pooled fallback/indeterminate logic and warnings are correct.

3. **The pooled scaling uses `crowd_intr`, which is conditioned on valid SAP.**  
   Quote: `crowd_intr = mean(cr[ci])` where `ci = intr & np.isfinite(sres) & np.isfinite(cr)`.  
   If SAP is missing/invalid but CROWDSAP and PDC/centroids are valid, `crowd_intr` is NaN and the pooled offset is left unscaled, contrary to the stated “missing CROWDSAP -> 1” fallback. This can understate a blend by `1/CROWDSAP`; v2.3 also understated it, but the new scaling is not actually applied. Fix: compute the centroid crowding factor over the in-transit centroid cadences independently of `sres`, or fall back to the median `crowdsap`.

4. **Orientation threshold is broader than “mirrored”.**  
   `np.linalg.norm(c - c0) > 0.25 * n0` triggers at about 14° rotation for equal-scale matrices, and compares everything to `cds[0]`; one bad first-quarter WCS or a modest scale/rotation mismatch sends an ordinary star back to the unstable sky rule. This recreates the planted-planet failure mode. Use determinant sign for true reflection and a much more targeted rotation/cancellation test (e.g. cosine of the mapped axes near negative), or a robust median/medoid matrix rather than the first quarter.

The warning logic itself is mostly coherent: unconfirmed sky failures warn, `centroid-disagree` is restricted to `use_sky`, and pooled/indeterminate fallbacks still use detector values. But the `_mirrored` false negatives and the unflagged non-positive-CROWDSAP path are real pass/fail holes.

**Don't merge** until items 1–2 are fixed (3–4 strongly recommended).
