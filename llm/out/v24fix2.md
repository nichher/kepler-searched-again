1. **Correct** — `dref * x['cq'] / sqrt(vd_sel)` now matches the CROWDSAP-scaled `vd_sel`; `cq` is always finite before storage (NaN/>1 clamped to 1, <=0 quarter skipped), and null-fit `fix_dq` quarters reuse the same quarter’s CROWDSAP.
2. **Correct** — uncalibrated mirrored stars now warn `centroid-sky-offset` (+ `centroid-check`) when the sky offset is fail-level but the pooled rule does not fail; unmirrored uncalibrated stars remain unchanged, and duplicate warnings are guarded.
3. **Correct** — legacy rows initialize `cen_sig_det`/`cen_offset_pix_det` from the old detector-frame names; v2.4/no-WCS rows already have those keys, the in-place write only adds the missing diagnostic keys, and warning duplication is avoided.

No new real bug found.
