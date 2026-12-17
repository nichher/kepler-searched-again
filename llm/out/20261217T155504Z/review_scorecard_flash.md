**1. `vet_periodic.py` — `vet()` / `verdict()`: SAP/PDC test ignores CROWDSAP**
Quoted: `out['sap_ratio'] = round(sd / depth, 2)` and `elif not 0.5 < g('sap_ratio') < 2: f.append('sap-pdc')`.
For a transit on the target, PDC flux is crowd-corrected but SAP flux is not, so the expected SAP/PDC depth ratio is approximately `CROWDSAP`, not 1. Concrete input: `CROWDSAP=0.2`, injected on-target depth 1000 ppm → PDC depth 1000 ppm, SAP depth 200 ppm, `sap_ratio=0.2`, and a true on-target planet fails `sap-pdc`. This biases scorecard completeness downward for crowded quiet stars and makes the recorded `crowdsap` unused. Fix: compare `sd / (depth * crowdsap)` to 1, or in `verdict()` use `0.5 * crowdsap < sap_ratio < 2 * crowdsap` (with a NaN policy).

**2. `vet_periodic.py` — `load_lc()`: CROWDSAP read from the wrong FITS header**
Quoted: `cw = h[1].header.get('CROWDSAP')`.
In standard Kepler long-cadence FITS files, `CROWDSAP` is a primary-header keyword (`h[0].header`); HDU 1 is the LIGHTCURVE extension. If these files are standard, `cw` is `None` for every quarter, `cwf` becomes `NaN`, `crowdsap` is never populated, and `vet_scorecard.py` falls back to `crowd = 1`. Concrete effect: SAP injection becomes identical to PDC injection instead of being scaled by CROWDSAP, defeating the scorecard’s stated SAP fix. Fix: read `h[0].header.get('CROWDSAP')`, optionally falling back to `h[1].header` if present.

**3. `vet_periodic.py` — `vet()` / `verdict()`: verdict applied to rounded values**
Quoted: `out['snr'] = round(depth / derr, 2)`; `out['odd_even_sig'] = round(...)`; `out['max_frac'] = round(..., 3)`; `out['cen_sig'] = round(..., 2)`; `out['cen_offset_pix'] = round(..., 3)`; and in `verdict()`: `if not g('snr') >= min_snr`.
The comment for `snr_clip` says the verdict uses full precision, but many other metrics are rounded before `verdict()` uses them. Concrete: raw SNR 6.995 rounds to 7.00 and passes; raw `cen_sig` 2.996 rounds to 3.00 and can fail `centroid-offset`; raw `max_frac` 0.4996 rounds to 0.500 and fails `one-event`; raw `sap_ratio` 0.4996 rounds to 0.50 and fails the strict `>0.5` cut; raw light-curve depth 49,999.96 ppm rounds to 50,000.0 and fails `depth`. Fix: keep raw values for `verdict()` (e.g. a separate raw-metrics dict) and round only when writing the CSV, as was done for `snr_clip`.

**4. `vet_scorecard.py` — off-target injection: centroid shift uses constant central depth**
Quoted: `dpix = np.linalg.solve(cd, -depth * src)` then `lc['cx'][sel] += dpix[0]; lc['cy'][sel] += dpix[1]`.
For a limb-darkened/ingress-egress transit, the local dip is not `depth` at every cadence in `intr`; `intr` includes partial cadences and the limb-darkened wings. The injected photocentre shift should be proportional to the local `dip[sel]`, not the requested central depth. Concrete: `b=0.8`, central depth 1000 ppm, mean dip over `intr` may be ~500 ppm; the injected shift is ~2× too large, so the vetter’s implied source offset is overestimated and off blends fail more often. Fix: add `solve(cd, -dip[sel] * src)` per cadence, or scale the constant `dpix` by `dip[sel] / depth`.

**5. `scorecard_summary.py` — SNR-bin denominators exclude setup errors and missing rows**
Quoted: `sel = [... r.get('injected_snr') not in ('', None) ...]` and `line.append(f'SNR ...: {k}/{len(sel)}')`.
`setup_error()` rows have no `injected_snr`, and missing rows are absent entirely. They are included in the overall `exp = len(stars) * per_star` denominator, but silently excluded from every SNR bin. Concrete: a star whose light-curve load failed contributes 2 setup-error rows but no SNR-bin entry; every bin’s displayed completeness is computed only over stars that loaded and have finite injected SNR, biasing bins upward. Fix: label bin denominators as “known-SNR rows only” and separately report setup-error/missing counts, or include an explicit `unknown/missing` bin; do not present `k/len(sel)` as if it were the expected denominator.

**6. `vet_periodic.py` — `centroid_on_sky()`: sign of fitted source offset is reversed**
Quoted: `r = ss - dq * o` (equivalent to fitting `s_q = d_q * o`), while the scorecard injects `-depth * src` with comment “photocentre moves away from the dimming source”.
For a dimming source at offset `o` from the target, the in-transit centroid shift is `-d o`; the fit returns the negative of the source offset. `cen_offset_pix` and `cen_sig` use the norm, so pass/fail is unchanged, but `cen_offset_ra_arcsec` / `cen_offset_dec_arcsec` report the opposite direction. Fix: fit `ss - dq * (-o)` or use `r = ss + dq * o`, and interpret the fitted vector consistently; alternatively define the reported parameter as “negative source offset”.

**7. `scorecard_summary.py` — inverted-sample denominator if `--fa` matches multiple files**
Quoted: `for f in sorted(glob.glob(a.fa)): ... exp = a.fa_expected or len(m)`.
If `--fa 'out/fa_v*/metrics.csv'` matches multiple version files and `--fa-expected N` is meant to be the total expected across the sample, the same `N` is used as the denominator for each file, multiplying the expected total by the number of files. If `N` is intended per file, this is fine; worth checking the CLI contract. Fix: split a global expected count across files or require `--fa-expected` per file explicitly.
