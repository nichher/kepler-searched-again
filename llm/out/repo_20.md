**1. HIGH / sure — `tools/kbonus/kbonus_to_llc.py` lines 85–86, 99, 103–105**
```python
fits.Column('PDCSAP_FLUX', 'E', array=flux.astype(np.float32)),
...
fits.HDUList([ph, th]).writeto(...)
...
if a.invert and np.isfinite(flux).any():
    med = np.nanmedian(flux)
    flux = 2 * med - flux
```
`--invert` flips `flux` **after** the FITS file has already been written from the un-flipped array; `cols` already captured `flux.astype()`. Failure: `vet_pilot.sh ... invert` runs the inverted false-alarm control on normal-flux light curves, so the control is invalid. Also `usable`/`good` are computed on the flipped array while the written file contains the unflipped flux, so the skip/`good quarters` decision can disagree with the cached data. Fix: apply the inversion before constructing `cols`/calling `writeto` (and recompute `bad`/`usable` consistently).

**2. HIGH / likely (check `export_tps.py`) — `tools/kbonus/pilot_summary.py` lines 38, 60–62, 98**
```python
known[int(r['kic'])].append((float(r['period_d']), float(r['epoch_bkjd']) + BKJD_TO_MJD, ...))
...
ph = ((d['E'] - E) / P) % 1.0
...
epoch_mjd=d['E']
```
Known epochs are converted BKJD→MJD, while detection `E` is used unconverted and labelled `epoch_mjd`. `kbonus_to_llc.py` writes KBonus `TIME` unchanged (BKJD, as assumed by `fold_candidate_psf.py`, which adds `BKJD_TO_MJD` to KBonus TIME), so TPS TCE epochs are BKJD unless an unseen script shifts them. Failure: an exact-period leak with identical epoch gives `(E_BKJD - E_MJD)` shifted by 54,832.5 days, so `dt < tol` almost never holds and the leak is classified `betka`/`new` instead of `leak`; the written `epoch_mjd` is also wrong for `fold_candidate_psf.py`. Fix: compare in one time system — remove the `+ BKJD_TO_MJD` from known epochs if everything stays BKJD, or convert detection `E` and output it as MJD.

**3. MED / sure — `tools/k2/k2_vet2.py` lines 77–81**
```python
mes, n = float(r["mes"]), int(r["n"])
if n < a.min_n: ...
if float(r["mes_wo"]) < a.min_wo * mes:
    fails.append("single_event")
```
`k2_summarize.py` defines `single_event` as `mes_wo < 0.6*mes **or mes_wo < 5`; `k2_vet2.py` drops the absolute `<5` test while re-scoring all rows from those tables. Failure: a detection with MES 7.2 and `mes_wo` 4.6 was flagged `single_event` in the first pass but passes `vet2` as `-` if no other cut applies, allowing single-event systematics through the second pass. Fix: add `or float(r["mes_wo"]) < 5` to the `single_event` condition (or carry forward first-pass fails).

**4. MED / sure — `tools/k2/k2_xmatch2.py` lines 69–71, 102–103, 127**
```python
q = ("SELECT t.epic, g.source_id, g.phot_g_mean_mag, g.ruwe, "
     "... g.phot_variable_flag "
     "FROM gaiadr3.gaia_source AS g ...")
...
o["gaia_var"] = m[0].get("phot_variable_flag") or "-"
```
The docstring promises variability class from `vari_classifier_result` and eclipsing-binary period from `vari_eclipsing_binary`, but the query never joins either table; `gaia_var` is only `phot_variable_flag`, and the output column `gaia_eb_P` is never assigned at all. Failure: a Gaia eclipsing binary gets an empty `gaia_eb_P` (and no variability class), so the vetter cannot use that EB evidence and may treat it as new. Fix: join/query `vari_classifier_result` and `vari_eclipsing_binary` (as the online path in `k2_xmatch.py` does) and set `gaia_var` and `gaia_eb_P`.

**5. MED / sure — `tools/kbonus/vet_pilot.sh` lines 37–40, 84**
```bash
xargs -P 6 -I{} bash -c 'fetch {}' < "$O/sources.txt"
...
NF=$(wc -l < "$O/fetch_failed.txt"); [ "$NF" = 0 ] || echo ...
...
exit $RC
```
Fetch/convert failures are only written to `fetch_failed.txt`; the corresponding rows are removed from `tovet.csv`, but `RC` stays 0. Failure: if curl or `kbonus_to_llc.py` fails for a candidate source, that source silently drops out of the vetting set (only stderr warning) and the script exits 0, contradicting “Exit status: 0 only if every step … succeeded” and biasing totals/denominators. Fix: set `RC=1` when `NF > 0` (or fail explicitly after writing `fetch_failed.txt`).

**6. MED / check — `tools/kfold_cuda_baseline.cu` lines 85, 110**
```cuda
n_valid++; mean_acc += sden;
...
if (mean_mes_est) mean_mes_est[p] = s_valid[0] ? ... s_mean[0] / s_valid[0] ... : 0.0f;
```
The kernel accumulates `sden = sqrtf(sum norm2)` into `mean_mes_est`, not `mes = num/den`. If `src/kfold.c`’s `mean_mes_est` is the mean folded MES, this port returns mean normalisation (~100s) instead of mean MES (near 0), changing consumers of that output. Fix: accumulate `mes` (`mean_acc += mes`) if the CPU reference averages MES; otherwise rename/document the quantity.
