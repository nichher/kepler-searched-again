# Independent Review

## High severity

**`koi_census.py:24` — Gaia cross-match is dead code (`len(sys.argv) > 5` is never true)**
`gaia = pd.read_csv(sys.argv[3], ...) if len(sys.argv) > 5 else None`. The documented invocation `koi_census.py SRC KOI [GAIA] OUT` produces at most 5 elements (`script, src, table, gaia, out`). `len > 5` is always False, so `gaia` is `None` on every run and the whole Gaia block (lines 82–101, 114–116, 122–123) never executes. You have been running the census without the Gaia flag without noticing, and any "new (not in Gaia)" count you have quoted is imaginary.
*Smallest fix*: `if len(sys.argv) > 4` (i.e. 5 args ⇒ GAIA present). Also switch the arg parsing to `argparse` so the optional-flag semantics are explicit.

## Medium severity

**`blend_report.py:43-46` + `blend_image.py` — no position-angle artefact rejection; diffraction-spike residuals pass the ≥2-exposure "confirmation"**
The only artefact test is `len([c in 1.25–1.65″]) ≥ 3`, which only catches the *ring* of knots, not single diffraction spikes. Roman's 4-vane spider puts spikes at fixed PA (45°/135°/225°/315°); a residual peak at fixed PA survives grouping (`hypot(dE diff, dN diff) < 0.2″`) because a spike is at the same (dE,dN) direction in every exposure, and survives the `ring` flag because that requires ≥3 detections at 1.25–1.65″. The prompt's known issue (fixed-PA artefacts) is therefore not addressed for spikes at all.
*Smallest fix*: in `blend_report.py`, compute PA of each candidate; flag (or reject) candidates whose PA is within ~5° of 45°, 135°, 225°, 315° and whose separation is < 3″; additionally reject any group whose per-exposure PA scatters by < ~2° (a real companion's PA is fixed in *sky* but its pixel position varies with each exposure's WCS, whereas a spike is fixed in *detector* coordinates — check the variation of `dE,dN` in detector pixels, not arcsec, to distinguish).

**`blend_image.py:147-172` — contrast curve at close separations is optimistic because of PSF-subtraction self-subtraction**
`resid = img − m1` uses the **single-source** fit `m1` (line 147), then the contrast curve is computed on that residual (lines 162-172) **before** the joint fit (lines 174-179). For a hypothetical companion at 0.3″, the single-primary fit absorbs ~30–50 % of the companion's flux into the primary; the residual sees only (1−α)·Fc. The 5σ condition is therefore `(1−α)·Fc > 5·sd`, i.e. true detection limit `Fc > 5·sd/(1−α)`, but the code reports `5·sd` (implicitly assuming α=0). For α=0.3–0.5 this is a 0.3–0.75 mag optimism at separations below ~0.5″, exactly the regime where the TRICERATOPS blend test is needed most. Also inflates the false "detections" if the matched-filter peak is an artefact.
*Smallest fix*: at each separation, inject a synthetic companion of known flux `F`, run the same single-fit subtraction, and measure the recovered residual peak — use that empirical "recovery" to convert `5·sd` into a true-flux limit. Alternatively, use the *joint-fit* residual for the contrast curve (with the caveat that the joint fit's success/failure must be handled).

**`blend_report.py:62-75` + `koi_census.py:112-116` — dm_max derived from F146 contrast but compared against Kepler-band dilution**
`dmmax = −2.5 log10(depth)` is the correct formula *if* `depth` and the dilution `10^(0.4 dKp)` are in the same band. The reported code uses `dKp = dF146` (labelled "most pessimistic") and `dKp = dF146 + 1` (labelled "conservative"). Both labels are wrong for the physically expected case of a red companion (late-K/M dwarf, background giant): `Kp − F146` for a late-M companion is ≈ +2 to +3 mag relative to a G/F primary, so the "+1" offset is **optimistic**, not conservative. `can_host` (dKp = dF146+1) can therefore wrongly say "yes" or "only if dKp~dF146" for companions that in reality could not host the transit.
*Smallest fix*: either compute a per-companion Kp−F146 from a marley/atlas grid using the host Teff + assumed companion Teff/Kp, or default the "conservative" bracket to `dKp = dF146 + 2` (or report both `+1` and `+2` and let the caller pick). At minimum, relabel: `can_host_max` is optimistic, not pessimistic.

**`blend_image.py:167-172` — small-sample annuli: the "5σ" is not 5σ**
Required N ≥ 8 pixels per 0.1″-wide annulus. At 0.11″/px, the inner annulus (0.15–0.25″) has ~10 usable pixels. A MAD-based σ estimate from 10 samples has ≈30–40 % standard error, so the 5σ limit derived from it has ~0.3–0.5 mag scatter. Combined with the (unmentioned) look-elsewhere effect over ~10 annuli × ~50 peaks each, the 5σ-per-pixel threshold really corresponds to ~1.5×10⁻⁴ false-alarm probability per exposure per target — not "5σ." For the census this means O(0.1) false positives over 1000 targets per exposure-class from noise alone, on top of the artefact issue above.
*Smallest fix*: (a) widen the annulus at small separations (e.g. Δ = max(0.1, 2·pixscale)); (b) require the source to be seen in ≥2 exposures AND to be consistent in brightness (not just position) before calling it "confirmed"; (c) explicitly state in the report that 5σ is per-pixel and the effective per-annulus / per-exposure significance is lower.

## Low severity

**`blend_image.py:172` — KFRAC direction is wrong (but conservative)**
For a real PSF-shaped companion, the matched-filter output satisfies `f = Fc` (peak of `correlate(resid·iv, K) / correlate(iv, K²)`), not `f = KFRAC·Fc`. The code divides the 5σ flux limit by `KFRAC` (≈ 0.85–0.95), which makes the reported Δmag *smaller* than truth by `2.5·log10(KFRAC) ≈ 0.1–0.25 mag`. That is the conservative direction — not the "too optimistic" direction — but it is still a systematic bias and doubles down on the self-subtraction problem in the opposite direction.
*Smallest fix*: either remove `KFRAC` from line 172, or run an injection-recovery test to calibrate; the comment on line 171 ("matched filter flux is on the compact-kernel scale") is not borne out by the algebra.

**`blend_image.py:189-192` — `primary_ra`/`primary_dec` inconsistent with `primary_mag` when a companion is detected**
Line 180 reassigns `Fp = pj[1]` (joint fit) but leaves `px, py` from the single-fit (line 148). `primary_mag` then uses joint-fit `Fp` while `primary_ra`/`primary_dec` use the single-fit position. Small numerical inconsistency, only visible when a companion exists.
*Smallest fix*: after line 180, recompute `px = cx + pj[2]; py = cy + pj[3]` before line 189 (and use those in the `pE/pN` expression).

**`blend_image.py:128-130` — early-return guard does not handle NaN positions correctly**
`np.isfinite(s).any() or s.min() > 2.0`: pandas `Series.min()` has `skipna=True` so `s.min()` is the finite minimum — the guard works. However, `blend_image.py` uses `cat.ra_psf` directly, whereas `blend_fetch.py:59` explicitly falls back to `cat.ra` for non-finite `ra_psf`. If the true primary has NaN `ra_psf` but valid `ra`, `blend_image.py` silently skips it and the "closest source within 2″" may be a neighbour.
*Smallest fix*: mirror the fallback: `ra = cat.ra_psf.where(np.isfinite(cat.ra_psf), cat.ra)` before computing `s` (same for `dec`), or use the CSV `ra`/`dec` columns the fetcher already wrote.

**`blend_image.py` — no rejection of saturated primaries in the contrast-curve/companion branch**
`BAD = 1|2` masks saturated pixels (line 141), and `nsat` is reported (line 144), but the contrast curve and peak detection (lines 162-179) run on any exposure regardless of `nsat`. When the PSF core is heavily masked, the fitted primary flux and the residual scatter are both dominated by the wings of the empirical PSF — which was built from 16.5–20.5 mag *unsaturated* stars whose wings do not resemble those of a saturated 12th-mag star. The result is a contrast curve that is neither trustworthy nor flagged as such.
*Smallest fix*: when `nsat > 0` (or `psf_flags` bit set on the target), either skip the exposure from `best` in `blend_report.py:28` or explicitly include `n_saturated_core` in the CSV and document the contrast curve as un-vetted for those primaries.

**`koi_census.py:92-95` — Gaia match radius ignores reference-epoch differences**
`gg.ra/dec` are Gaia DR3 epoch (2016) positions; the Roman companion's `dE,dN` are 2020s+. For a nearby KIC (PM ≈ 50–100 mas/yr) the 5–10 yr lever arm gives 0.3–1.0″ shift. The 0.4″ match threshold is adequate for distant dwarfs and dwarfs with low PM, but for nearby high-PM hosts a real Gaia counterpart can fall outside the match and be mis-classified "new." Add `pmra`, `pmdec`, `ref_epoch` handling, or at least record the PM and enlarge the match radius by `pm/yr × Δt`.
*Smallest fix*: propagate Gaia positions to the Roman epoch: `ra_gaia_2024 = ra + pmra/cos(dec) × (2024 − 2016)/3.6e6`, `dec_gaia_2024 = dec + pmdec × (2024 − 2016)/3.6e6`. Then match at 0.4″.

## Verified correct
- **cos(dec) correction** in `blend_fetch.py:71`, `blend_image.py:55,128,192`, `koi_census.py:35`: applied on the `RA` component with a local reference dec; correct for the ≤ 4″ separation regime.
- **Position-angle convention** `atan2(dE, dN)` (`blend_image.py:186`, `koi_census.py:76`): PA measured East of North (0 = N, 90° = E); correct.
- **Local affine WCS** (`blend_image.py:50-58`): least-squares `A @ (dx, dy)` from catalog stars within 400 px, `dE/dN` from `ra_psf/dec_psf` — mathematically sound; the error is not propagated but is not used to make a decision other than `pixscale = sqrt(|det A|)`.
- **dm_max formula** `−2.5·log10(depth)` (`blend_report.py:62`, `koi_census.py:111`): correct given the same-band dilution assumption (which is the caveat above).
- **Zeropoint from `kron_abmag + 2.5·log10(kron_flux)` median** (`blend_fetch.py:61`, `blend_image.py:127`): correct *if* `psf_flux` and `kron_flux` are on the same total-flux scale; regardless, the discrepancy would shift both primary and companion magnitudes identically and cancel in Δmag.
- **Matched-filter normalisation** `f = correlate(resid·iv, K) / correlate(iv, K²)` with `ferr = 1/√den` (`blend_image.py:153-155`): correct unbiased estimator of flux for the compact kernel; the SNR under Gaussian noise with correct variance.
- **Joint fit** (`blend_image.py:110-122`): weighted least-squares, `x_scale='jac'`; correct formulation. (No `res.success` check — minor; a non-converged fit is silently used.)
- **`blend_report.py:38-41`** inner-region "0, 0" TRICERATOPS convention is standard.
- **`blend_fetch.py` retry logic and MLEZP** are reasonable.
