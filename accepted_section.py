# v2.2 consistency cutoffs (set on held-out main01+02, checked on s20k; see verdict); CLI options override
V22_CUTS = dict(ph05_frac=0.4, ph05_sigma=4.0, half_z=4.0, season_p=1e-3, season_frac=0.3)


# --kbonus only: flipped-control false alarms on KBonus PSF light curves have weak seasons, secondaries and clipped snr
KBONUS_CUTS = dict(snr_clip=10.0, season_minfrac=0.5, sec_sig=4.0)


CEN_MODE = 'raw'         # v2.5 pooled detector centroid significance: raw (v2.4) | cal (cen_sig_det_cal)
OE_MODE = 'emp'          # v2.5 odd/even: emp (default, per-class scatter, odd_even_sig_emp) | scaled (v2.4, / sqrt(scale))
SNR_MODE = 'raw'         # v2.5 snr_clip floor: raw (v2.4) | cal (also snr_clip / sqrt(scale) >= min_snr)
PH05_MODE = 'raw'        # v2.5 phase-0.5 snr: raw (v2.4) | scaled (/ sqrt(scale))
SEC_MODE = 'gated'       # secondary significance mode (verdict cuts['sec_mode'] / --sec-mode): gated (v2.6 default) | raw (v2.5) | scaled (v2.4) | tier
SEC_HALF_CUT = 3.0       # v2.6 gated: raw sec_sig counts when the secondary is >= this in both mission halves (sec_half_min)
# v2.5 defaults (vq6 Oracle evaluation, 2026-12-18): sec raw + odd/even emp is the one variant set that fails Kepler-1541 b
# (Gaia DR4 SB1) without the snr-calibrated floor, which costs injected planets at snr 7-10; ph05 scaled and cen cal
# let more false positives through and stay switches
SEC_SCAN_CUT = 4.0       # v2.5 secondary-local: significance of the secondary against its own phase scan


def occultation_ok(o):
    """v2.5: the secondary is at phase 0.5 (within half a duration) and no deeper than occ_max_frac x depth"""
    g = lambda k: o.get(k, np.nan)
    P_, dh, sp = g('period_d'), g('duration_h') / 24, g('sec_phase')
    if not (np.isfinite(P_ + dh + sp) and P_ > 0):
        return False
    near05 = abs(sp - 0.5) <= max(0.5 * dh / P_, 0.005)
    return bool(near05 and g('occ_max_frac') > 0.03 and g('sec_depth_ppm') <= g('occ_max_frac') * g('depth_ppm'))


def verdict(o, min_events, min_snr=7.0, cuts=None):
    cu = dict(V22_CUTS, **(cuts or {}))
    if o.get('fails') == 'no-data':
        return
    f, warn = [], []
    g = lambda k: o.get(k, np.nan)
    s2 = g('null_chi2red'); scale = max(1.0, s2) if np.isfinite(s2) else 1.0
    if not np.isfinite(g('null_chi2red')): warn.append('no-null-calibration')   # scale fell back to 1 (MAI-2 review 5)
    if not g('snr') >= min_snr: f.append('snr')
    if o['n_tr'] < min_events: f.append('few-transits')
    # odd/even (v2.6, MAI-2 review 2): 'emp' judges the Welch t of the per-class scatter by its p-value (odd_even_p_emp
    # < the 3-sigma two-sided tail); v2.5 rows without it keep odd_even_sig_emp >= 3; where the per-class value is not
    # finite (a class with < 2 events) the scaled odd_even_sig decides, so a NaN never switches the veto off
    pe, se = g('odd_even_p_emp'), g('odd_even_sig_emp')
    if not np.isfinite(pe) and np.isfinite(se) and np.isfinite(g('odd_even_dof_emp')):
        pe = two_sided_p(se, g('odd_even_dof_emp'))       # v2.6.1: p missing, dof present: recompute (v2.5 rows without dof keep t >= 3)
    if cu.get('oe_mode', OE_MODE) == 'emp' and np.isfinite(pe):
        oe_hit = pe < OE_P_CUT
    elif cu.get('oe_mode', OE_MODE) == 'emp' and np.isfinite(se):
        oe_hit = se >= 3
    else:
        oe_hit = g('odd_even_sig') >= 3
    # v2.6.1: an odd or even class with < 2 events (an empty parity class, one transit per class) gives no per-class
    # contrast: a warning, not a fail
    on_, en_ = g('odd_n'), g('even_n')
    if (np.isfinite(on_) and on_ < 2) or (np.isfinite(en_) and en_ < 2) or not (np.isfinite(se) or np.isfinite(g('odd_even_sig'))):
        warn.append('odd-even-untested')
    if oe_hit: f.append('odd-even')
    # secondary significance on the same calibrated errors; hot-Jupiter occultations are ~1 % of the
    # transit depth, eclipsing-binary secondaries usually far more
    # secondary significance (v2.5 sec_mode, coordinator / Gemini review): 'scaled' (v2.4, sec_sig / sqrt(scale)),
    # 'raw' (sec_sig as measured: noise_per_window already takes the larger of white and red noise, so dividing by the
    # per-transit chi2 scale may count the red noise twice), 'tier' (raw, plus raw >= 3 when sec / depth >= 0.10).
    # Default raw since the vq6 evaluation (MAI-2 review 1, Gemini review): null_chi2red is the transit-to-transit depth
    # scatter, not the noise of a phase-coherent stacked secondary; dividing by it let Kepler-1541 b (an SB1) pass.
    # v2.6 'gated' (default, MAI-2 review of v2.5): the raw significance counts only where the secondary is confirmed
    # as a phase-coherent eclipse, i.e. it stands out of its own phase scan (sec_sig_scan >= sec_scan_cut) or holds in
    # both mission halves (sec_half_min >= sec_half_cut); otherwise the v2.4 scaled value. Red-noise / phase-coherent
    # variability whose deepest scan window reaches raw 5 sigma no longer fails a planet; Kepler-1541 b (raw 7.2,
    # 3.2 sigma in each half) still does. Rows without the v2.5 columns: scaled (v2.4).
    mode = cu.get('sec_mode', SEC_MODE)
    ss_scaled = g('sec_sig') / math.sqrt(scale)
    if mode in ('raw', 'tier'):
        ss = g('sec_sig')
    elif mode == 'gated':
        scn, cut_, hm_ = g('sec_sig_scan'), g('sec_scan_cut'), g('sec_half_min')
        if not np.isfinite(cut_): cut_ = SEC_SCAN_CUT        # v2.6.1: the global floor where the row has no per-star cut
        has_cols = 'sec_sig_scan' in o or 'sec_half_min' in o
        if not has_cols:
            ss = ss_scaled                                   # rows before v2.5: v2.4
        elif not (np.isfinite(scn) or np.isfinite(hm_)):
            # v2.6.1: neither confirmation can be computed (too few phase windows, zero MAD, no half coverage): a deep
            # secondary falls back to the v2.5 raw rule so a red-noise star cannot hide a 40 %-deep 20-sigma dip
            ss = g('sec_sig') if g('sec_depth_ppm') > 0.2 * g('depth_ppm') else ss_scaled
            if g('sec_sig') >= 3: warn.append('secondary-unconfirmable')
        else:
            sec_conf = (scn >= cut_) or (hm_ >= float(cu.get('sec_half_cut', SEC_HALF_CUT)))
            ss = g('sec_sig') if sec_conf else ss_scaled
    else:
        ss = ss_scaled
    sfrac = cu.get('sec_frac', 0.03) if ss < 10 else 0.01
    sec_hit = ss >= 5 and g('sec_depth_ppm') > sfrac * g('depth_ppm')
    if mode == 'tier' and not sec_hit:
        sec_hit = g('sec_sig') >= 3 and g('sec_depth_ppm') >= 0.10 * g('depth_ppm')
    if sec_hit:
        # v2.5: a secondary at phase 0.5 (within half a duration, the scan's resolution) no deeper than a planet's
        # occultation can be (occ_max_frac, an upper bound from the period and duration: albedo 1 + no-redistribution
        # dayside, so no further error margin) is the planet's own occultation: a warning (Kepler-10 b). Only short
        # periods reach occ_max_frac > 0.03. An EB whose secondary is within that bound cannot be told apart by depth
        # alone (DeepSeek review): the warning names it. Rows without occ_max_frac (older versions) keep the 3 % rule.
        if occultation_ok(o):
            warn.append('secondary-occultation')
        else:
            f.append('secondary')
    # v2.5 (Kepler-1541 b): a deep secondary (> 20 % of the transit, any phase, so eccentric orbits too) that stands out
    # of its own phase scan (sec_sig_scan >= SEC_SCAN_CUT) at raw sec_sig >= 3 fails even where the red-noise scale hides
    # it. No planetary occultation reaches 20 % (occ_max_frac <= 0.1). Rows without sec_sig_scan: not applied.
    # Needs --known (as the production runs use): an unmasked sibling at a commensurate period folds to one phase too.
    elif (g('depth_ppm') > 0 and g('sec_depth_ppm') > 0.2 * g('depth_ppm') and g('sec_sig') >= 3
          and g('sec_sig_scan') >= (g('sec_scan_cut') if np.isfinite(g('sec_scan_cut')) else SEC_SCAN_CUT) and g('sec_half_min') >= 1.5
          and not occultation_ok(o)):                     # (occultation_ok cannot hold above 20 %: defensive)
        f.append('secondary-local')
    if not g('chi2_p_clip') > 1e-3:
        # v2.5: depths consistent once each transit is measured at its own (smoothed) time, with the timing shifts
        # correlated from transit to transit (TTVs, not noise): a warning
        if g('chi2_p_ttv') > 1e-4 and g('ttv_coh_p') < 1e-3:
            warn.append('inconsistent-depths-ttv')
        else:
            f.append('inconsistent-depths')
    if not g('max_frac') < 0.5: f.append('one-event')
    # v2.4: the snr must hold without the clipped events in every mode (a single glitch could carry 'snr' over the
    # floor: 99 events at 0.65 sigma + one at 8 sigma give snr 7.2, snr_clip 6.5). A missing or non-finite snr_clip
    # fails ('no-snr-clip'), except for rows from older versions re-scored with --legacy-rows (cuts['legacy']), where
    # it is only named in warn (review finding 5).
    sc = g('snr_clip')
    if not np.isfinite(sc):
        (warn if cu.get('legacy') else f).append('no-snr-clip')
    elif not sc >= min_snr: f.append('snr-clipped')
    elif cu.get('snr_mode', SNR_MODE) == 'cal' and not sc / math.sqrt(scale) >= min_snr: f.append('snr-calibrated')
    if cu.get('kbonus'):
        # KBonus background sources: the SAP aperture is mostly the bright neighbour, so the SAP/PSF depth ratio
        # tests the neighbour, not this source. The clipped-snr floor is applied above for every mode (v2.4).
        # KBonus v1 cuts (2026-12-16, docs/background_stars.md 5d): set on the 23 stage-1 flipped passes as
        # negatives and 193 confirmed planets as positives; held-out pilot flipped passes 3 -> 0. All three only
        # with --kbonus, so main-run verdicts are unaffected (tests/py/test_vet_kbonus_cuts.py).
        if np.isfinite(sc) and min_snr <= sc < KBONUS_CUTS['snr_clip']: f.append('kb-snr-clipped')
        if g('season_minfrac') < KBONUS_CUTS['season_minfrac']: f.append('kb-seasonal')
        # v2.6 (MAI-2 review 3): ss, the --sec-mode significance selected above (v2.5 always divided by sqrt(scale))
        if (ss >= KBONUS_CUTS['sec_sig'] and g('sec_depth_ppm') > 0.03 * g('depth_ppm')
                and 'secondary' not in f and not occultation_ok(o)): f.append('kb-secondary')   # v2.5 allowance too
    else:
        # PDC removes the contaminating flux that SAP keeps, so a transit on the target is shallower in SAP by
        # CROWDSAP: compare the ratio with CROWDSAP, not 1 (DeepSeek review 2026-12-17; a true planet on a star with
        # CROWDSAP 0.4 gave sap_ratio ~0.4 and failed). Missing or non-positive CROWDSAP -> 1 as before.
        # v2.4 review (B3): against the in-transit mean CROWDSAP (crowd_intr; the cadence median for rows without it).
        # Missing -> 1 as before; CROWDSAP <= 0 leaves no expected SAP dip: the test cannot be made (M1)
        cw = g('crowd_intr')
        if not np.isfinite(cw):
            cw = g('crowdsap')
        if np.isfinite(cw) and cw <= 0:
            warn.append('sap-pdc-indeterminate')
        elif not 0.5 < g('sap_ratio') / (cw if np.isfinite(cw) else 1.0) < 2:
            f.append('sap-pdc')
        if not np.isfinite(cw):
            warn.append('no-crowdsap')       # v2.5 (MAI-2): compared with 1, as before (the stricter choice), but named
    # The flux-weighted centroid gives the source's offset from the out-of-transit photocentre, not
    # from the target; 1-3 px shifts are common on confirmed planets (19 of 195 on s20k), so only a
    # shift past 3 px (12") fails and a smaller significant one asks for a difference image.
    # v2.4 pooled fallback (2026-12-17, agreed with Duet): where the per-quarter offset is indeterminate (no quarter
    # passes the expected-snr cut, optimiser not converged, Hessian not positive definite), uncalibrated (< 3 null
    # offsets) or the shift itself is indeterminate, v2.3's pooled detector-frame rule decides (cen_sig_det,
    # cen_offset_pix_det), named centroid-offset-pooled. Without it, weak near-threshold signals could no longer fail
    # the centroid test (568 of 2,246 snr >= 7 rows in the full main06-09 re-vet at 38eb7838).
    if 'cen_sig_det' not in o and 'cen_mirrored' not in o:
        # rows from versions before 2.4 (re-scored with --legacy-rows) carry only the detector-frame values, under the
        # old names: use them, or the centroid test would silently not run (DeepSeek final check)
        # (written into the row, which verdict() annotates in place anyway)
        o['cen_sig_det'] = o.get('cen_sig', np.nan); o['cen_offset_pix_det'] = o.get('cen_offset_pix', np.nan)
    pooled = (o.get('cen_indeterminate') == 1 or o.get('cen_offset_indeterminate') == 1
              or o.get('cen_offset_uncalibrated') == 1)
    # Which estimator decides (2026-12-17, scorecard + held-out + inverted false alarms): the per-quarter sky fit is
    # needed only where a star's pixel axes change orientation between seasons (module 13 mirrors them), because there
    # a real sky offset cancels in the mission-average detector-frame shift. Elsewhere the two estimators measure the
    # same vector, and the per-quarter one proved unstable both ways: it failed planted ON-target planets with sky
    # offsets of 3.8-22 px at cen_sig 3.8-8 where the pooled offset was 0.3-2.3 px (and KIC 3858164: 3.83 px at 3.93 vs
    # 1.49 px), and it passed an inverted false alarm (KIC 10724621: pooled 4.2 px at 45 sigma, sky 1.8 sigma). So the
    # pooled detector-frame rule (crowding-scaled offset) decides unless the axes are mirrored; a fail-level sky offset
    # the pooled rule does not confirm only warns (centroid-sky-offset).
    use_sky = (not pooled and o.get('cen_mirrored') == 1 and o.get('cen_n_quarters_fit', 0) >= 2
               and o.get('cen_orient_unknown') != 1)          # sky decides only with known orientation and >= 2 quarters
    if not pooled and o.get('cen_mirrored') == 1 and o.get('cen_n_quarters_fit', 0) < 2:
        # a per-quarter offset fitted from ONE quarter is that quarter's shift over its depth (a quarter-local centroid
        # systematic): it never decides; the pooled rule does (Code Router reviews, S3 and the rule review)
        warn.append('centroid-one-quarter')
    csd = (g('cen_sig_det_cal') if cu.get('cen_mode', CEN_MODE) == 'cal' and np.isfinite(g('cen_sig_det_cal'))
           else g('cen_sig_det'))
    if not use_sky:
        if csd >= 3 and g('cen_offset_pix_det') > 3.0:
            f.append('centroid-offset-pooled' if pooled else 'centroid-offset')
        elif csd >= 3 and g('cen_offset_pix_det') > 1.0: warn.append('centroid-check')
        # also when only uncalibrated (< 3 null offsets): on a mirrored star the pooled shift can cancel a real sky
        # offset, so a fail-level sky offset must at least ask for a difference image (DeepSeek final check)
        sky_ok = o.get('cen_indeterminate') == 0 and o.get('cen_offset_indeterminate') != 1
        if (sky_ok and (not pooled or o.get('cen_mirrored') == 1) and g('cen_sig') >= 3 and g('cen_offset_pix') > 3.0
                and not any(x.startswith('centroid-offset') for x in f)):
            warn.append('centroid-sky-offset')
            if 'centroid-check' not in warn:
                warn.append('centroid-check')
    elif g('cen_sig') >= 3 and g('cen_offset_pix') > 3.0:
        f.append('centroid-offset')              # sky rule: mirrored star, known orientation, >= 2 fit quarters
    elif g('cen_sig') >= 3 and g('cen_offset_pix') > 1.0: warn.append('centroid-check')
    if use_sky and g('cen_sig_det') >= 3 and g('cen_offset_pix_det') > 3.0 and not any(x.startswith('centroid-offset') for x in f):
        # a mirrored star whose pooled shift would have failed (v2.3 veto) but whose sky fit does not confirm it: a
        # difference image decides (Code Router review of the rule)
        warn.append('centroid-pooled-offset')
        if 'centroid-check' not in warn:
            warn.append('centroid-check')
    if o.get('cen_orient_unknown') == 1:
        warn.append('centroid-orientation-unknown')
    # v2.4: a strong shift with a small implied offset still asks for a difference image (KIC 9412623 cen_sig 7.8 at
    # 0.80 px, KIC 10121344 5.1 at 0.93 px in main06-09), whichever estimator decides (Code Router review, S5); not
    # below 0.5 px, where a high-SNR planet's tiny photocentre motion in a crowded aperture is expected (scorecard:
    # 1,611 on-target warnings without the floor)
    cs5, co5 = (g('cen_sig'), g('cen_offset_pix')) if use_sky else (g('cen_sig_det'), g('cen_offset_pix_det'))
    if cs5 >= 5 and (not np.isfinite(co5) or co5 > 0.5) and 'centroid-check' not in warn and not any(x.startswith('centroid-offset') for x in f):
        warn.append('centroid-check')
    if o.get('cen_no_wcs') == 1:
        warn.append('no-wcs')
    # v2.4: on a mirrored star the v2.3 pooled shift significance (cen_sig_det) is strong but the per-quarter combined
    # shift significance is not: an estimator disagreement (review of 9b012f1, item 0.3). Only there does it mean
    # anything: on other stars the pooled rule decides and the warning fired on 81 genuine planets (re-vet scorecard).
    if (use_sky and np.isfinite(g('cen_shift_sig_raw')) and np.isfinite(g('cen_sig_det'))
            and g('cen_sig_det') >= 5 and g('cen_shift_sig_raw') < 3):
        warn.append('centroid-disagree')
    if o.get('cen_indeterminate') == 1 or o.get('cen_offset_indeterminate') == 1:
        warn.append('centroid-indeterminate')
    elif o.get('cen_offset_uncalibrated') == 1:
        warn.append('centroid-uncalibrated')
    if not 0 < g('depth_ppm') < 50000: f.append('depth')
    # dip not confined to the transit window (modulation, wide eclipse): see wing_frac in vet()
    # warning only: as a failure it cost 4 of 207 held-out confirmed planets (main01+02) for 1 false positive
    if abs(g('wing_frac')) > 0.3 and abs(g('wing_sig')) > 3:
        warn.append('wide-dip')
        # v2.6.2: a very strong wing excess (positive or negative) indicates an inverted or variable dip
        if (g('wing_frac') > 0.4 and g('wing_sig') > 7) or (g('wing_frac') < -0.4 and g('wing_sig') < -7):
            f.append('wide-dip-strong')
    # 330-400 d: Kepler's orbit puts the star on the same CCD module every ~372 d
    if 330 < g('period_d') < 400: warn.append('annual-period')
    if g('shape') < 0.3: warn.append('v-shape')     # v2.5 (MAI-2): computed but unused before; a warning only
    # v2.2: set on held-out main01+02 (1 of 193 v2.1-passing confirmed planets lost, 11 of 53 false
    # positives removed) and checked on s20k (1 of 190 lost, 10 of 50 removed)
    # v2.3: phase 0.5 fails only on >= min_events windows there, not driven by one of them (largest share
    # < 0.5, as max_frac for the transit); otherwise the same signal is only a warning (ph05-sparse).
    # A test that could not be computed is named in warn (no-ph05, no-season, no-half): not a pass of it.
    p05 = g('ph05_snr') / (math.sqrt(scale) if cu.get('ph05_mode', PH05_MODE) == 'scaled' else 1.0)
    if abs(g('ph05_frac')) > cu['ph05_frac'] and abs(p05) > cu['ph05_sigma']:
        if g('ph05_n') >= max(3, min_events) and g('ph05_share') < 0.5:
            f.append('antiphase' if g('ph05_frac') < 0 else 'half-period')
        else:
            warn.append('ph05-sparse')
    if g('half_z') > cu['half_z']: f.append('half-mission')
    if g('season_p') < cu['season_p'] and g('season_minfrac') < cu['season_frac']: f.append('seasonal')
    if 'ph05_n' in o or 'half_z' in o:
        for k, name in (('ph05_snr', 'no-ph05'), ('season_p', 'no-season'), ('half_z', 'no-half')):
            if not np.isfinite(g(k)): warn.append(name)
    o['fails'] = ' '.join(f); o['warn'] = ' '.join(warn); o['pass'] = int(not f)


