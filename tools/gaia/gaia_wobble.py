#!/usr/bin/env python3
"""Gaia wobble pilot, step 2: score each target star from the rows gaia_fetch.py collected.

Usage: gaia_wobble.py <fetch output dir> [targets.csv] [--glow glow.csv] --out <dir>

What Gaia can and cannot say here:
- A transiting Earth or Neptune moves its star by nano- to micro-arcseconds: far below Gaia. So Gaia astrometry
  cannot confirm any of our transit candidates directly.
- What it can see is an unresolved companion star (RUWE, excess noise, image-shape flags, NSS orbits). For a
  transit candidate that means extra light (the planet is bigger than measured) or a possible blended eclipsing
  binary: a risk flag, not a verdict.
- The glow (phase-curve) signals imply 20-80 Jupiter-mass companions on orbits under a few days. Their wobble
  is micro-arcseconds too, but their radial-velocity swing is km/s, which Gaia's RV scatter can test for stars
  bright enough to have RV time series. The beaming amplitude gives K directly: A_beam = 4 alpha K / c.
Flags are compared with KOI confirmed hosts, KOI false-positive hosts and Kirk eclipsing binaries.
"""
import argparse, json, math, os

import numpy as np
import pandas as pd

C_KMS = 299792.458


def rd(d, name):
    for n in (name, name + '.gz'):
        p = os.path.join(d, n)
        if os.path.exists(p):
            try:
                df = pd.read_csv(p, low_memory=False)
                df.columns = [str(c).lower() for c in df.columns]   # the archive returns e.g. SOURCE_ID
                return df
            except pd.errors.EmptyDataError:
                return pd.DataFrame()
    return None


def num(s):
    return pd.to_numeric(s, errors='coerce')


def best_match(cone):
    """Closest DR3 source with |G - Kp| < 2 (else closest); neighbour counts within 4"."""
    c = cone.copy()
    c['G'] = num(c.phot_g_mean_mag)
    c['dm'] = (c.G - num(c.kepmag)).abs()
    c['score'] = num(c.sep) + np.where(c.dm < 2, 0.0, 10.0)
    c = c.sort_values(['kic', 'score'])
    b = c.groupby('kic').head(1).set_index('kic')
    out = []
    for k, grp in c.groupby('kic'):
        g0 = b.loc[k, 'G']
        o = grp[grp.source_id != b.loc[k, 'source_id']]
        dG = o.G - g0
        out.append((k, len(o), int(((dG < 3) & (num(o.sep) < 2)).sum()), int(((dG < 5) & (num(o.sep) < 4)).sum()),
                    float(dG.min()) if len(o) else np.nan,
                    float(num(o.sep)[dG == dG.min()].iloc[0]) if len(o) and np.isfinite(dG.min()) else np.nan))
    nb = pd.DataFrame(out, columns=['kic', 'n_nb4', 'n_nb2_dG3', 'n_nb4_dG5', 'nb_dG_min', 'nb_sep_at_dGmin'])
    return b.reset_index(), nb


def rv_epoch_sigma(err, n):
    """Per-transit RV scatter from DR3 radial_velocity_error (Katz et al. 2023, eq. for bright stars):
    err^2 = (pi / 2N) sigma^2 + 0.11^2 km/s."""
    e2 = np.maximum(err ** 2 - 0.11 ** 2, 1e-6)
    return np.sqrt(e2 * 2 * n / math.pi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fetch')
    ap.add_argument('targets', nargs='?', default='data/lists/gaia_pilot_targets.csv')
    ap.add_argument('--glow', default=None, help='glow passes csv (kic, period_d, A_beam_ppm, teff, ...)')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    F = a.fetch
    tg = pd.read_csv(a.targets)
    cone = rd(F, 'dr3_cone4.csv')
    b, nb = best_match(cone)
    b = b.merge(nb, on='kic', how='left')
    b = b[(num(b.sep) < 2.0)]  # a match further than 2" is not trusted as the same star
    for c in ('ruwe', 'astrometric_excess_noise_sig', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude',
              'non_single_star', 'rv_chisq_pvalue', 'rv_renormalised_gof', 'rv_nb_transits', 'rv_amplitude_robust',
              'radial_velocity_error', 'grvs_mag', 'parallax_over_error', 'bp_rp', 'duplicated_source'):
        b[c] = num(b[c]) if c in b else np.nan
    b['f_ruwe'] = b.ruwe > 1.4
    b['f_aen'] = b.astrometric_excess_noise_sig > 2
    b['f_ipd'] = (b.ipd_frac_multi_peak > 2) | ((b.ipd_gof_harmonic_amplitude > 0.1) & b.f_ruwe)
    b['f_nss3'] = b.non_single_star > 0
    b['rv_ts'] = b.rv_nb_transits >= 10
    b['f_rvvar'] = b.rv_ts & (b.rv_chisq_pvalue < 0.01) & (b.rv_renormalised_gof > 4)
    b['f_nb'] = b.n_nb2_dG3 > 0

    # DR3 NSS solutions (any table) for the matched source
    nss = []
    for t in ('nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro', 'nss_vim_fl'):
        d = rd(F, f'dr3_{t}.csv')
        if d is not None and len(d):
            # DR3 NSS tables call it nss_solution_type (DeepSeek audit 2026-12-17: r.solution_type raised on any row)
            if 'solution_type' not in d and 'nss_solution_type' in d:
                d = d.rename(columns={'nss_solution_type': 'solution_type'})
            d = d[['source_id'] + [c for c in ('solution_type', 'period', 'significance', 'eccentricity') if c in d]]
            d['table'] = t
            nss.append(d)
    nss = pd.concat(nss) if nss else pd.DataFrame(columns=['source_id', 'solution_type', 'period', 'table'])
    nss_s = nss.groupby('source_id').apply(
        lambda g: '; '.join(f"{getattr(r, 'solution_type', '?')}" + (f" P={r.period:.1f}d" if 'period' in g and pd.notna(r.period) else '')
                            for r in g.itertuples()), include_groups=False).rename('dr3_nss')
    b = b.merge(nss_s, left_on='source_id', right_index=True, how='left')
    vc = rd(F, 'dr3_vari_classifier_result.csv')
    if vc is not None and len(vc) and 'best_class_name' in vc:
        b = b.merge(vc[['source_id', 'best_class_name']].rename(columns={'best_class_name': 'dr3_vari_class'}),
                    on='source_id', how='left')

    # DR4: neighbourhood -> DR4 source, then whatever columns exist
    d4 = rd(F, 'dr4_gaia_source.csv')
    nbh = rd(F, 'dr4_dr3_neighbourhood.csv')
    dr4_cols = []
    if d4 is not None and len(d4) and nbh is not None and len(nbh):
        c3 = next(c for c in nbh if 'dr3' in c.lower() and 'source_id' in c.lower())
        c4 = next(c for c in nbh if 'dr4' in c.lower() and 'source_id' in c.lower())
        m = nbh[[c3, c4] + [c for c in nbh if 'distance' in c.lower() or 'magnitude_difference' in c.lower()]]
        m = m.rename(columns={c3: 'source_id', c4: 'dr4_source_id'})
        m = m[m.source_id.isin(b.source_id)]
        if 'angular_distance' in m:
            m = m.sort_values('angular_distance')
        m = m.groupby('source_id').head(1)
        b = b.merge(m[['source_id', 'dr4_source_id']], on='source_id', how='left')
        keep = [c for c in ('ruwe', 'astrometric_excess_noise_sig', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude',
                            'non_single_star', 'phot_g_mean_mag', 'rv_nb_transits', 'rv_chisq_pvalue',
                            'rv_renormalised_gof', 'rv_amplitude_robust', 'radial_velocity_error') if c in d4]
        dr4_cols = keep
        d4s = d4[['source_id'] + keep].rename(columns={c: 'dr4_' + c for c in keep}).rename(
            columns={'source_id': 'dr4_source_id'})
        b = b.merge(d4s, on='dr4_source_id', how='left')
        if 'dr4_ruwe' in b:
            b['dr4_ruwe'] = num(b.dr4_ruwe)
            b['f_ruwe4'] = b.dr4_ruwe > 1.4
        dl = []
        for t in ('nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro', 'nss_multiplicity',
                  'nss_masses', 'nss_multiple_orbits', 'gaia_exoplanet_candidates', 'rvs_two_body_orbit',
                  'rv_combined_orbital_solutions', 'vari_eclipsing_binary', 'vari_planetary_transit',
                  'nss_resolved_pair', 'astrometric_satellite_detections'):
            d = rd(F, f'dr4_{t}.csv')
            if d is None or not len(d) or 'source_id' not in d:
                continue
            for r in d.itertuples():
                bits = [t]
                for c in ('solution_type', 'period', 'significance', 'eccentricity', 'semi_amplitude_primary',
                          'mass_function', 'm2', 'mass_ratio', 'planet_mass', 'm2_lower', 'm2_upper'):
                    if c in d and pd.notna(getattr(r, c, np.nan)):
                        v = getattr(r, c)
                        bits.append(f"{c}={v:.4g}" if isinstance(v, (float, int, np.floating)) else f"{c}={v}")
                dl.append((r.source_id, ' '.join(bits)))
        if dl:
            dd = pd.DataFrame(dl, columns=['dr4_source_id', 'x']).groupby('dr4_source_id').x.apply(
                lambda s: ' | '.join(s)).rename('dr4_nss')
            b = b.merge(dd, left_on='dr4_source_id', right_index=True, how='left')
        rvs = rd(F, 'dr4_vari_rad_vel_statistics.csv')
        if rvs is not None and len(rvs) and 'source_id' in rvs:
            rvs = rvs.rename(columns={c: 'dr4rv_' + c for c in rvs if c != 'source_id'}).rename(
                columns={'source_id': 'dr4_source_id'})
            b = b.merge(rvs, on='dr4_source_id', how='left')
    b['f_nss4'] = b['dr4_nss'].notna() if 'dr4_nss' in b else False
    b['f_any'] = b[[c for c in ('f_ruwe', 'f_ruwe4', 'f_ipd', 'f_nss3', 'f_nss4', 'f_rvvar') if c in b]].any(axis=1)

    # per-group rates (calibration)
    t = tg.merge(b, on='kic', how='left')
    t['matched'] = t.source_id.notna()
    flags = [c for c in ('f_ruwe', 'f_ruwe4', 'f_aen', 'f_ipd', 'f_nss3', 'f_nss4', 'f_rvvar', 'f_nb', 'f_any') if c in t]
    rate = []
    for g, d in t.groupby('group'):
        m = d[d.matched]
        row = {'group': g, 'n': len(d), 'matched': len(m), 'G_median': round(float(num(m.phot_g_mean_mag).median()), 2),
               'rv_timeseries': int(m.rv_ts.sum())}
        for f in flags:
            k = int(m[f].fillna(False).astype(bool).sum())
            row[f] = f"{k} ({100 * k / max(len(m), 1):.1f}%)"
        rate.append(row)
    rate = pd.DataFrame(rate)
    rate.to_csv(os.path.join(a.out, 'group_rates.csv'), index=False)
    # magnitude-matched RUWE rate: confirmed vs FP vs EB in G bins (RUWE detectability depends on G)
    bins = [0, 12, 13, 14, 15, 16, 21]
    t['Gbin'] = pd.cut(num(t.phot_g_mean_mag), bins)
    mag = t[t.matched].groupby(['group', 'Gbin'], observed=True).f_ruwe.agg(['size', 'mean']).reset_index()
    mag.to_csv(os.path.join(a.out, 'ruwe_rate_by_G.csv'), index=False)

    cols = ['kic', 'group', 'period_d', 'note', 'source_id', 'sep', 'phot_g_mean_mag', 'kepmag', 'bp_rp', 'ruwe',
            'astrometric_excess_noise_sig', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude', 'non_single_star',
            'n_nb4', 'n_nb2_dG3', 'nb_dG_min', 'nb_sep_at_dGmin', 'grvs_mag', 'rv_nb_transits', 'rv_chisq_pvalue',
            'rv_renormalised_gof', 'rv_amplitude_robust', 'radial_velocity_error', 'dr3_nss', 'dr3_vari_class',
            'dr4_source_id'] + ['dr4_' + c for c in dr4_cols] + ['dr4_nss'] + flags
    cols = [c for c in cols if c in t]
    t[cols].to_csv(os.path.join(a.out, 'per_star.csv'), index=False)
    ours = t[~t.group.str.startswith('cal_')]
    ours[cols].to_csv(os.path.join(a.out, 'ours.csv'), index=False)

    # glow RV test: K from the beaming amplitude, compared with Gaia's RV scatter
    if a.glow:
        gl = pd.read_csv(a.glow)
        gl = gl.merge(b, on='kic', how='inner', suffixes=('', '_g'))

        alpha = 1.0  # Kepler-band beaming factor ~0.8-1.2 for 4000-6500 K; +-20% on K
        gl['K_beam_kms'] = num(gl.A_beam_ppm).abs() * 1e-6 * C_KMS / (4 * alpha)
        n = num(gl.rv_nb_transits)
        sig = rv_epoch_sigma(num(gl.radial_velocity_error), n)
        gl['rv_sigma_epoch_kms'] = sig
        # expected chi2 excess of a sinusoid of amplitude K sampled N times with per-epoch error sigma
        gl['chi2_expected_excess'] = n * gl.K_beam_kms ** 2 / (2 * sig ** 2)
        pv = num(gl.rv_chisq_pvalue)
        amp = num(gl.rv_amplitude_robust)
        # rv_chisq_pvalue only exists for bright stars (grvs_mag <= 12) with >= 10 transits
        has = (n >= 10) & pv.notna()
        varies = has & (pv < 0.01)
        flat_enough = has & (pv >= 0.01) & (gl.chi2_expected_excess > 30) & ~(amp >= 2 * gl.K_beam_kms)
        gl['rv_test'] = np.where(~has, 'no RV series',
                         np.where(varies, np.where(num(gl.rv_renormalised_gof) > 4, 'RV varies (consistent)',
                                                   'RV varies weakly'),
                         np.where(flat_enough, 'companion ruled out by flat RV', 'too weak to test')))
        gcols = ['kic', 'period_d', 'known', 'quiet', 'A_beam_ppm', 'm_beam_mj', 'm_ellip_mj', 'kepmag', 'grvs_mag',
                 'rv_nb_transits', 'radial_velocity_error', 'rv_sigma_epoch_kms', 'rv_amplitude_robust',
                 'rv_chisq_pvalue', 'rv_renormalised_gof', 'K_beam_kms', 'chi2_expected_excess', 'rv_test', 'ruwe']
        gl[[c for c in gcols if c in gl]].to_csv(os.path.join(a.out, 'glow_rv_test.csv'), index=False)
        print(gl.rv_test.value_counts().to_string())
    print(rate.to_string())
    json.dump({'dr4_cols_used': dr4_cols}, open(os.path.join(a.out, 'meta.json'), 'w'))


if __name__ == '__main__':
    main()
