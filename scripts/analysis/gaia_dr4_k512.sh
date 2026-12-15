#!/bin/bash
# Gaia DR4 variability rows for Kepler-512 (KIC 11259686) and its 1.68 arcsec neighbour.
set -u
python3 - "$OUT" <<'PY'
import sys, urllib.request, urllib.parse
out = sys.argv[1]
def q(adql):
    url = 'https://gea.esac.esa.int/tap-server/tap/sync?' + urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': adql})
    try: return urllib.request.urlopen(url, timeout=180).read().decode()
    except Exception as e: return f'error: {e}\n'
ids = '2086940448965828992, 2086940453270808704'
for t in ['gaia_source', 'vari_summary', 'vari_eclipsing_binary', 'vari_planetary_transit', 'vari_classifier_result',
          'vari_rotation_modulation', 'nss_two_body_orbit', 'nss_multiplicity', 'nss_resolved_pair', 'optical_pair', 'all_source_flags']:
    col = 'source_id'
    r = q(f"select * from gaiadr4.{t} where {col} in ({ids})")
    if t == 'gaia_source':
        r = q(f"select source_id, phot_variable_flag, phot_variable_score, phot_variable_best_class, blended, ruwe, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, astrometric_excess_noise, phot_g_n_obs, phot_bp_mean_mag, phot_rp_mean_mag, teff, logg, distance_gspphot from gaiadr4.gaia_source where source_id in ({ids})")
    open(f'{out}/dr4_{t}.csv', 'w').write(r); print('==', t); print(r[:3000])
PY
