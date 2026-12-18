#!/bin/bash
# Every known Kepler signal for cross-matching "new" detections, not only DR25's 8,054 KOIs:
#   cumulative KOI table (all deliveries, ~9,600 KOIs: DR25 drops ~1,500 earlier KOIs such as K04084.02),
#   the Q1-Q16, DR24 and DR25 TCE tables, and the Kepler eclipsing-binary catalogue (Kirk et al. 2016,
#   J/AJ/151/68) from the CfA VizieR mirror (the CDS asu-tsv path answered 404 and its TAP timed out).
# Usage: known_signals_all.sh [OUTDIR]  (default ./known_raw). Fails on any HTTP error.
# Time systems of the RAW downloads (convert before use; load_known() expects BKJD = BJD - 2454833):
#   koi_time0bk, tce_time0bk: already BKJD.   pscomppars pl_tranmid: BJD  -> BKJD = pl_tranmid - 2454833.
#   Kirk 2016 bjd0: BJD - 2400000            -> BKJD = bjd0 - 54833. Epochs outside -2000..3000 BKJD are errors.
set -eu
OUT=${1:-${OUT:-known_raw}}
mkdir -p "$OUT"
python3 - "$OUT" <<'PY'
import sys, urllib.request, urllib.parse
out = sys.argv[1]
def get(url, name):
    r = urllib.request.urlopen(url, timeout=600).read().decode('utf-8', 'replace')   # raises on HTTP errors
    if r.lstrip().lower().startswith(('error', '<html', '<!doctype')) or len(r.splitlines()) < 2:
        raise RuntimeError(f'{name}: not a data table')
    open(f'{out}/{name}', 'w').write(r)
    print('==', name, len(r.splitlines()), 'lines'); print(r[:600])
tap = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'
def q(sql, name):
    get(tap + urllib.parse.urlencode({'query': sql, 'format': 'csv'}), name)
q('select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_period,koi_time0bk,koi_duration,koi_depth,koi_prad '
  'from cumulative', 'cumulative_all.csv')
# Confirmed planets that are not KOIs (single/double-transit and TTV-found planets such as KIC 10525077 b,
# Kepler-150 f, Kepler-419 c): pscomppars has no kepid, so hosts are mapped by name with the KOI table's
# kepler_name column, or parsed from 'KIC nnnn' host names (tools/analysis/single_transit/README.md).
q("select pl_name,hostname,pl_orbper,pl_tranmid,pl_trandur,disc_year from pscomppars where disc_facility like '%Kepler%'",
  'pscomppars_kepler.csv')
for tab in ('q1_q16_tce', 'q1_q17_dr24_tce', 'q1_q17_dr25_tce'):
    q(f'select kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth,tce_max_mult_ev from {tab}', f'{tab}.csv')
err = None
for host in ('https://vizier.cfa.harvard.edu', 'https://vizier.cds.unistra.fr'):
    try:
        get(host + '/viz-bin/asu-tsv?-source=J/AJ/151/68&-out.max=unlimited&-out.all', 'kirk2016_ebs.tsv')
        err = None
        break
    except Exception as e:
        err = e
if err:
    raise err
PY
