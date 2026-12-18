"""Build data/known.csv.gz (kic, period_d, epoch_bkjd, duration_h per known signal) from the raw downloads of
scripts/analysis/known_signals_all.sh. Every epoch goes through st_search.to_bkjd() and is range-checked:
  KOI koi_time0bk, TCE tce_time0bk: BKJD already.   pscomppars pl_tranmid: BJD (- 2454833).
  Kirk 2016 BJD0: BJD - 2400000 (- 54833).        Out-of-range epochs are written blank (counted; eb_stars() still
  sees the EB star, load_known() skips the row).
Confirmed planets from pscomppars are added when they are not already a KOI of the same star (period within 0.3%):
hosts are mapped to KICs via the KOI table's kepler_name ('Kepler-N'), kepoi_name ('KOI-N') or a 'KIC N' host name.
Usage: build_known.py RAWDIR OUT.csv.gz"""
import csv
import gzip
import io
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import st_search as S  # noqa: E402

PTOL = 0.003   # a pscomppars planet within 0.3% of a KOI period of its star is that KOI
COLS = ['source', 'kic', 'label', 'disposition', 'period_d', 'epoch_bkjd', 'duration_h']


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def epoch(raw, stats, src):
    t = fnum(raw)
    b = S.to_bkjd(t) if t is not None else None
    if b is None:
        stats[src] = stats.get(src, 0) + 1
        return ''
    return repr(round(b, 6))


def kirk_rows(path):
    """Every table of the VizieR TSV that has a KIC column (the main table: KIC, Per, BJD0, Morph; the second
    table has no BJD0/Morph, its stars still count as EB stars for st_search.eb_stars())."""
    lines = [l.rstrip('\n') for l in open(path, encoding='utf-8', errors='replace') if not l.startswith('#')]
    out, hdr, i = [], None, 0
    while i < len(lines):
        l = lines[i]
        if not l.strip():
            hdr = None; i += 1
            continue
        if hdr is None:
            cols = [x.strip() for x in l.split('\t')]
            if 'KIC' in cols:
                hdr = cols; i += 3   # header, units, dashes
                continue
            i += 1
            continue
        out.append(dict(zip(hdr, [x.strip() for x in l.split('\t')])))
        i += 1
    return out


def build(raw):
    stats, rows = {}, []
    koi = list(csv.DictReader(open(os.path.join(raw, 'cumulative_all.csv'))))
    kper = {}
    for r in koi:
        rows.append(dict(source='KOI', kic=r['kepid'], label=r['kepoi_name'], disposition=r['koi_disposition'],
                         period_d=r['koi_period'], epoch_bkjd=epoch(r['koi_time0bk'], stats, 'KOI'),
                         duration_h=r['koi_duration']))
        p = fnum(r['koi_period'])
        if p:
            kper.setdefault(int(r['kepid']), []).append(p)
    for tab, src in (('q1_q16_tce.csv', 'Q1Q16_TCE'), ('q1_q17_dr24_tce.csv', 'DR24_TCE'), ('q1_q17_dr25_tce.csv', 'DR25_TCE')):
        for r in csv.DictReader(open(os.path.join(raw, tab))):
            rows.append(dict(source=src, kic=r['kepid'], label='TCE' + r['tce_plnt_num'], disposition='',
                             period_d=r['tce_period'], epoch_bkjd=epoch(r['tce_time0bk'], stats, src),
                             duration_h=r['tce_duration']))
    host = {}
    for r in koi:
        if r.get('kepler_name'):
            host[r['kepler_name'].rsplit(' ', 1)[0]] = int(r['kepid'])
        m = re.match(r'K0*(\d+)\.', r['kepoi_name'] or '')
        if m:
            host[f'KOI-{m.group(1)}'] = int(r['kepid'])
    nps = 0
    for r in csv.DictReader(open(os.path.join(raw, 'pscomppars_kepler.csv'))):
        h = r['hostname']
        m = re.match(r'KIC\s*(\d+)$', h)
        kic = int(m.group(1)) if m else host.get(h)
        p = fnum(r['pl_orbper'])
        if kic is None or not p:
            continue
        if not (r.get('pl_tranmid') or '').strip():
            continue   # no epoch: cannot be masked
        if any(abs(q - p) <= PTOL * p for q in kper.get(kic, ())):
            continue   # already a KOI of this star
        nps += 1
        rows.append(dict(source='PSCOMP', kic=str(kic), label=r['pl_name'], disposition='CONFIRMED', period_d=r['pl_orbper'],
                         epoch_bkjd=epoch(r['pl_tranmid'], stats, 'PSCOMP'), duration_h=r['pl_trandur']))
    for r in kirk_rows(os.path.join(raw, 'kirk2016_ebs.tsv')):
        if not r.get('KIC', '').strip().isdigit():
            continue
        rows.append(dict(source='EB_Kirk2016', kic=r['KIC'], label=f"morph {r.get('Morph', '')}", disposition='',
                         period_d=r.get('Per', ''), epoch_bkjd=epoch(r['BJD0'], stats, 'EB_Kirk2016') if r.get('BJD0') else '',
                         duration_h=''))
    return rows, stats, nps


def main():
    raw, out = sys.argv[1:3]
    rows, stats, nps = build(raw)
    buf = io.StringIO()
    w = csv.DictWriter(buf, COLS, lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    with gzip.open(out, 'wt') as f:
        f.write(buf.getvalue())
    by = {}
    for r in rows:
        by[r['source']] = by.get(r['source'], 0) + 1
    print('rows', by, 'pscomppars added', nps, 'blank/out-of-range epochs', stats)


if __name__ == '__main__':
    main()
