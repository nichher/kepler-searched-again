#!/usr/bin/env python3
"""Literature and archive check of candidate signals: is the star, or this exact period, already known?

Runs after the vetter (vet_periodic.py passes, single-event passes, glow survivors) and before anything is
called a new find. It does not edit vet_periodic.py; it reads any CSV with columns kic and period_d (period_d
may be empty for a single transit) and writes the same rows back with four extra columns:

    lit_status   KNOWN      a catalogue entry on this star at this period (or x2, /2, x3, /3, x4, /4): KOI,
                            TCE, confirmed planet, TOI/CTOI, eclipsing-binary catalogue, or a candidate
                            table from an independent search (data/known/independent_searches.csv)
                 EB_STAR    the star is a catalogued eclipsing binary (any period) or SIMBAD calls it one
                 IN_PAPERS  no period match, but papers mention the star: someone has to read them
                 NEW        nothing found in any source that answered
                 (a trailing "?" means at least one source failed for this star, so the answer is incomplete)
    lit_matches  what matched, ";"-separated
    lit_papers   papers that mention the star (bibcode or title), ";"-separated, at most 8
    lit_sources  sources that answered for this star

Sources (all public, read-only, no account needed except ADS):
  local     data/known/all_known_signals.csv (all KOI deliveries, Q1-Q16/DR24/DR25 TCEs, Kirk+2016 EBs),
            data/known/independent_searches.csv (candidate tables of searches outside the Kepler pipeline,
            e.g. ARPS, Caceres+2019; non-transiting hot Jupiters, Millholland & Laughlin 2017) and
            data/known/known_longperiod_kics.csv (stars only: published long-period/single-transit lists)
  archive   NASA Exoplanet Archive TAP: cumulative KOI, DR25 KOI, DR25/DR24/Q1-Q16 TCE tables, and a
            15-arcsec cone on the TOI and confirmed-planet (ps) tables around the DR25 position
  exofop    ExoFOP target page by KIC id (TIC id, TOIs, CTOIs, count of follow-up files)
  simbad    SIMBAD TAP: main id, object types, and every paper SIMBAD links to the star (ADS bibcodes;
            SIMBAD also indexes stars that appear only in a paper's tables)
  ads       ADS full-text search for "KIC N" (only when ADS_TOKEN is set; free token from ADS)
  s2        Semantic Scholar full-text snippet search for "KIC N"; a snippet that also contains our
            period to 2 decimals is reported as a period match
  arxiv     arXiv search (title, abstract, comments) for "KIC N"
  openalex  OpenAlex full-text search for "KIC N"

Usage:
  lit_check.py IN.csv [IN2.csv ...] --out OUT.csv --md OUT.md [--sources local,archive,...] [--tol 0.005]
  lit_check.py --offline IN.csv --out OUT.csv     (local catalogue only: no network)
Rows are de-duplicated by (kic, period rounded to 0.001 d). Raw answers are cached in --cache (default
lit_cache/) so a rerun does not ask the services again.
"""
import argparse, csv, hashlib, json, math, os, re, sys, time, urllib.error, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import xmatch_known  # noqa: E402

UA = 'kepler-tps-rewrite lit_check (github.com/nichher/kepler-tps-rewrite)'
ARCHIVE = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
# The CDS host answers GitHub's runners with a 'Page unavailable' page, so the Harvard mirror goes first.
SIMBAD = ['https://simbad.harvard.edu/simbad/sim-tap/sync', 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync']
ALL_SOURCES = ['local', 'archive', 'exofop', 'simbad', 'ads', 's2', 'arxiv', 'openalex']
MULTS = ((1, '='), (2, 'x2'), (0.5, '/2'), (3, 'x3'), (1 / 3, '/3'), (4, 'x4'), (0.25, '/4'))
EB_TYPES = {'EB*', 'EB', 'EB?', 'EB*?', 'Al*', 'bL*', 'WU*', 'El*', 'SB*'}


# ---------------------------------------------------------------- matching (pure, tested offline)
def period_match(P, p, tol):
    """Name of the relation between our period P and a catalogue period p ('=', 'x2', ...) or None."""
    if not (P and p) or P != P or p != p:
        return None
    for m, name in MULTS:
        if abs(P / (p * m) - 1) < tol:
            return name
    return None


def period_related(P, p, tol=1e-4, nmax=10):
    """'n/d' when our period P is a small-integer fraction of a catalogue period p (p/P = n/d, n,d <= nmax,
    not 1, 2, 3, 4, 1/2, 1/3, 1/4, which period_match already covers), to within tol. A hint, not a verdict: with many
    signals per star some ratios land near a fraction by chance (about 1 in 300 pairs at tol 1e-4)."""
    if not (P and p) or P != P or p != p or period_match(P, p, 0.005):
        return None
    x = p / P
    for d in range(1, nmax + 1):
        for n in range(1, nmax + 1):
            if math.gcd(n, d) == 1 and abs(x / (n / d) - 1) < tol:
                return f'{n}/{d}'
    return None


NEIGHBOUR_ARCSEC = 2.0  # a cone hit farther than this from the DR25 position is another star


def sep_arcsec(ra1, de1, ra2, de2):
    """Small-angle separation in arcsec (nan if a position is missing)."""
    if any(v != v for v in (ra1, de1, ra2, de2)):
        return float('nan')
    dra = (ra2 - ra1) * math.cos(math.radians((de1 + de2) / 2))
    return math.hypot(dra, de2 - de1) * 3600


def period_in_text(P, text):
    """True if our period appears in text to 2 decimals (e.g. 24.2479 -> '24.25' or '24.24') AND reads as a
    period: followed by d/day(s) or preceded within 25 characters by 'P', 'period' or 'orbit'.
    A bare '1.00' or '0.77' in a snippet is too common to mark a signal as known."""
    if not P or not text:
        return False
    for s in {f'{P:.2f}', f'{int(P * 100) / 100:.2f}'}:
        for m in re.finditer(r'(?<![\d.])' + re.escape(s) + r'\d*', text):
            # the number as written must be our period rounded or truncated to ITS precision: '24.2479' and '24.25'
            # match 24.2479, '24.255' does not (DeepSeek audit 2026-12-17)
            tok = m.group(0); nd = len(tok.split('.')[1]) if '.' in tok else 0
            x = float(tok)
            if not (abs(round(P, nd) - x) < 1e-9 or abs(math.floor(P * 10 ** nd) / 10 ** nd - x) < 1e-9):
                continue
            after = text[m.end():m.end() + 8]
            before = text[max(0, m.start() - 25):m.start()]
            if re.match(r'\s*(?:\\,|~)?\s*(?:d\b|days?\b)', after) or \
                    re.search(r'(?:\bP\b|period|orbit)', before, re.I):
                return True
    return False


def verdict(P, entries, papers, ok, tried, tol):
    """entries: [(source, label, period, is_eb)]; papers: [(where, ref, snippet)].
    Returns (status, matches, papers_list)."""
    matches, eb, known = [], False, False
    for src, lab, p, is_eb in entries:
        rel = period_match(P, p, tol)
        if rel:
            matches.append(f'{src} {lab} {rel}')
            known = True
        if is_eb:
            eb = True
            if not rel:
                matches.append(f'{src} {lab} (EB, P={p:.4f})' if p == p else f'{src} {lab} (EB)')
    for where, ref, snip in papers:
        if period_in_text(P, snip):
            matches.append(f'{where} paper with our period: {ref}')
            known = True
    status = 'KNOWN' if known else 'EB_STAR' if eb else 'IN_PAPERS' if papers else 'NEW'
    if set(tried) - set(ok):
        status += '?'
    seen, plist = set(), []
    for _, ref, _ in papers:
        if ref not in seen:
            seen.add(ref); plist.append(ref)
    return status, sorted(set(matches)), plist


# ---------------------------------------------------------------- network with cache
class Net:
    def __init__(self, cache, delay=0.4, max_fail=8, max_age_days=30):
        self.cache, self.delay, self.max_fail = cache, delay, max_fail
        self.timeout = {'simbad.harvard.edu': 150}
        self.max_age = max_age_days * 86400  # older answers are asked again (new papers appear)
        self.fails = {}  # host -> consecutive failures; a host that keeps failing is skipped (circuit breaker)
        self.max_fail_host = {'api.semanticscholar.org': 40, 'api.openalex.org': 12, 'simbad.harvard.edu': 30}
        os.makedirs(cache, exist_ok=True)

    def get(self, url, data=None, headers=None, key=None, tries=3):
        full = url + (urllib.parse.urlencode(data) if data else '')
        # Name the cache file by a hash of the whole request: a long query cut to its tail collided across tables.
        key = (key or urllib.parse.urlparse(url).netloc) + '_' + hashlib.sha1(full.encode()).hexdigest()[:20]
        path = os.path.join(self.cache, key)
        if os.path.exists(path) and time.time() - os.path.getmtime(path) < self.max_age:
            return open(path, encoding='utf-8', errors='replace').read()
        host = urllib.parse.urlparse(url).netloc
        mf = self.max_fail_host.get(host, self.max_fail)
        if self.fails.get(host, 0) >= mf:
            raise RuntimeError(f'{host}: skipped after {mf} failures in a row')
        body = urllib.parse.urlencode(data).encode() if data else None
        last = None
        for i in range(tries):
            try:
                req = urllib.request.Request(url, data=body, headers={'User-Agent': UA, **(headers or {})})
                with urllib.request.urlopen(req, timeout=self.timeout.get(host, 60)) as r:
                    txt = r.read().decode('utf-8', errors='replace')
                open(path, 'w', encoding='utf-8').write(txt)
                self.fails[host] = 0
                time.sleep(self.delay)
                return txt
            except urllib.error.HTTPError as e:
                try:
                    last = f'HTTP {e.code}: {e.read()[:200]!r}'
                except Exception:  # noqa: BLE001
                    last = f'HTTP {e.code}'
                if e.code in (400, 401, 403, 404):
                    break
                # SIMBAD's mirror answers 503 "TAP service too busy" now and then; it clears in tens of seconds.
                time.sleep(3 * (i + 1) * (4 if e.code == 429 else 5 if e.code == 503 and 'simbad' in host else 1))
            except Exception as e:  # noqa: BLE001
                last = str(e)[:80]
                time.sleep(3 * (i + 1))
        self.fails[host] = self.fails.get(host, 0) + 1
        raise RuntimeError(f'{url.split("?")[0]}: {last}')


def tap_rows(net, url, query, extra=None, tries=3):
    data = {'query': query, 'format': 'csv'}
    if extra:
        data = {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': query}
    txt = net.get(url, data=data, tries=tries)
    if txt.lstrip().startswith('<'):
        raise RuntimeError(f'{url}: not CSV: {txt[:300]!r}')
    rows = list(csv.DictReader(txt.splitlines()))
    m = re.search(r'select\s+(.*?)\s+from', query, re.I | re.S)
    if m:
        need = [c.strip().split('.')[-1].split(' as ')[-1] for c in m.group(1).split(',')]
        head = txt.splitlines()[0] if txt else ''
        if not all(c in head.split(',') for c in need):
            raise RuntimeError(f'unexpected answer for {need}: {txt[:300]!r}')
    return rows


DEADLINE = {}  # source name -> time.time() after which it stops asking (set in run())


def over(name):
    return time.time() > DEADLINE.get(name, float('inf'))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float('nan')


# ---------------------------------------------------------------- sources
KNOWN_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'known')
# Searches outside the Kepler pipeline whose candidate tables are not in data/known/independent_searches.csv
# (their catalogues sit on VizieR, which GitHub's runners cannot reach). A star they mention gets a note so
# someone compares periods by hand.
UNLOADED_SEARCHES = {
    '2020AJ....159..124K': 'Kunimoto+2020 search of all Kepler data',
    '2012ApJS..199...24T': 'Tenenbaum+2012 Q1-Q3 TCE list',
    '2012ApJ...754..129S': 'Planet Hunters short-period search (Schwamb+2012)',
    '2013ApJ...776...10W': 'Planet Hunters (Wang+2013)',
    '2015ApJ...815..127W': 'Planet Hunters long-period (Wang+2015)',
}


def src_local(kics, tol):
    known = xmatch_known.load()
    out = {k: [] for k in kics}
    for k in kics:
        for src, lab, p in known.get(k, []):
            out[k].append((f'local:{src}', lab, p, src.startswith('EB')))
    path = os.path.join(KNOWN_DIR, 'independent_searches.csv')
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            k = str(int(r['kic']))
            if k in out:
                out[k].append((f"local:{r['source']}", f"{r['source']} {r['label']}", float(r['period_d']), False))
    return out


def local_star_notes(kics):
    """Notes for stars on published long-period/single-transit lists (stars only, no periods)."""
    notes = {k: [] for k in kics}
    path = os.path.join(KNOWN_DIR, 'known_longperiod_kics.csv')
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            k = str(int(r['kepid']))
            if k in notes:
                notes[k].append(f"on a published long-period/single-transit candidate list (arXiv {r['sources']})")
    return notes


def src_archive(net, kics, log):
    out = {k: [] for k in kics}
    pos = {}
    tables = [
        ('cumulative', "select kepid,kepoi_name,kepler_name,koi_disposition,koi_period from cumulative where kepid in ({})",
         lambda r: (f"{r['kepoi_name']} {r.get('kepler_name') or ''} {r['koi_disposition']}".replace('  ', ' '), r['koi_period'])),
        ('DR25_KOI', "select kepid,kepoi_name,koi_disposition,koi_period from q1_q17_dr25_koi where kepid in ({})",
         lambda r: (f"{r['kepoi_name']} {r['koi_disposition']}", r['koi_period'])),
        ('DR25_TCE', "select kepid,tce_plnt_num,tce_period from q1_q17_dr25_tce where kepid in ({})",
         lambda r: (f"TCE{r['tce_plnt_num']}", r['tce_period'])),
        ('DR24_TCE', "select kepid,tce_plnt_num,tce_period from q1_q17_dr24_tce where kepid in ({})",
         lambda r: (f"TCE{r['tce_plnt_num']}", r['tce_period'])),
        ('Q1Q16_TCE', "select kepid,tce_plnt_num,tce_period from q1_q16_tce where kepid in ({})",
         lambda r: (f"TCE{r['tce_plnt_num']}", r['tce_period'])),
    ]
    tab_ok = {}  # kic -> number of tables that answered for its chunk
    for i in range(0, len(kics), 200):
        part = kics[i:i + 200]
        chunk = ','.join(part)
        n_ok = 0
        for name, q, f in tables:
            try:
                for r in tap_rows(net, ARCHIVE, q.format(chunk)):
                    lab, p = f(r)
                    out[r['kepid']].append((f'archive:{name}', lab.strip(), fnum(p), False))
                n_ok += 1
            except Exception as e:  # noqa: BLE001
                log(f'archive {name}: {e}')
        for k in part:
            tab_ok[k] = n_ok
        try:
            for r in tap_rows(net, ARCHIVE, "select kepid,ra,dec from keplerstellar where "
                              f"st_delivname='q1_q17_dr25_stellar' and kepid in ({chunk})"):
                pos[r['kepid']] = (fnum(r['ra']), fnum(r['dec']))
        except Exception as e:  # noqa: BLE001
            log(f'archive keplerstellar: {e}')
    cone_ok = {}
    for k in kics:
        if k not in pos or over('archive'):
            continue
        ra, de = pos[k]
        # The toi table has no ADQL geometry index (ORA-00904 HTM20), so both tables use a 15" box.
        d = 0.0042
        dra = d / max(math.cos(math.radians(de)), 0.05)
        circ = f"ra between {ra - dra} and {ra + dra} and dec between {de - d} and {de + d}"
        good = True
        for name, q, f in (
                ('TOI', f"select toi,tid,tfopwg_disp,pl_orbper,ra,dec from toi where {circ}",
                 lambda r: (f"TOI-{r['toi']} TIC {r['tid']} {r['tfopwg_disp']}", r['pl_orbper'])),
                ('planet', f"select pl_name,pl_orbper,disc_facility,ra,dec from pscomppars where {circ}",
                 lambda r: (f"{r['pl_name']} ({r['disc_facility']})", r['pl_orbper']))):
            try:
                for r in tap_rows(net, ARCHIVE, q):
                    lab, p = f(r)
                    sep = sep_arcsec(ra, de, fnum(r.get('ra')), fnum(r.get('dec')))
                    if sep == sep and sep > NEIGHBOUR_ARCSEC:
                        # another star in the box: if its period matches, our signal is probably light
                        # from that neighbour (a blend), which is still an already known signal.
                        lab = f'{lab} on a NEIGHBOUR {sep:.1f}" away (our signal may be its light)'
                    out[k].append((f'archive:{name}', lab, fnum(p), False))
            except Exception as e:  # noqa: BLE001
                good = False
                log(f'archive {name} cone KIC {k}: {e}')
        cone_ok[k] = good
    ok_by = {k: tab_ok.get(k, 0) == len(tables) and cone_ok.get(k, False) for k in kics}
    return out, ok_by, pos


def src_exofop(net, kics, log):
    """ExoFOP (the old ExoFOP-Kepler pages now 404; ExoFOP-TESS resolves KIC ids): TIC id, TOIs, CTOIs, follow-up files."""
    out, ok, info = {k: [] for k in kics}, {}, {}
    for k in kics:
        if over('exofop'):
            break
        good, notes = True, []
        try:
            t = net.get('https://exofop.ipac.caltech.edu/tess/target.php?' + urllib.parse.urlencode(
                {'id': f'KIC {k}', 'json': ''}))
            j = json.loads(t)
            tic = (j.get('basic_info') or {}).get('tic_id') or ''
            for toi in j.get('tois') or []:
                out[k].append(('exofop:TOI', f"TOI-{toi.get('toi')} {toi.get('tfopwg_disp') or ''}".strip(),
                               fnum(toi.get('period')), False))
            for c in j.get('ctois') or []:
                out[k].append(('exofop:CTOI', f"CTOI {c.get('ctoi')}", fnum(c.get('period')), False))
            nfu = sum(len(j.get(s) or []) for s in ('imaging', 'spectroscopy', 'photometry'))
            if tic:
                notes.append(f'TIC {tic}')
            if nfu:
                notes.append(f'ExoFOP-TESS follow-up files {nfu}')
        except Exception as e:  # noqa: BLE001
            good = False; log(f'exofop tess {k}: {e}')
        ok[k], info[k] = good, notes
    return out, ok, info


def src_simbad(net, kics, log):
    """One star per query: the Harvard mirror answers 503/504 to batched joins."""
    out, papers, ok = {k: [] for k in kics}, {k: [] for k in kics}, {}
    for k in kics:
        if over('simbad'):
            break
        # basic.otype is the main type only; the otypes table join times out on the mirror.
        q_types = f"select b.main_id, b.otype from ident as i join basic as b on b.oid = i.oidref where i.id = 'KIC {k}'"
        q_refs = ("select r.bibcode, r.title from ident as i join has_ref as h on h.oidref = i.oidref "
                  f"join ref as r on r.oidbib = h.oidbibref where i.id = 'KIC {k}'")
        done = False
        for url in SIMBAD:
            try:
                rows_t = tap_rows(net, url, q_types, extra=True, tries=5)
                rows_r = tap_rows(net, url, q_refs, extra=True, tries=5)
                for r in rows_t:
                    ot = (r.get('otype') or '').strip()
                    if ot in EB_TYPES:
                        out[k].append(('simbad', f"{r['main_id']} otype {ot}", float('nan'), True))
                for r in rows_r:
                    papers[k].append(('simbad', r['bibcode'], r.get('title') or ''))
                done = True
                break
            except Exception as e:  # noqa: BLE001
                log(f'simbad {k} {url.split("/")[2]}: {str(e)[:160]}')
        ok[k] = done
    return out, papers, ok


def src_ads(net, kics, log):
    tok = os.environ.get('ADS_TOKEN')
    if not tok:
        return None, None
    papers, ok = {k: [] for k in kics}, {}
    for k in kics:
        if over('ads'):
            break
        q = f'full:"KIC {k}" OR full:"KIC{k}" OR full:"KIC-{k}"'
        try:
            j = json.loads(net.get('https://api.adsabs.harvard.edu/v1/search/query?' + urllib.parse.urlencode(
                {'q': q, 'fl': 'bibcode,title', 'rows': 50}), headers={'Authorization': f'Bearer {tok}'},
                key=f'ads_{k}'))
            for d in j['response']['docs']:
                papers[k].append(('ads', d['bibcode'], ' '.join(d.get('title') or [])))
            ok[k] = True
        except Exception as e:  # noqa: BLE001
            ok[k] = False; log(f'ads {k}: {e}')
    return papers, ok


def src_s2(net, kics, log):
    if not os.environ.get('S2_API_KEY'):
        return None, None  # without a key the snippet search answers 429 to everything (seen on GitHub runners)
    papers, ok = {k: [] for k in kics}, {}
    hdr = {'x-api-key': os.environ['S2_API_KEY']}
    for k in kics:
        if over('s2'):
            break
        try:
            j = json.loads(net.get('https://api.semanticscholar.org/graph/v1/snippet/search?' + urllib.parse.urlencode(
                {'query': f'"KIC {k}"', 'limit': 20}), headers=hdr, key=f's2_{k}', tries=4))
            for d in j.get('data') or []:
                txt = (d.get('snippet') or {}).get('text') or ''
                if str(k) not in txt.replace(' ', ''):
                    continue  # fuzzy hit on another number
                title = (d.get('paper') or {}).get('title') or '?'
                papers[k].append(('s2', title, txt))
            ok[k] = True
        except Exception as e:  # noqa: BLE001
            ok[k] = False; log(f's2 {k}: {e}')
        time.sleep(3)
    return papers, ok


def src_arxiv(net, kics, log):
    papers, ok = {k: [] for k in kics}, {}
    for k in kics:
        if over('arxiv'):
            break
        try:
            x = net.get('https://export.arxiv.org/api/query?' + urllib.parse.urlencode(
                {'search_query': f'all:"KIC {k}"', 'max_results': 20}), key=f'arxiv_{k}')
            for ent in re.findall(r'<entry>(.*?)</entry>', x, re.S):
                t = re.search(r'<title>(.*?)</title>', ent, re.S)
                s = re.search(r'<summary>(.*?)</summary>', ent, re.S)
                aid = re.search(r'<id>(.*?)</id>', ent)
                text = (t.group(1) if t else '') + ' ' + (s.group(1) if s else '')
                if str(k) in text:
                    papers[k].append(('arxiv', aid.group(1).strip() if aid else '?', text))
            ok[k] = True
        except Exception as e:  # noqa: BLE001
            ok[k] = False; log(f'arxiv {k}: {e}')
        time.sleep(3)
    return papers, ok


def src_openalex(net, kics, log):
    papers, ok = {k: [] for k in kics}, {}
    for k in kics:
        if over('openalex'):
            break
        try:
            q = {'filter': f'fulltext.search:"KIC {k}"', 'per-page': 25, 'select': 'id,doi,display_name'}
            if os.environ.get('OPENALEX_API_KEY'):
                q['api_key'] = os.environ['OPENALEX_API_KEY']
            j = json.loads(net.get('https://api.openalex.org/works?' + urllib.parse.urlencode(q),
                                   key=f'openalex_{k}'))
            time.sleep(1.5)  # the free tier answers 429 after about 100 quick requests
            for d in j.get('results') or []:
                papers[k].append(('openalex', d.get('doi') or d.get('id'), d.get('display_name') or ''))
            ok[k] = True
        except Exception as e:  # noqa: BLE001
            ok[k] = False; log(f'openalex {k}: {e}')
    return papers, ok


# ---------------------------------------------------------------- main
def read_inputs(paths):
    rows, seen = [], set()
    for path in paths:
        for r in csv.DictReader(open(path)):
            k = str(int(float(r['kic'])))
            P = fnum(r.get('period_d'))
            # rows without a period (single transits) are never merged: two events on one star are two rows
            key = (k, round(P, 3)) if P == P else (k, None, os.path.basename(path), len(rows))
            if key in seen:
                continue
            seen.add(key)
            r = dict(r); r['kic'] = k; r['_src'] = os.path.basename(path)
            rows.append(r)
    return rows


def run(rows, sources, tol, cache, budget=900, log=lambda s: print(s, file=sys.stderr, flush=True)):
    kics = sorted({r['kic'] for r in rows}, key=int)
    net = Net(cache)
    entries = {k: [] for k in kics}
    papers = {k: [] for k in kics}
    ok = {k: [] for k in kics}
    tried = []
    notes = {k: [] for k in kics}

    def add(src, e=None, p=None, okmap=None):
        for k in kics:
            if e:
                entries[k] += e.get(k, [])
            if p:
                papers[k] += p.get(k, [])
            if okmap is None or okmap.get(k):
                ok[k].append(src)

    if 'local' in sources:
        tried.append('local'); add('local', e=src_local(kics, tol))
        for k, v in local_star_notes(kics).items():
            notes[k] += v
    if 'ads' in sources and not os.environ.get('ADS_TOKEN'):
        log('ads: skipped (no ADS_TOKEN)'); sources = [x for x in sources if x != 'ads']
    if 's2' in sources and not os.environ.get('S2_API_KEY'):
        log('s2: skipped (no S2_API_KEY)'); sources = [x for x in sources if x != 's2']
    jobs = {
        'archive': lambda: src_archive(net, kics, log),
        'exofop': lambda: src_exofop(net, kics, log),
        'simbad': lambda: src_simbad(net, kics, log),
        'ads': lambda: src_ads(net, kics, log),
        's2': lambda: src_s2(net, kics, log),
        'arxiv': lambda: src_arxiv(net, kics, log),
        'openalex': lambda: src_openalex(net, kics, log),
    }
    names = [n for n in jobs if n in sources]
    t0 = time.time()
    for n in names:
        DEADLINE[n] = t0 + budget
    import concurrent.futures as cf
    with cf.ThreadPoolExecutor(max_workers=max(1, len(names))) as ex:
        futs = {n: ex.submit(jobs[n]) for n in names}
        res = {}
        for n in names:
            try:
                res[n] = futs[n].result()
            except Exception as e:  # noqa: BLE001
                log(f'{n}: crashed: {e}')
    for n in names:
        tried.append(n)  # a source that crashed is still 'tried', so its stars get '?'
        if n not in res:
            continue
        r = res[n]
        if n == 'archive':
            add(n, e=r[0], okmap=r[1])
        elif n == 'exofop':
            add(n, e=r[0], okmap=r[1])
            for k in kics:
                notes[k] += r[2].get(k, [])
        elif n == 'simbad':
            add(n, e=r[0], p=r[1], okmap=r[2])
        else:
            add(n, p=r[0], okmap=r[1])
        nok = sum(1 for k in kics if n in ok[k])
        log(f'{n}: answered for {nok} of {len(kics)} stars ({time.time() - t0:.0f} s)')
    for k in kics:
        ebp = [t for _, _, t in papers[k] if re.search(r'eclipsing|binar', t or '', re.I)]
        if ebp:
            notes[k].append(f'{len(ebp)} linked paper(s) about binaries or eclipsing binaries mention the star')
        srch = sorted({UNLOADED_SEARCHES[b] for _, b, _ in papers[k] if b in UNLOADED_SEARCHES})
        if srch:
            notes[k].append('listed by an independent search whose periods are not loaded here, compare by hand: '
                            + ', '.join(srch))
    out = []
    for r in rows:
        k, P = r['kic'], fnum(r.get('period_d'))
        st, m, pl = verdict(P if P == P else None, entries[k], papers[k], ok[k], tried, tol)
        others = sorted({f'{lab} P={p:.4f}' for s, lab, p, _ in entries[k] if p == p and not period_match(P, p, tol)})
        rel = sorted({f'{lab} P={p:.4f} is {period_related(P, p)} of ours' for s, lab, p, _ in entries[k]
                      if period_related(P, p)})
        r = dict(r)
        r.update(lit_related='; '.join(rel[:4]), lit_status=st, lit_matches='; '.join(m), lit_papers='; '.join(pl[:8]) + (f' (+{len(pl) - 8})' if len(pl) > 8 else ''),
                 lit_n_papers=len(pl), lit_other_signals='; '.join(others[:6]), lit_notes='; '.join(notes[k]),
                 lit_sources=','.join(ok[k]))
        out.append(r)
    return out, tried


def links(k):
    return (f'[archive](https://exoplanetarchive.ipac.caltech.edu/overview/KIC%20{k}) · '
            f'[ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=KIC%20{k}) · '
            f'[SIMBAD](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=KIC+{k}) · '
            f'[ADS](https://ui.adsabs.harvard.edu/search/q=full%3A%22KIC%20{k}%22)')


def write_md(out, tried, path):
    order = {'KNOWN': 0, 'EB_STAR': 1, 'IN_PAPERS': 2, 'NEW': 3}
    rows = sorted(out, key=lambda r: (order.get(r['lit_status'].rstrip('?'), 9), int(r['kic'])))
    cnt = {}
    for r in out:
        cnt[r['lit_status']] = cnt.get(r['lit_status'], 0) + 1
    with open(path, 'w') as f:
        f.write(f"Sources that ran: {', '.join(tried)}. Counts: "
                + ', '.join(f'{k} {v}' for k, v in sorted(cnt.items())) + '\n\n')
        f.write('| KIC | period (d) | from | status | matches | papers mentioning the star | other signals on the star | period a simple fraction of a known one (hint) | links |\n'
                '|---|---|---|---|---|---|---|---|---|\n')
        for r in rows:
            P = fnum(r.get('period_d'))
            f.write(f"| {r['kic']} | {P:.4f} | {r['_src']} | {r['lit_status']} | {r['lit_matches'] or '-'} | "
                    f"{r['lit_n_papers']}: {r['lit_papers'] or '-'} | {r['lit_other_signals'] or '-'} | {r.get('lit_related') or '-'} | {links(r['kic'])} |\n"
                    .replace('nan', 'single'))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inputs', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--md')
    ap.add_argument('--sources', default=','.join(ALL_SOURCES))
    ap.add_argument('--offline', action='store_true', help='local catalogue only')
    ap.add_argument('--tol', type=float, default=0.005)
    ap.add_argument('--cache', default='lit_cache')
    ap.add_argument('--budget', type=float, default=900, help='seconds per source; stars not reached get "?"')
    a = ap.parse_args()
    sources = ['local'] if a.offline else a.sources.split(',')
    rows = read_inputs(a.inputs)
    out, tried = run(rows, sources, a.tol, a.cache, a.budget)
    cols = list(dict.fromkeys(k for r in out for k in r if k != '_src')) + ['input_file']
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore')
        w.writeheader()
        for r in out:
            w.writerow({**r, 'input_file': r['_src']})
    if a.md:
        write_md(out, tried, a.md)
    for r in out:
        print(r['kic'], r.get('period_d', ''), r['lit_status'], r['lit_matches'] or '-', f"papers {r['lit_n_papers']}")


if __name__ == '__main__':
    main()
