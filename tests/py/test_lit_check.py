#!/usr/bin/env python3
"""Offline tests of tools/analysis/lit_check.py (no network): period matching, verdicts, local catalogue run."""
import csv, os, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, '..', '..', 'tools', 'analysis')
sys.path.insert(0, TOOL)
import lit_check as L  # noqa: E402

nan = float('nan')
assert L.period_match(24.2479, 24.2479, 0.005) == '='
assert L.period_match(36.7444, 18.3722, 0.005) == 'x2'
assert L.period_match(24.2479, 18.3722, 0.005) is None          # 4:3 is not an alias
assert L.period_match(8.94103628, 2.235186, 0.005) == 'x4'   # KIC 7592165 against ARPS KACT 55
assert L.period_match(None, 18.3, 0.005) is None
assert L.period_match(10.0, nan, 0.005) is None
assert L.period_in_text(24.2479, 'a second signal at P = 24.25 d')
assert L.period_in_text(24.2479, 'P=24.24 days')
assert not L.period_in_text(24.2479, 'KIC 7287677 has 124.25 something')
assert not L.period_in_text(None, 'anything')
# a bare two-decimal number is not enough: it must read as a period (DeepSeek review, Dec 16)
assert not L.period_in_text(0.998855, 'KIC 10029231 has V = 1.00 mag brighter')
assert L.period_in_text(0.772303, 'an orbital period of 0.772 d')
assert L.period_in_text(24.2479, 'transits every 24.25\\,d')
# separation of a cone hit (5 arcsec east at dec 40)
assert abs(L.sep_arcsec(290, 40, 290 + 5 / 3600 / 0.76604, 40) - 5.0) < 0.01
assert L.sep_arcsec(290, 40, nan, 40) != L.sep_arcsec(290, 40, nan, 40)
# two single transits on one star stay two rows; a repeated periodic signal is merged
with tempfile.TemporaryDirectory() as td:
    f = os.path.join(td, 'in.csv')
    open(f, 'w').write('kic,period_d\n5868059,\n5868059,\n7287677,24.2479\n7287677,24.2479\n')
    rr = L.read_inputs([f])
    assert [r['kic'] for r in rr] == ['5868059', '5868059', '7287677'], rr

ok, tried = ['local', 'archive'], ['local', 'archive']
# known at our period
st, m, _ = L.verdict(18.3722, [('archive:cumulative', 'K04815.01 CANDIDATE', 18.3721835, False)], [], ok, tried, 0.005)
assert st == 'KNOWN' and m, (st, m)
# another signal on the star does not make ours known
st, _, _ = L.verdict(24.2479, [('archive:cumulative', 'K04815.01 CANDIDATE', 18.3721835, False)], [], ok, tried, 0.005)
assert st == 'NEW', st
# EB star at another period
st, _, _ = L.verdict(5.0, [('local:EB_Kirk2016', 'morph 0.6', 2.7, True)], [], ok, tried, 0.005)
assert st == 'EB_STAR', st
# papers mention the star, period not in the text
st, _, pl = L.verdict(24.2479, [], [('simbad', '2018ApJS..235...38T', 'Kepler DR25 catalog')], ok, tried, 0.005)
assert st == 'IN_PAPERS' and pl == ['2018ApJS..235...38T'], (st, pl)
# a snippet with our period makes it known
st, _, _ = L.verdict(24.2479, [], [('s2', 'Some paper', 'we find a 24.25 d signal in KIC 7287677')], ok, tried, 0.005)
assert st == 'KNOWN', st
# a failed source marks the answer incomplete
st, _, _ = L.verdict(24.2479, [], [], ['local'], tried, 0.005)
assert st == 'NEW?', st

# fraction hint: KIC 12105744 6.788643 d against its TCE at 33.9433 d is 5/1; 2x is left to period_match
assert L.period_related(6.788643, 33.9433) == '5/1'
assert L.period_related(10.0, 20.0) is None
assert L.period_related(24.2479, 18.3722) is None

# end to end, offline (local catalogue only)
d = tempfile.mkdtemp()
inp, out, md = (os.path.join(d, x) for x in ('in.csv', 'out.csv', 'out.md'))
with open(inp, 'w') as f:
    f.write('kic,period_d\n10797460,9.48803557\n10797460,13.1\n10284655,\n7037405,207.115\n8867434,5.06966239\n')
subprocess.run([sys.executable, os.path.join(TOOL, 'lit_check.py'), '--offline', inp, '--out', out, '--md', md,
                '--cache', os.path.join(d, 'c')], check=True, capture_output=True)
r = list(csv.DictReader(open(out)))
# 7037405: Kirk+2016 EB stored as '07037405' in the catalogue; must still match
# 8867434: in the ARPS (Caceres+2019) candidate table, data/known/independent_searches.csv
assert [x['lit_status'] for x in r] == ['KNOWN', 'NEW', 'NEW', 'KNOWN', 'KNOWN'], [x['lit_status'] for x in r]
assert 'ARPS' in r[4]['lit_matches'], r[4]['lit_matches']
assert 'K00752.01' in r[0]['lit_matches'] and 'K00752.01' in r[1]['lit_other_signals']
assert '| 10284655 | single |' in open(md).read()
# a source that crashes outright still marks its stars '?' (DeepSeek review, Dec 16)
def _boom(*a, **k):
    raise RuntimeError('test crash')
_orig = L.src_arxiv
L.src_arxiv = _boom
with tempfile.TemporaryDirectory() as td:
    res, tr = L.run([{'kic': '7287677', 'period_d': '24.2479'}], ['local', 'arxiv'], 0.005, td, log=lambda s: None)
    assert 'arxiv' in tr and res[0]['lit_status'].endswith('?'), (tr, res[0]['lit_status'])
L.src_arxiv = _orig

print('lit_check: all tests passed')
