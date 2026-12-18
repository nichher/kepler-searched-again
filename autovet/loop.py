"""autovet: Karpathy-style improvement loop for tools/analysis/vet_periodic.py's verdict logic.

  python3 autovet/loop.py --repo . --log-dir LOGDIR [--iters N] [--fake FILE] [--conf autovet.conf]

State lives in LOGDIR (the autovet-log branch checkout): accepted_section.py, state.json, attempts.jsonl, diffs/, spend.json,
summary.md. The LLM only sees public DR25 rows of the dev split (metric columns, no star ids). The test split is not in this
repo (cache_devval.csv.gz has dev + val only). Candidate code runs in a subprocess with a clean environment."""
import argparse, collections, datetime, hashlib, json, os, random, re, shutil, subprocess, sys, tempfile, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import evaluator as ev, llm

START, END = '# v2.2 consistency cutoffs', 'def plot('
VP = 'tools/analysis/vet_periodic.py'
CLEAN_ENV = {k: v for k, v in os.environ.items() if k in ('PATH', 'HOME', 'LANG', 'LC_ALL')}   # no API keys / tokens for candidate code
FORBID = re.compile(r'\b(import|open|exec|eval|compile|__import__|subprocess|globals|locals|getattr|setattr|environ)\b|\bos\.|\bsys\.|\b\d{7,8}\b|\bkic\b', re.I)

def conf(path):
    c = dict(ENABLED='1', ITERS='40', PAID_CAP_USD='1.0', GEMINI_MODEL='auto', OR_MODEL='deepseek/deepseek-v4.1-flash-1214', USE_FREE='1', TEST_CMD='1', MAX_MIN='150', SEED='0')
    for l in open(path) if os.path.exists(path) else []:
        l = l.split('#')[0].strip()
        if '=' in l: k, v = l.split('=', 1); c[k.strip()] = v.strip().strip('"\'')
    return c

def split_file(text):
    a, b = text.index(START), text.index(END)
    assert text.count(START) == 1 and text.count(END) == 1
    return text[:a], text[a:b], text[b:]

def n_lines_changed(base, new):
    import difflib
    return sum(1 for l in difflib.unified_diff(base.splitlines(), new.splitlines(), lineterm='', n=0) if l[:1] in '+-' and l[:3] not in ('+++', '---'))

def normalize_diff(diff, section):
    """LLM diffs often carry wrong @@ counts / numbers: rebuild every hunk header from its body (like git apply --recount)"""
    sl = [l.rstrip() for l in section.splitlines()]
    hunks, cur = [], None
    for l in diff.splitlines():
        if l.startswith('@@'): cur = []; hunks.append(cur); continue
        if cur is None or l.startswith(('--- ', '+++ ')) and not cur: continue
        cur.append(l)
    out = ['--- section.py', '+++ section.py']
    for body in hunks:
        while body and body[-1].strip() == '' : body.pop()
        norm = []
        for l in body:
            if l[:1] in ('+', '-', ' '): norm.append(l)
            elif l == '': norm.append(' ')
            else: norm.append(' ' + l)
        old = [l[1:].rstrip() for l in norm if l[0] in ' -']; new_n = sum(l[0] in ' +' for l in norm)
        start = 1
        for i in range(len(sl) - len(old) + 1):
            if sl[i:i + len(old)] == old: start = i + 1; break
        out.append(f'@@ -{start},{len(old)} +{start},{new_n} @@'); out += norm
    return '\n'.join(out) + '\n'

def apply_patch(section, diff):
    diff = normalize_diff(diff, section)
    d = tempfile.mkdtemp()
    open(f'{d}/section.py', 'w').write(section); open(f'{d}/p.diff', 'w').write(diff)
    r = subprocess.run(['patch', '--fuzz=3', '-N', '--no-backup-if-mismatch', '-r', '/dev/null', f'{d}/section.py', '-i', f'{d}/p.diff'], capture_output=True, text=True)
    if r.returncode: return None, (r.stdout + r.stderr)[-300:]
    return open(f'{d}/section.py').read(), ''

def extract_diff(text):
    m = re.search(r'```(?:diff|patch)?\n(.*?)```', text, re.S)
    d = m.group(1) if m else text
    if '@@' not in d: return None, ''
    r = re.search(r'RATIONALE:\s*(.+)', text); return d if d.endswith('\n') else d + '\n', (r.group(1).strip()[:300] if r else '')

def run_eval(cand, splits, lines, env_dir):
    r = subprocess.run([sys.executable, f'{HERE}/eval_worker.py', cand, splits, '--lines', str(lines)], capture_output=True, text=True,
                       env=CLEAN_ENV, cwd=env_dir, timeout=300)
    if r.returncode: raise RuntimeError('eval failed: ' + r.stderr[-300:])
    return json.loads(r.stdout)

def run_tests(repo, cand_text, base_text):
    path = f'{repo}/{VP}'
    open(path, 'w').write(cand_text)
    try:
        tests = sorted(f for f in os.listdir(f'{repo}/tests/py') if f.startswith('test_vet') and f.endswith('.py'))
        ps = [(t, subprocess.Popen([sys.executable, f'tests/py/{t}'], cwd=repo, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                   env=CLEAN_ENV)) for t in tests]
        bad = []
        for t, p in ps:
            o = p.communicate(timeout=900)[0]
            if p.returncode: bad.append(f'{t}: ' + o.strip().splitlines()[-1][:200])
        return bad
    finally:
        open(path, 'w').write(base_text)

def used_cols(section):
    cs = set(re.findall(r"g\('(\w+)'\)", section) + re.findall(r"o\.get\('(\w+)'", section) + re.findall(r"\bo\['(\w+)'\]", section) + re.findall(r"'(\w+)' in o", section))
    return sorted(cs - {'fails', 'warn', 'pass'})

def sig(v):
    try: f = float(v)
    except (TypeError, ValueError): return str(v)
    return 'nan' if f != f else f'{f:.4g}'

def sample_misses(rows, res, cols, rng, n=(10, 12, 8)):
    """dev misclassifications: confirmed planets the verdict fails, false positives and inverted-control rows it passes"""
    def pick(label, passed, k):
        idx = [i for i, r in enumerate(rows) if r['label'] == label and (res['fails'][i] == '' or res['fails'][i] is None) == passed and not str(res['fails'][i]).startswith(('no-data', 'error'))]
        rng.shuffle(idx); return idx[:k]
    out = []
    for lab, passed, k, tag in (('CONFIRMED', False, n[0], 'REAL PLANET, FAILED'), ('FP', True, n[1], 'KOI FALSE POSITIVE, PASSED'), ('INV', True, n[2], 'INVERTED CONTROL (must fail), PASSED')):
        for i in pick(lab, passed, k):
            r = rows[i]; extra = f" fails=[{res['fails'][i]}]" if not passed else ''
            out.append(f"[{tag}{extra}" + (f" ss_flag={r['fp_ss']}" if lab == 'FP' else '') + '] ' + ' '.join(f'{c}={sig(r.get(c))}' for c in cols if c in r))
    return out

PROMPT = """You are improving the verdict logic of a Kepler transit-candidate vetter (vet_periodic.py, v2.6.1). Public DR25 data only.
The verdict() function takes a row of precomputed metrics `o` and decides pass / fail (list `f` of failure names, `warn` of warnings).
Rows are held-out DR25 KOIs (CONFIRMED planets we want to KEEP, KOI false positives we want to REJECT) and an inverted-light-curve
control (any pass there is a false alarm and costs 5x). Objective on the dev split (higher is better):
    J = kept_planet_fraction - 1.0 * false_positive_pass_fraction - 5.0 * inverted_false_alarm_rate - {pen} * (lines changed vs v2.6.1)
Current dev score: {cur}
Baseline v2.6.1 dev score: {base}

Task: propose ONE small, readable change to the code section below (thresholds, a condition, or one new rule built from the metric
columns that already exist; no learned models, no lookup tables or constants keyed to individual rows/stars, no new imports, no
file or network access). The change must keep existing behaviour tests passing, so do not break the documented rules wholesale; prefer
changes you can justify physically. Do NOT change anything outside this section. Changes that only help the dev rows shown but have no
physical reason will fail on a held-out validation split.

Recent attempts (newest last): {hist}

Dev failure counts of confirmed planets that are lost (name: count): {lost}
Sample of ~30 dev misclassifications (metric columns used by the section only):
{rows}

Current section (file section.py; line numbers in @@ headers need not be exact):
```python
{section}
```

Reply with one line `RATIONALE: <one sentence>` and then exactly one unified diff in a ```diff fence, against section.py (3 lines of context)."""

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--repo', default='.'); ap.add_argument('--log-dir', required=True); ap.add_argument('--iters', type=int)
    ap.add_argument('--fake'); ap.add_argument('--conf', default='autovet.conf'); ap.add_argument('--no-tests', action='store_true')
    a = ap.parse_args()
    repo = os.path.abspath(a.repo); L = os.path.abspath(a.log_dir); os.makedirs(f'{L}/diffs', exist_ok=True)
    C = conf(f'{repo}/{a.conf}'); iters = a.iters or int(C['ITERS'])
    if C['ENABLED'] != '1': print('autovet disabled in conf'); return
    t_end = time.time() + 60 * int(C['MAX_MIN'])
    base_text = open(f'{repo}/{VP}').read(); head, base_sec, tail = split_file(base_text)
    acc = f'{L}/accepted_section.py'
    cur_sec = open(acc).read() if os.path.exists(acc) else base_sec
    work = tempfile.mkdtemp(prefix='av_'); today = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d')
    sp = f'{L}/spend.json'; spend = json.load(open(sp)) if os.path.exists(sp) else {}
    def spent(): return float(spend.get(today, {}).get('paid_usd', 0.0))
    def book(info):
        d = spend.setdefault(today, {'paid_usd': 0.0, 'calls': {}})
        k = f"{info['provider']}:{info['model']}"; d['calls'][k] = d['calls'].get(k, 0) + 1
        if info['provider'] == 'openrouter' and not info['model'].endswith(':free'): d['paid_usd'] = round(d['paid_usd'] + info['cost_usd'], 6)
        json.dump(spend, open(sp, 'w'), indent=1)
    fake = iter(json.load(open(a.fake))) if a.fake else None
    prop = llm.Proposer(C['GEMINI_MODEL'], C['OR_MODEL'], spent, float(C['PAID_CAP_USD']), C['USE_FREE'] == '1') if not fake else None
    rows = {s: ev.load(s) for s in ('dev', 'val')}
    def full(sec): p = f'{work}/cand.py'; open(p, 'w').write(head + sec + tail); return p
    lines_cur = n_lines_changed(base_sec, cur_sec)
    R0 = run_eval(full(base_sec), 'dev,val', 0, work); Rc = run_eval(full(cur_sec), 'dev,val', lines_cur, work)
    print('baseline v2.6.1  dev', ev.fmt(R0['dev']), '| val', ev.fmt(R0['val']))
    print('current          dev', ev.fmt(Rc['dev']), '| val', ev.fmt(Rc['val']))
    af = f'{L}/attempts.jsonl'; attempts = [json.loads(l) for l in open(af)] if os.path.exists(af) else []
    seen = {x.get('diff_sha') for x in attempts}; rng = random.Random(int(C['SEED']) + len(attempts)); stats = collections.Counter()
    for it in range(iters):
        if time.time() > t_end or conf(f'{repo}/{a.conf}')['ENABLED'] != '1': print('stopping: time / conf'); break
        n = len(attempts) + 1; rec = dict(n=n, time=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), status='?')
        try:
            hist = '; '.join(f"#{x['n']} {x['status']}{' dJdev=%+.4f' % x['dJ_dev'] if 'dJ_dev' in x else ''}: {x.get('rationale', '')[:110]}" for x in attempts[-15:]) or 'none yet'
            cols = used_cols(cur_sec)
            lost = collections.Counter(w for i, r in enumerate(rows['dev']) if r['label'] == 'CONFIRMED' for w in str(Rc['dev']['fails'][i]).split())
            prompt = PROMPT.format(pen=ev.COMPLEX_PER_LINE, cur=ev.fmt(Rc['dev']), base=ev.fmt(R0['dev']), hist=hist, lost=dict(lost.most_common(12)),
                                   rows='\n'.join(sample_misses(rows['dev'], Rc['dev'], cols, rng)), section=cur_sec)
            if fake: text, info = next(fake), dict(provider='fake', model='fake', cost_usd=0.0, in_tokens=0, out_tokens=0)
            else: text, info = prop(prompt); book(info)
            rec.update(provider=info['provider'], model=info['model'], cost_usd=info['cost_usd'], in_tokens=info['in_tokens'], out_tokens=info['out_tokens'])
            diff, why = extract_diff(text); rec['rationale'] = why
            if not diff: rec['raw_head'] = text[:400]; raise ValueError('no-diff')
            rec['diff_sha'] = hashlib.sha1(diff.encode()).hexdigest()[:12]; open(f'{L}/diffs/{n:04d}.diff', 'w').write(diff)
            if not any(l.startswith(('+', '-')) and not l.startswith(('+++', '---')) for l in diff.splitlines()): raise ValueError('no-diff')
            if rec['diff_sha'] in seen: raise ValueError('duplicate-diff')
            seen.add(rec['diff_sha'])
            bad = [l for l in diff.splitlines() if l.startswith('+') and not l.startswith('+++') and FORBID.search(l)]
            if bad: raise ValueError('forbidden-token: ' + bad[0][:80])
            new_sec, err = apply_patch(cur_sec, diff)
            if new_sec is None: rec['raw_head'] = text[:300]; raise ValueError('patch-failed: ' + err.replace('\n', ' ')[:150])
            if new_sec == cur_sec: raise ValueError('empty-change')
            if 'def verdict(' not in new_sec: raise ValueError('verdict-missing')
            lines = n_lines_changed(base_sec, new_sec); rec['lines_vs_base'] = lines
            Rn = run_eval(full(new_sec), 'dev,val', lines, work)
            d, v, c, cv = Rn['dev'], Rn['val'], Rc['dev'], Rc['val']
            rec.update(dev=dict(kept=d['planets_kept'], fp=d['fp_passed'], fa=d['fa_passed'], J=round(d['J'], 5)), val=dict(kept=v['planets_kept'], fp=v['fp_passed'], fa=v['fa_passed'], J_raw=round(v['J_raw'], 5)),
                       dJ_dev=d['J'] - c['J'], dJ_val=v['J_raw'] - cv['J_raw'])
            lost_val = len(set(cv['kept_idx']['CONFIRMED']) - set(v['kept_idx']['CONFIRMED'])); fp_gain = cv['fp_passed'] - v['fp_passed']
            why_no = None
            if not d['J'] > c['J'] + 1e-12: why_no = 'dev-J-not-better'
            elif v['J_raw'] < cv['J_raw'] - 1e-12: why_no = 'val-worse'
            elif lost_val > 0 and fp_gain < lost_val: why_no = f'val-planet-lost({lost_val})-fp-gain({fp_gain})'
            elif d['fa_passed'] + v['fa_passed'] > c['fa_passed'] + cv['fa_passed'] + 1: why_no = 'false-alarms-up'
            if not why_no and C['TEST_CMD'] == '1' and not a.no_tests:
                tb = run_tests(repo, head + new_sec + tail, base_text)
                if tb: why_no = 'tests-failed: ' + tb[0]
            if why_no: rec['status'] = 'rejected:' + why_no
            else:
                rec['status'] = 'ACCEPTED'; cur_sec, Rc, lines_cur = new_sec, Rn, lines
                open(acc, 'w').write(cur_sec); open(f'{L}/accepted_vet_periodic.py', 'w').write(head + cur_sec + tail)
        except llm.LLMError as e:
            rec['status'] = 'llm-error: ' + str(e)[:200]
        except (ValueError, RuntimeError, StopIteration) as e:
            rec['status'] = 'rejected:' + (str(e)[:200] or type(e).__name__)
            if isinstance(e, StopIteration): break
        attempts.append(rec); stats[rec['status'].split(':')[0].split(' ')[0]] += 1
        open(af, 'a').write(json.dumps(rec) + '\n'); write_summary(L, R0, Rc, attempts, spend, today, lines_cur, stats); print(f"#{n} {rec['status']} {rec.get('provider', '')} dJdev={rec.get('dJ_dev', float('nan')):+.4f}")
        if rec['status'].startswith('llm-error'):
            time.sleep(60 if 'cap' not in rec['status'] else 0)
            if 'cap' in rec['status'] or sum(x['status'].startswith('llm-error') for x in attempts[-4:]) == 4: print('stopping: LLM unavailable / cap'); break
    json.dump(dict(accepted=sum(x['status'] == 'ACCEPTED' for x in attempts), attempts=len(attempts), lines_vs_base=lines_cur, today=today, paid_today=spent()), open(f'{L}/state.json', 'w'), indent=1)
    write_summary(L, R0, Rc, attempts, spend, today, lines_cur, stats)

def write_summary(L, R0, Rc, attempts, spend, today, lines, stats):
    acc = [x for x in attempts if x['status'] == 'ACCEPTED']
    def row(nm, R): return f"| {nm} | {R['dev']['planets_kept']}/{R['dev']['n_conf']} | {R['dev']['fp_passed']}/{R['dev']['n_fp']} | {R['dev']['fa_passed']}/{R['dev']['n_inv']} | {R['dev']['J']:.4f} | {R['val']['planets_kept']}/{R['val']['n_conf']} | {R['val']['fp_passed']}/{R['val']['n_fp']} | {R['val']['fa_passed']}/{R['val']['n_inv']} | {R['val']['J_raw']:.4f} |"
    s = ['# autovet summary', '', f'updated {time.strftime("%Y-%m-%d %H:%M:%SZ", time.gmtime())}; attempts {len(attempts)}, accepted {len(acc)}, lines changed vs v2.6.1: {lines}; paid OpenRouter spend today ({today}): ${spend.get(today, {}).get("paid_usd", 0):.4f}',
         '', '| version | dev kept | dev FP pass | dev FA | dev J | val kept | val FP pass | val FA | val J (no penalty) |', '|---|---|---|---|---|---|---|---|---|', row('v2.6.1 baseline', R0), row('best so far', Rc), '',
         f"Injection completeness (stored, not re-scored): dev {Rc['dev']['inj_completeness']:.3f}, val {Rc['val']['inj_completeness']:.3f}", '',
         'This run: ' + ', '.join(f'{k}={v}' for k, v in stats.items()), '', '## Accepted changes', '']
    for x in acc: s.append(f"- #{x['n']} ({x['model']}): {x.get('rationale', '')} | dev J {x['dev']['J']} val J {x['val']['J_raw']} | diffs/{x['n']:04d}.diff")
    s += ['', '## Last 15 attempts', ''] + [f"- #{x['n']} {x['status']} ({x.get('provider', '-')})" for x in attempts[-15:]]
    open(f'{L}/summary.md', 'w').write('\n'.join(s) + '\n')

if __name__ == '__main__':
    main()
