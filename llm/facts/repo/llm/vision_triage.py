#!/usr/bin/env python3
"""Triage vetting plots with cheap or free vision models on OpenRouter, and score them against labels.

Usage: python3 llm/vision_triage.py PNG_DIR OUT_PREFIX [--models LIST] [--labels CSV] [--max N]
                                    [--max-cost USD] [--votes K]
Each PNG is one candidate event plot from tools/analysis/vet_events.py (PDCSAP blue, SAP grey,
quality flags red x, the event window shaded). Each model answers with one JSON object per plot:
  {"verdict": "transit-like|step|variability|outlier|gap-edge|unclear", "confidence": 0-1, "why": "..."}

--models: comma-separated OpenRouter ids, or "auto:N" = the N free image models with the longest context
plus the 3 cheapest paid image models under $0.5 per million input tokens, or a mix ("auto:4,qwen/x").
Google Gemini directly (free tier, key in GEMINI_API_KEY): "gemini:<model>" (e.g. gemini:gemini-2.5-flash)
or "gemini:auto[:N]" = the N newest Flash models the key can use. Gemini calls are sequential, about 8 per
minute, and back off on 429 as the API's retryDelay says (free-tier rate limits).
--labels: CSV with plot,claude_label; when given, OUT_PREFIX_score.md ranks the models. The score that
matters is binary: transit-like vs everything else. A model is useful as a first pass only if it misses
no transit-like plot (recall 1.0) while rejecting as many others as possible.
--votes K: also report a majority vote of the K best-scoring models.
Outputs: OUT_PREFIX.csv (one row per plot and model) and, with labels, OUT_PREFIX_score.md.
Keys come from OPENROUTER_API_KEY / GEMINI_API_KEY (sent in a header, never in a URL) and are never printed. --max-cost stops paid calls past that spend.
"""
import argparse, base64, collections, csv, glob, json, os, re, sys, threading, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor

API = 'https://openrouter.ai/api/v1'
GEMINI = 'https://generativelanguage.googleapis.com/v1beta'
GEMINI_GAP_S = 7.5        # free tier: about 10 requests per minute per model; stay under it
VERDICTS = ['transit-like', 'step', 'variability', 'outlier', 'gap-edge', 'unclear']
PROMPT = """You are vetting a Kepler light-curve plot for a possible single planetary transit.
Left panel: +-3 days around the event; right panel: close-up. Blue = PDCSAP flux, grey = SAP flux
(offset below), red x = cadences with quality flags, orange band = the candidate event window.
A transit-like event is a flat-bottomed or U-shaped dip inside the band, with a flat baseline on BOTH
sides at the SAME level, also visible in SAP, made of many points, and not one of many similar wiggles.
Classify as exactly one of:
transit-like; step (the flux after the band stays at a different level than before it, or a jump);
variability (stellar wiggles or slow trends of similar size to the dip); outlier (one to three low
points); gap-edge (the dip touches the edge of missing data); unclear.
Look carefully before answering. Reply with ONLY a JSON object, no other text:
{"verdict": "...", "confidence": 0.0-1.0, "why": "<= 25 words"}"""


def get(url, key=None, body=None, timeout=90, gemini_key=None):
    h = {'Content-Type': 'application/json', 'X-Title': 'kepler-tps-rewrite'}
    if key:
        h['Authorization'] = 'Bearer ' + key
    if gemini_key:
        h['x-goog-api-key'] = gemini_key
    req = urllib.request.Request(url, data=json.dumps(body).encode() if body else None, headers=h)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


def image_models():
    data = get(API + '/models')['data']
    return [m for m in data if 'image' in (m.get('architecture', {}).get('input_modalities') or [])]


def gemini_models(n):
    """The n newest Flash models this key can call generateContent on (no TTS / image / live / audio)."""
    key = os.environ.get('GEMINI_API_KEY')
    if not key:
        print('gemini: no GEMINI_API_KEY, skipped', flush=True); return []
    names, tok = [], ''
    for _ in range(10):
        r = get(GEMINI + '/models?pageSize=200' + (f'&pageToken={tok}' if tok else ''), gemini_key=key)
        for m in r.get('models', []):
            nm = m['name'].split('/', 1)[-1]
            if 'generateContent' in (m.get('supportedGenerationMethods') or []) and 'flash' in nm \
                    and not re.search(r'tts|image|live|audio|embed|thinking-exp|native', nm):
                names.append(nm)
        tok = r.get('nextPageToken') or ''
        if not tok:
            break
    ver = lambda nm: [float(x) for x in re.findall(r'(\d+(?:\.\d+)?)', nm)[:1]] or [0.0]
    # newest version first; within a version the plain name before -lite / -preview / dated variants
    names.sort(key=lambda nm: (-ver(nm)[0], 'lite' in nm, 'preview' in nm or 'exp' in nm, len(nm)))
    print('gemini models available:', ' '.join(names), flush=True)
    return ['gemini:' + nm for nm in names[:n]]


def resolve(spec):
    out, models = [], None
    for s in spec.split(','):
        s = s.strip()
        if not s:
            continue
        if s.startswith('gemini:auto'):
            try:
                out += gemini_models(int(s.split(':')[2]) if s.count(':') == 2 else 2)
            except Exception as e:
                print('gemini: model list failed:', type(e).__name__, str(e)[:80], flush=True)
        elif s.startswith('or-gemini'):   # Gemini Flash image models through OpenRouter (cheapest first)
            n = int(s.split(':')[1]) if ':' in s else 2
            models = models or image_models()
            g = sorted([m for m in models if m['id'].startswith('google/gemini') and 'flash' in m['id']
                        and not m['id'].endswith((':free', ':batch')) and '-image' not in m['id']], key=lambda m: float(m['pricing'].get('prompt') or 1))
            print('openrouter gemini flash models:', ' '.join(m['id'] for m in g), flush=True)
            out += [m['id'] for m in g[:n]]
        elif s.startswith('auto'):
            n = int(s.split(':')[1]) if ':' in s else 3
            models = models or image_models()
            free = sorted([m for m in models if m['id'].endswith(':free')], key=lambda m: -(m.get('context_length') or 0))
            pin = lambda m: float(m['pricing'].get('prompt') or 1)
            paid = sorted([m for m in models if not m['id'].endswith(':free') and 0 < pin(m) < 0.5e-6
                           and float(m['pricing'].get('image') or 0) < 0.002], key=pin)
            out += [m['id'] for m in free[:n]] + [m['id'] for m in paid[:3]]
        else:
            out.append(s)
    return list(dict.fromkeys(out))


def parse(txt):
    txt = txt or ''
    ans = json.loads(txt[txt.find('{'):txt.rfind('}') + 1])
    v = str(ans.get('verdict', '')).strip().lower().replace(' ', '-').replace('_', '-')
    ans['verdict'] = v if v in VERDICTS else 'unclear'
    return ans


class Spend:
    def __init__(self, cap):
        self.cap, self.cost, self.lock = cap, 0.0, threading.Lock()

    def add(self, c):
        with self.lock:
            self.cost += c

    def over(self):
        return self.cost >= self.cap


BYOK = {}   # model -> replies OpenRouter served with the user's own provider key (usage.is_byok)
DEADLINE = [float('inf')]   # time.time() after which no new request starts (--minutes)


def is_free(model):
    return model.endswith(':free') or model.startswith('gemini:')


def retry_delay(e):
    """seconds from a Gemini 429 body (RetryInfo retryDelay "31s"), else None"""
    try:
        body = json.loads(e.read().decode())
        for d in body.get('error', {}).get('details', []):
            if 'retryDelay' in d:
                return float(str(d['retryDelay']).rstrip('s'))
    except Exception:
        pass
    return None


def ask_gemini(model, b64):
    key = os.environ.get('GEMINI_API_KEY')
    if not key:
        return {'verdict': 'error', 'why': 'no GEMINI_API_KEY'}
    body = {'contents': [{'parts': [{'text': PROMPT}, {'inline_data': {'mime_type': 'image/png', 'data': b64}}]}],
            'generationConfig': {'temperature': 0, 'maxOutputTokens': 8192, 'responseMimeType': 'application/json'}}
    last = ''
    for attempt in range(5):
        if time.time() > DEADLINE[0]:
            return {'verdict': 'skipped', 'why': 'time limit'}
        try:
            r = get(f"{GEMINI}/models/{model.split(':', 1)[1]}:generateContent", body=body, gemini_key=key)
            cand = (r.get('candidates') or [{}])[0]
            txt = ''.join(p.get('text', '') for p in (cand.get('content') or {}).get('parts', []) if not p.get('thought'))
            if not txt.strip():
                last = f"empty reply (finish {cand.get('finishReason')})"
                time.sleep(GEMINI_GAP_S); continue
            return parse(txt)
        except urllib.error.HTTPError as e:
            last = f'HTTP {e.code}'
            wait = retry_delay(e) if e.code == 429 else None
            time.sleep(min(70, (wait or 20 * (attempt + 1)) + 2) if e.code in (429, 503) else 5)
        except Exception as e:
            last = type(e).__name__ + ': ' + str(e)[:100]
            time.sleep(5 * (attempt + 1))
    return {'verdict': 'error', 'why': last[:120]}


def ask(model, png, key, spend):
    if model.startswith('gemini:'):
        if time.time() > DEADLINE[0]:
            return {'verdict': 'skipped', 'why': 'time limit'}
        return ask_gemini(model, base64.b64encode(open(png, 'rb').read()).decode())
    if not model.endswith(':free') and spend.over():
        return {'verdict': 'skipped', 'why': 'max-cost reached'}
    if time.time() > DEADLINE[0]:
        return {'verdict': 'skipped', 'why': 'time limit'}
    b64 = base64.b64encode(open(png, 'rb').read()).decode()
    body = {'model': model, 'max_tokens': 6000, 'temperature': 0, 'usage': {'include': True},
            'reasoning': {'effort': 'low', 'exclude': True},
            'messages': [{'role': 'user', 'content': [
                {'type': 'text', 'text': PROMPT},
                {'type': 'image_url', 'image_url': {'url': 'data:image/png;base64,' + b64}}]}]}
    last = ''
    for attempt in range(3):
        if time.time() > DEADLINE[0]:
            return {'verdict': 'skipped', 'why': 'time limit'}
        try:
            r = get(API + '/chat/completions', key, body)
            spend.add(float((r.get('usage') or {}).get('cost') or 0))
            if (r.get('usage') or {}).get('is_byok'):
                BYOK[model] = BYOK.get(model, 0) + 1
            ch = (r.get('choices') or [{}])[0]
            txt = (ch.get('message') or {}).get('content') or ''
            if not txt.strip():
                last = f"empty reply (finish {ch.get('finish_reason')})"
                time.sleep(3)
                continue
            return parse(txt)
        except urllib.error.HTTPError as e:
            last = f'HTTP {e.code}'
            time.sleep(15 * (attempt + 1) if e.code == 429 else 5)
        except Exception as e:
            last = str(e)[:120]
            time.sleep(5 * (attempt + 1))
    return {'verdict': 'error', 'why': last[:120]}


def run_model(model, pngs, key, spend):
    free = is_free(model)

    def one(p):
        if free:
            time.sleep(GEMINI_GAP_S if model.startswith('gemini:') else 3.5)  # free tiers: rate limits per minute
        ans = ask(model, p, key, spend)
        return dict(plot=os.path.basename(p), model=model, **{k: ans.get(k) for k in ('verdict', 'confidence', 'why')})

    with ThreadPoolExecutor(1 if free else 4) as ex:
        rows = list(ex.map(one, pngs))
    errs = collections.Counter(r['why'] for r in rows if r['verdict'] == 'error')
    print(f"{model}: {sum(r['verdict'] in VERDICTS for r in rows)}/{len(rows)} answered"
          + (f"; {BYOK[model]} served with your own provider key (BYOK)" if BYOK.get(model) else '')
          + (f'; errors {dict(errs)}' if errs else ''), flush=True)
    return rows


def metrics(v, labels):
    ans = sum(v.get(p) in VERDICTS for p in labels)
    acc = sum(v.get(p) == l for p, l in labels.items()) / len(labels)
    pos = [p for p, l in labels.items() if l == 'transit-like']
    neg = [p for p, l in labels.items() if l not in ('transit-like', 'unclear')]
    hit = [p for p in pos if v.get(p) in ('transit-like', 'unclear')]  # unclear goes to a person: not lost
    missed = ' '.join(p[:-4] for p in pos if p not in hit)
    spec = sum(v.get(p) in VERDICTS and v.get(p) not in ('transit-like', 'unclear') for p in neg) / max(1, len(neg))
    flagged = sum(v.get(p) not in VERDICTS or v.get(p) in ('transit-like', 'unclear') for p in labels)
    return dict(answered=ans, acc=acc, recall=f'{len(hit)}/{len(pos)}', rec=len(hit) / max(1, len(pos)),
                spec=spec, missed=missed, flagged=flagged)


def row(name, m):
    return (f"| {name} | {m['answered']} | {m['acc']:.2f} | {m['recall']} | {m['missed'] or '-'} "
            f"| {m['spec']:.2f} | {m['flagged']} |")


def score(rows, labels, votes):
    by = collections.defaultdict(dict)
    for r in rows:
        by[r['model']][r['plot']] = r['verdict']
    res = sorted(((m, metrics(v, labels)) for m, v in by.items()),
                 key=lambda t: (-t[1]['answered'], -t[1]['rec'], -t[1]['spec']))
    lines = ['| model | answered | 6-class accuracy | transit-like kept | missed | others rejected | sent to a person |',
             '|---|---|---|---|---|---|---|'] + [row(m, s) for m, s in res]
    best = [m for m, s in res if s['answered'] >= 0.9 * len(labels)][:votes]
    if votes and len(best) >= 2:
        vote = {}
        for p in labels:
            c = collections.Counter(by[m].get(p) for m in best if by[m].get(p) in VERDICTS)
            keep = c['transit-like'] + c['unclear']
            # a first pass must not lose real transits: any half-vote for transit-like or unclear keeps it
            vote[p] = 'transit-like' if keep * 2 >= sum(c.values()) and keep else (c.most_common(1)[0][0] if c else 'error')
        lines.append(row('vote of ' + ' + '.join(best), metrics(vote, labels)))
    return '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('pngdir'); ap.add_argument('out')
    ap.add_argument('--models', default='auto:3'); ap.add_argument('--model', help='same as --models')
    ap.add_argument('--labels'); ap.add_argument('--max', type=int, default=5000)
    ap.add_argument('--max-cost', type=float, default=1.0); ap.add_argument('--votes', type=int, default=3)
    ap.add_argument('--minutes', type=float, default=35, help='start no request after this many minutes')
    a = ap.parse_args()
    DEADLINE[0] = time.time() + 60 * a.minutes
    key = os.environ.get('OPENROUTER_API_KEY', '')
    models = resolve(a.model or a.models)
    print('models:', ' '.join(models), flush=True)
    pngs = sorted(glob.glob(os.path.join(a.pngdir, '*.png')))[:a.max]
    spend = Spend(a.max_cost)
    with ThreadPoolExecutor(max(1, len(models))) as ex:
        per = list(ex.map(lambda m: run_model(m, pngs, key, spend), models))
    rows = [r for rs in per for r in rs]
    out = a.out[:-4] if a.out.endswith('.csv') else a.out
    with open(out + '.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['plot', 'model', 'verdict', 'confidence', 'why'])
        w.writeheader(); w.writerows(rows)
    print(f'{len(pngs)} plots x {len(models)} models, cost ${spend.cost:.4f}')
    if a.labels:
        labels = {r['plot']: r['claude_label'] for r in csv.DictReader(open(a.labels)) if r.get('claude_label')}
        md = f'# Vision triage vs labels ({len(labels)} plots, cost ${spend.cost:.4f})\n\n' + score(rows, labels, a.votes)
        open(out + '_score.md', 'w').write(md)
        print(md)


if __name__ == '__main__':
    sys.exit(main())
