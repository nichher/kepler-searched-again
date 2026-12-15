#!/usr/bin/env python3
"""Triage vetting plots with a cheap or free vision model on OpenRouter.

Usage: python3 llm/vision_triage.py PNG_DIR OUT.csv [--model ID] [--max N]
Each PNG is one candidate event plot from tools/analysis/vet_events.py (PDCSAP blue, SAP grey,
quality flags red x, the event window shaded). The model answers with one JSON object per plot:
  {"verdict": "transit-like|step|variability|outlier|gap-edge|unclear", "confidence": 0-1, "why": "..."}
Model choice: --model, else the free model with image input and the longest context, else the
cheapest image model. The key comes from OPENROUTER_API_KEY and is never printed.
"""
import argparse, base64, csv, glob, json, os, sys, time, urllib.request

API = 'https://openrouter.ai/api/v1'
PROMPT = """You are vetting a Kepler light-curve plot for a possible single planetary transit.
Left panel: +-3 days around the event; right panel: close-up. Blue = PDCSAP flux, grey = SAP flux
(offset below), red x = cadences with quality flags, orange band = the candidate event window.
A transit-like event is a flat-bottomed or U-shaped dip inside the band, with a flat baseline on BOTH
sides, also visible in SAP, not made of one or two points, not a permanent level change, and not one of
many similar wiggles. Classify as exactly one of:
transit-like, step (level change or discontinuity), variability (stellar wiggles of similar size),
outlier (one or two low points), gap-edge (dip at the edge of missing data), unclear.
Reply with ONLY a JSON object: {"verdict": "...", "confidence": 0.0-1.0, "why": "<= 25 words"}"""


def get(url, key=None, body=None):
    h = {'Content-Type': 'application/json', 'X-Title': 'kepler-tps-rewrite'}
    if key:
        h['Authorization'] = 'Bearer ' + key
    req = urllib.request.Request(url, data=json.dumps(body).encode() if body else None, headers=h)
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.load(r)


def pick_model():
    data = get(API + '/models')['data']
    img = [m for m in data if 'image' in (m.get('architecture', {}).get('input_modalities') or [])]
    free = [m for m in img if m['id'].endswith(':free')]
    if free:
        return sorted(free, key=lambda m: -(m.get('context_length') or 0))[0]['id']
    price = lambda m: float(m['pricing'].get('prompt', 1)) + float(m['pricing'].get('completion', 1))
    return sorted(img, key=price)[0]['id']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('pngdir'); ap.add_argument('out')
    ap.add_argument('--model'); ap.add_argument('--max', type=int, default=1000)
    a = ap.parse_args()
    key = os.environ['OPENROUTER_API_KEY']
    model = a.model or pick_model()
    print('model:', model)
    rows, cost = [], 0.0
    for p in sorted(glob.glob(os.path.join(a.pngdir, '*.png')))[:a.max]:
        b64 = base64.b64encode(open(p, 'rb').read()).decode()
        body = {'model': model, 'max_tokens': 2500, 'usage': {'include': True},
                'messages': [{'role': 'user', 'content': [
                    {'type': 'text', 'text': PROMPT},
                    {'type': 'image_url', 'image_url': {'url': 'data:image/png;base64,' + b64}}]}]}
        ans = {}
        for attempt in range(3):
            try:
                r = get(API + '/chat/completions', key, body)
                txt = r['choices'][0]['message']['content'] or ''
                cost += float((r.get('usage') or {}).get('cost') or 0)
                ans = json.loads(txt[txt.find('{'):txt.rfind('}') + 1])
                break
            except Exception as e:
                ans = {'verdict': 'error', 'why': str(e)[:120]}
                time.sleep(10 * (attempt + 1))
        rows.append(dict(plot=os.path.basename(p), model=model, **{k: ans.get(k) for k in ('verdict', 'confidence', 'why')}))
        print(rows[-1]['plot'], rows[-1]['verdict'], rows[-1]['confidence'], rows[-1]['why'], flush=True)
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['plot', 'model', 'verdict', 'confidence', 'why'])
        w.writeheader(); w.writerows(rows)
    print(f'{len(rows)} plots, cost ${cost:.4f}')


if __name__ == '__main__':
    sys.exit(main())
