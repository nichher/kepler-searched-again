"""LLM clients for the autovet loop: Gemini free tier first (newest Flash the key can see), then DeepSeek Flash on
OpenRouter (newest id from the model list). Keys come from the environment and are never printed or logged. Every call
returns (text, info) with info = dict(provider, model, cost_usd, in_tokens, out_tokens); errors raise LLMError with a
short message (HTTP status / error status only)."""
import json, os, re, time, urllib.error, urllib.request

class LLMError(Exception):
    pass

def _http(url, body=None, headers=None, timeout=150):
    req = urllib.request.Request(url, data=None if body is None else json.dumps(body).encode(), headers=dict(headers or {}, **{'Content-Type': 'application/json'}))
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return json.loads(r.read())
    except urllib.error.HTTPError as e:
        try: msg = json.loads(e.read()).get('error', {})
        except Exception: msg = {}
        status = msg.get('status') or (msg.get('message', '') if isinstance(msg, dict) else '')
        raise LLMError(f'HTTP {e.code} {str(status)[:80]}')
    except Exception as e:
        raise LLMError(f'{type(e).__name__}')

def gemini_key():
    for k in ('GEMINI_API_KEY', 'GEMENI_API_KEY', 'GOOGLE_API_KEY'):
        if os.environ.get(k): return os.environ[k]
    return ''

def newest_gemini_flash(key):
    d = _http('https://generativelanguage.googleapis.com/v1beta/models?pageSize=200', headers={'x-goog-api-key': key}, timeout=60)
    best = None
    for m in d.get('models', []):
        mm = re.fullmatch(r'models/gemini-(\d+(?:\.\d+)*)-flash', m['name'])
        if mm and 'generateContent' in m.get('supportedGenerationMethods', []):
            v = tuple(int(x) for x in mm.group(1).split('.'))
            if best is None or v > best[0]: best = (v, m['name'][len('models/'):])
    if not best: raise LLMError('no gemini flash model listed')
    return best[1]

def call_gemini(prompt, model='auto', max_tokens=8000, temperature=0.5):
    key = gemini_key()
    if not key: raise LLMError('no gemini key')
    if model in ('', 'auto'): model = newest_gemini_flash(key)
    d = _http(f'https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent',
              {'contents': [{'parts': [{'text': prompt}]}], 'generationConfig': {'maxOutputTokens': max_tokens, 'temperature': temperature}},
              {'x-goog-api-key': key})
    parts = (((d.get('candidates') or [{}])[0].get('content') or {}).get('parts')) or []
    text = ''.join(p.get('text', '') for p in parts if not p.get('thought'))
    if not text: raise LLMError('gemini empty: ' + str((d.get('candidates') or [{}])[0].get('finishReason')))
    u = d.get('usageMetadata', {})
    return text, dict(provider='gemini', model=model, cost_usd=0.0, in_tokens=u.get('promptTokenCount'), out_tokens=u.get('candidatesTokenCount'))

def newest_deepseek_flash():
    d = _http('https://openrouter.ai/api/v1/models', timeout=60)
    best = None
    for m in d.get('data', []):
        mm = re.fullmatch(r'deepseek/deepseek-v(\d+(?:\.\d+)*)-flash(?:-(\d{4}))?', m['id'])
        if mm:
            v = (tuple(int(x) for x in mm.group(1).split('.')), mm.group(2) or '0000')
            if best is None or v > best[0]: best = (v, m['id'])
    return best[1] if best else 'deepseek/deepseek-v4.1-flash-1214'

def call_openrouter(prompt, model='auto', max_tokens=8000, temperature=0.5):
    key = os.environ.get('OPENROUTER_API_KEY', '')
    if not key: raise LLMError('no openrouter key')
    if model in ('', 'auto'): model = newest_deepseek_flash()
    d = _http('https://openrouter.ai/api/v1/chat/completions',
              {'model': model, 'messages': [{'role': 'user', 'content': prompt}], 'max_tokens': max_tokens, 'temperature': temperature, 'usage': {'include': True}},
              {'Authorization': f'Bearer {key}', 'X-Title': 'kepler-tps-rewrite autovet'})
    text = (((d.get('choices') or [{}])[0].get('message') or {}).get('content')) or ''
    u = d.get('usage', {})
    info = dict(provider='openrouter', model=d.get('model', model), cost_usd=float(u.get('cost') or 0.0), in_tokens=u.get('prompt_tokens'), out_tokens=u.get('completion_tokens'))
    if not text: raise LLMError('openrouter empty')
    return text, info

FREE_PREFER = ('z-ai/glm-5', 'nvidia/nemotron-3-ultra', 'google/gemma-4-31b', 'nvidia/nemotron-3.5-super', 'deepseek', 'qwen', 'google/gemma-4-26b')

def free_models():
    """OpenRouter ':free' models with >= 100k context, strongest first (FREE_PREFER order, then by context)"""
    d = _http('https://openrouter.ai/api/v1/models', timeout=60)
    ids = [m['id'] for m in d.get('data', []) if m['id'].endswith(':free') and not m['id'].startswith('~') and (m.get('context_length') or 0) >= 100000]
    out = []
    for p in FREE_PREFER:
        out += [i for i in ids if p in i and i not in out]
    return out + [i for i in ids if i not in out and 'toolcall' not in i and 'lfm' not in i]

class Proposer:
    """Order (Nick, 2026-12-18): Gemini free tier -> OpenRouter ':free' models (rotating on errors / rate limits) -> paid
    DeepSeek Flash only while today's paid spend < paid_cap (USD, UTC day). spent() returns today's paid spend."""
    def __init__(self, gemini_model='auto', or_model='auto', spent=lambda: 0.0, paid_cap=1.0, use_free=True):
        self.gm, self.om, self.spent, self.cap, self.use_free = gemini_model, or_model, spent, paid_cap, use_free
        self.down = {}      # provider/model -> time until which it is skipped
        self.free = None
    def _ok(self, k): return time.time() >= self.down.get(k, 0)
    def __call__(self, prompt):
        errs = []
        if self._ok('gemini') and gemini_key():
            try: return call_gemini(prompt, self.gm)
            except LLMError as e:
                errs.append(f'gemini: {e}'); self.down['gemini'] = time.time() + (900 if '429' in str(e) or 'RESOURCE' in str(e) else 120)
        if self.use_free and os.environ.get('OPENROUTER_API_KEY'):
            try:
                if self.free is None: self.free = free_models()
            except LLMError as e:
                errs.append(f'free list: {e}'); self.free = []
            for m in self.free:
                if not self._ok(m): continue
                try: return call_openrouter(prompt, m)
                except LLMError as e:
                    errs.append(f'{m}: {e}'); self.down[m] = time.time() + (600 if '429' in str(e) else 300)
        if self.spent() >= self.cap: raise LLMError('; '.join(errs + [f'paid cap ${self.cap}/day reached']))
        try: return call_openrouter(prompt, self.om)
        except LLMError as e: raise LLMError('; '.join(errs + [f'paid: {e}']))
