"""Checked HTTP range reads (MAI-2 job 19 finding 3: the old reader trusted every response).

get_range(url, lo, hi) returns exactly bytes [lo, hi] (inclusive) or raises RangeError. Each response must be
  - status 206 (Partial Content), or 200 only when the server sent the whole object and the request covered it;
  - carry a Content-Range header whose start/end/total agree with the request (suffix ranges: end = total-1);
  - deliver exactly the advertised number of bytes.
Transient network errors and short reads are retried with backoff; a response that is well-formed but
inconsistent (wrong range, wrong total size between calls) is an error, not retried silently.
"""
import re
import time
import urllib.error
import urllib.request

_CR = re.compile(r'bytes (\d+)-(\d+)/(\d+|\*)')


class RangeError(IOError):
    pass


def parse_content_range(h):
    m = _CR.fullmatch((h or '').strip())
    if not m:
        raise RangeError(f'bad Content-Range: {h!r}')
    tot = None if m.group(3) == '*' else int(m.group(3))
    return int(m.group(1)), int(m.group(2)), tot


def check_response(status, headers, body, lo, hi, suffix=None, size=None):
    """Validate one range response. lo/hi: requested inclusive range (ignored for suffix requests).
    suffix: N for a 'bytes=-N' request. size: expected total object size if known. Returns (start, end, total)."""
    if status == 200:
        # whole object; acceptable only if it covers the request and the length is consistent
        n = len(body)
        cl = headers.get('Content-Length')
        if cl is not None and int(cl) != n:
            raise RangeError(f'short body: {n} of Content-Length {cl}')
        if size is not None and n != size:
            raise RangeError(f'object size changed: {n} vs {size}')
        if suffix is not None:
            return max(0, n - suffix), n - 1, n
        if hi >= n:
            raise RangeError(f'range {lo}-{hi} beyond object of {n} bytes')
        return 0, n - 1, n
    if status != 206:
        raise RangeError(f'HTTP status {status} for a range request')
    a, b, tot = parse_content_range(headers.get('Content-Range'))
    if tot is None:
        raise RangeError('Content-Range without total size')
    if size is not None and tot != size:
        raise RangeError(f'object size changed: {tot} vs {size}')
    if suffix is not None:
        if b != tot - 1 or a != max(0, tot - suffix):
            raise RangeError(f'suffix range mismatch: got {a}-{b}/{tot} for -{suffix}')
    else:
        if a != lo or b != min(hi, tot - 1):
            raise RangeError(f'range mismatch: asked {lo}-{hi}, got {a}-{b}/{tot}')
    if len(body) != b - a + 1:
        raise RangeError(f'short body: {len(body)} of {b - a + 1}')
    return a, b, tot


def _fetch(url, rng, timeout):
    req = urllib.request.Request(url, headers={'Range': rng})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.status, r.headers, r.read()


def get_range(url, lo=None, hi=None, suffix=None, size=None, retries=4, timeout=120, stats=None):
    """Return (bytes, total_size). Either lo/hi (inclusive) or suffix (last N bytes)."""
    rng = f'bytes=-{suffix}' if suffix is not None else f'bytes={lo}-{hi}'
    err = None
    for a in range(retries):
        try:
            st, h, body = _fetch(url, rng, timeout)
            s0, s1, tot = check_response(st, h, body, lo, hi, suffix=suffix, size=size)
            if stats is not None:
                stats['nreq'] = stats.get('nreq', 0) + 1
                stats['bytes'] = stats.get('bytes', 0) + len(body)
            if st == 200:  # whole object came back: slice what was asked
                body = body[s0:] if suffix is not None else body[lo:min(hi, tot - 1) + 1]
            return body, tot
        except urllib.error.HTTPError as e:
            if e.code < 500:
                raise RangeError(f'HTTP status {e.code} for {rng}') from e
            err = e
        except RangeError as e:
            err = e
            if 'mismatch' in str(e) or 'size changed' in str(e) or 'status' in str(e):
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
            err = e
        time.sleep(1 + 2 * a)
    raise err
