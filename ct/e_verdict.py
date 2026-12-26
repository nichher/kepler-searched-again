"""E: from sums per cell of all blocks to the verdicts (rules: DEVIATIONS_CDE.md, part 2). Every flag is a plain bool."""
import numpy as np
import de_lib as L
ALL = L.NAMES + L.CP; ix = ALL.index; NB = [lo for lo, _ in L.BINS]

def pool(Bs, S='S', N='N', i=None):
    g = lambda b, k: b[k] if i is None else b[k][i]
    return L.pooled(np.concatenate([g(b, S) for b in Bs], 1).astype(float), np.concatenate([g(b, N) for b in Bs], 1).astype(float))

def excess(d, n):
    """share of the own ink: at the next sheet's back, there minus free air, there minus as far behind; gap bins weighted by their number of ink rays"""
    o = {}; raw, air, back, w1, w2, w3 = [], [], [], [], [], []
    for j, lo in enumerate(NB):
        v = {a: d[ix(f'{a}_{lo}')] for a in ('own', 'next', 'back', 'air_own', 'air')}; r = v['next'] / v['own']; o[lo] = dict(next=r, air=v['air'] / v['air_own'], behind=v['back'] / v['own'], rays=float(n[ix(f'next_{lo}')]))
        if np.isfinite(r): raw.append(r); w1.append(n[ix(f'next_{lo}')])
        if np.isfinite(r - o[lo]['behind']) and lo < 70: back.append(r - o[lo]['behind']); w3.append(n[ix(f'next_{lo}')])   # further behind lies the previous sheet's own writing
        if np.isfinite(r - o[lo]['air']): air.append(r - o[lo]['air']); w2.append(n[ix(f'next_{lo}')])
    m = lambda x, w: float(np.average(x, weights=w)) if len(x) and np.isfinite(x).all() and sum(w) > 0 else np.nan
    return dict(next=m(raw, w1), over_air=m(air, w2), over_behind=m(back, w3)), o

def table(C, H, nb=500):
    f = lambda v: float(v) if np.isfinite(v) else None; d, e, k = pool(C); n = sum(c['N'][0].sum(0) for c in C); X, bins = excess(d, n); rng = np.random.default_rng(3); B = []
    for _ in range(nb if len(C) > 2 else 0):   # whole blocks drawn again: neighbouring rays and shared lines stay together
        q = [C[i] for i in rng.integers(0, len(C), len(C))]; B.append(list(excess(pool(q)[0], sum(c['N'][0].sum(0) for c in q))[0].values()))
    sd = dict(zip(X, np.nanstd(np.array(B), 0) if B else [np.nan] * 3)); null = {}
    for kind in ('any', 'along', 'height'):
        m = min(len(h['S_' + kind]) for h in H); D = np.array([pool(H, 'S_' + kind, 'N_' + kind, i)[0] for i in range(m)]); Z = D.copy()
        for c in L.CP[:-1]:   # a moved pattern has no ink of its own on the face: its numbers are shares of the TRUE own ink
            if c.startswith(('own', 'air_own')): Z[:, ix(c)] = d[ix(c)]
        null[kind] = dict(D=D, X=np.array([list(excess(z, n)[0].values()) for z in Z]))
    p = lambda x, v: float((1 + (np.abs(v[np.isfinite(v)]) >= abs(x)).sum()) / (1 + np.isfinite(v).sum())) if np.isfinite(x) else None
    T = {c: dict(ink_minus_bare=f(d[i]), error=f(e[i]), cells=int(k[i]), p=p(d[i], null['any']['D'][:, i]), p_along=p(d[i], null['along']['D'][:, i]), p_height=p(d[i], null['height']['D'][:, i]), mean_along=f(np.nanmean(null['along']['D'][:, i])), mean_height=f(np.nanmean(null['height']['D'][:, i]))) for i, c in enumerate(ALL)}
    o = dict(blocks=len(C), table=T, second_bump_share_frozen=[f(d[ix('ink_next')] / d[ix('ink_own')]), f(e[ix('ink_next')] / d[ix('ink_own')])]); names = list(X); S = {}
    for j, a in enumerate(names): S[a] = dict(share=f(X[a]), error=f(sd[a]), p_along=p(X[a], null['along']['X'][:, j]), p_height=p(X[a], null['height']['X'][:, j]), when_moved_along=f(np.nanmean(null['along']['X'][:, j])), when_moved_in_height=f(np.nanmean(null['height']['X'][:, j])))
    o['copy'] = dict(shares=S, by_gap_um={str(a): {q: f(v) for q, v in b.items()} for a, b in bins.items()}); M = sum(c['A'] for c in C); V = sum(c['V'] for c in C); o['maps'] = {q: L.map_numbers(M[i], V) for i, q in enumerate(('own_on_own', 'next_back_on_own', 'next_face_on_own'))}
    # ---- verdict on a copy
    big = lambda a: bool(np.isfinite(X[a]) and np.isfinite(sd[a]) and X[a] >= .01 and X[a] >= 4 * sd[a]); fine = lambda a: bool(np.isfinite(sd[a]) and 3 * sd[a] <= .01); a, b = big('over_air'), big('over_behind'); al = S['over_air']; own, nx = o['maps']['own_on_own'], o['maps']['next_back_on_own']
    lines = bool(al['share'] and al['when_moved_along'] is not None and al['when_moved_along'] >= .5 * al['share']) or bool((al['p_along'] or 1) > .01); sharp = bool(own and nx and max(abs(v) for v in nx['peak_at_um']) <= 50 and nx['width_along_um'] <= 1.5 * own['width_along_um'] and nx['width_height_um'] <= 1.5 * own['width_height_um']); o['copy']['tests'] = dict(more_than_in_free_air=a, more_than_behind=b, survives_moves_along=not lines, sharp_and_in_place=sharp)
    if len(C) < 8: v = 'too few blocks'
    elif a and b: v = 'LINES: shared text lines, not transfer' if lines else 'TRANSFER' if sharp else 'NOT EXPLAINED: an excess that is not in place or not sharp'
    elif big('next') and all(fine(q) or not np.isfinite(X[q]) or X[q] < .01 for q in ('over_air', 'over_behind')) and (np.isfinite(X['over_air']) or np.isfinite(X['over_behind'])) and not (a or b): v = 'BLUR: the tail of the own ink, no copy' + ('' if fine('over_air') and fine('over_behind') else ' (limit of a copy above 1%, see errors)')
    else: v = 'NOT DECIDED'
    o['copy']['verdict'] = v
    # ---- verdict on a dent (frozen numbers, two more false maps)
    t, et = d[ix('T')], e[ix('T')]; q = T['T']; dent = bool(abs(t) >= .5 and abs(t) >= 4 * et and all((q[w] or 1) <= .01 for w in ('p', 'p_along', 'p_height'))); s = T['slab_behind']; ctl = bool(s['error'] and abs(s['ink_minus_bare']) >= 4 * s['error'] and s['p'] <= .01); o['dent'] = dict(T=f(t), error=f(et), verdict='too few blocks' if len(C) < 8 else 'VOID: the sheet behind moves too' if dent and ctl else 'DENT' if dent else 'no dent' if 3 * et <= .5 else 'NOT DECIDED: a dent under %.1f um would not be seen' % (4 * et)); o['verdict'] = f"copy: {v}; dent: {o['dent']['verdict']}"
    A, a2, _ = L.pooled(np.concatenate([c['SQ'] for c in C], 1).astype(float), np.concatenate([c['NQ'] for c in C], 1).astype(float)); z = len(L.ZF); o['profile'] = dict(from_own_face_um=L.ZF.tolist(), scan=[A[:z], a2[:z]], ink=[A[z:2 * z], a2[z:2 * z]], from_next_sheet_um=(np.arange(-4, 13) * 4.8).tolist(), scan_next=[A[2 * z:2 * z + 17], a2[2 * z:2 * z + 17]], ink_next=[A[2 * z + 17:], a2[2 * z + 17:]])
    return o
