"""Collects all result files, applies the frozen kill numbers, draws the average profiles."""
import sys, json, glob, os
import numpy as np
D, O = sys.argv[1:3]; ld = lambda p: {os.path.basename(f)[2:-5]: json.load(open(f)) for f in sorted(glob.glob(f'{D}/{p}'))}
A = {k: v for k, v in ld('A_*.json').items() if k != 'transfer'}; B = ld('B_*.json'); tr = ld('A_transfer.json').get('transfer', {})
ok = lambda s: isinstance(s, dict) and s.get('raw')
print('TEST A  (raw profile; coarse = 9 um)\nsegment    scan    blocks max|t|  depth  D/sigma  p(false maps)  4SE/sigma there')
for k, r in A.items():
    for s in ('fine', 'mid', 'coarse'):
        q = r.get(s)
        if not ok(q): print(f'{k:10s} {s:7s}', (q or {}).get('skip', 'no result')) if q or s == 'coarse' else None; continue
        for v in ('raw', 'centred'):
            a = q.get(v)
            if a: print(f"{k:10s} {s:7s} {a['blocks']:5d} {a['max_abs_t']:6.2f} {a['z_peak_um']:6.0f} {a['effect_over_sigma']:+8.3f}  {a.get('null', {}).get('p', float('nan')):8.4f}  {a['limit_4SE_over_sigma'][a['z_peak']]:8.3f}  {v}")
print('\nAUC, held-out ink core against bare ring [95% range]; null = 95% point of false maps')
for k, r in A.items():
    for s in ('fine', 'mid', 'coarse'):
        q = r.get(s) or {}
        if 'auc' in q: print(k, s, ' '.join(f"{n}={a['auc']:.3f}[{a['ci'][0]:.3f},{a['ci'][1]:.3f}]" for n, a in q['auc'].items()), '| null95', {m: a['q95'] for m, a in q.get('auc_null', {}).items()}); print('     differences', {n: (a['d'], a['ci']) for n, a in q['auc_diff'].items()}); print('     all supervised pixels', {n: a['auc_all_supervised'] for n, a in q['auc'].items()})
print('\nTransfer (trained on the other scrolls)'); [print(k, v) for k, v in tr.items()]
P = A.get('P500', {})
if ok(P.get('coarse')):
    c = P['coarse']; f = P.get('fine', {}); a = c['raw']; al = lambda q: q['max_abs_t'] >= 4 and q['null']['p'] <= .01; z = a['z_peak']; pm = (c['depth'] - 1) / 2; sg = np.sign(a['D'][z]); n = rep = same = 0
    for k, r in A.items():
        q = r.get('coarse')
        if k == 'P500' or not ok(q): continue
        i = int(np.clip(round((q['depth'] - 1) / 2 + (z - pm) * c['z_um'] / q['z_um']), 0, q['depth'] - 1)); n += 1; e = np.sign(q['raw']['D'][i]) == sg; same += e; rep += bool(q['raw']['null']['p'] <= .01 and e)
    print('\nVERDICT A  positive control (2.215 um):', 'alive' if ok(f) and al(f['raw']) else 'NOT alive -> claim nothing', '| 9.362 um profile:', 'ALIVE' if al(a) else 'DEAD', f'| replicate {rep} of {n} (same sign {same})')
    s9, s4 = c['auc']['SHAPE']['auc'], P.get('mid', {}).get('auc', {}).get('SHAPE', {}).get('auc', float('nan')); print(f"SHAPE AUC 9.362 um {s9:.3f}, 4.317 um {s4:.3f}:", 'alive' if s9 >= .6 else 'lost by the coarse scan' if s4 >= .6 else 'DEAD', '; beats its null:', s9 > c['auc_null']['SHAPE']['q95'])
    sc = {}
    for k, v in tr.items(): sc.setdefault(A.get(k, {}).get('sample', k), []).append(v['FULL'][0])
    print('Transfer FULL, mean per left-out scroll', {k: round(float(np.mean(v)), 3) for k, v in sc.items()}, 'scrolls above 0.60:', sum(np.mean(v) > .6 for v in sc.values()))
print('\nTEST B\nstrength  sigma_H  H       RM sd   recognised (frozen / strict)  sigma_L2  ROWS sigma  windows  checks')
for st in ('clean', '2', '1', '0.5', '0.3'):
    r = B.get(st)
    if not r or 'text' not in r: print(st, 'no result'); continue
    for w in ('text', 'all'):
        t = r.get(w)
        if t: print(f"{st:8s} {t['sigma_H']:7.2f} {t['H']:7.4f} {t['RM_sd']:7.4f}  {t['n_recognised']} / {len(t['recognised_strict'])} {''.join(t['recognised_strict'])}  {t['sigma_L2']:6.2f}  {r['ROWS_rival']['sigma']:8.1f}  {r['windows'][w]} {r.get('checks')} {w}")
    q = B.get(st + '_soft')
    if q: print(f"   soft   sigma_H {q['sigma_H']}  H {q['H']:.4f}  recognised {len(q['recognised'])} / {len(q['recognised_strict'])}  sigma_L2 {q['sigma_L2']}  scrambled H {[round(a['H'], 4) for a in q['SCR']]}")
h = B.get('0.5', {}).get('text')
if h: print('VERDICT B  s = 0.5, hard method:', 'PASS' if h['n_recognised'] >= 5 and len(h['recognised_strict']) >= 5 and h['sigma_H'] >= 3 else 'KILLED')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
K = [k for k in A if ok(A[k].get('coarse'))]
if K:
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for s, c, l in (('fine', '#0072B2', '2.215 um (labels come from here)'), ('mid', '#E69F00', '4.317 um'), ('coarse', '#D55E00', '9.362 um')):
        q = P.get(s)
        if ok(q): a = q['raw']; x = (np.arange(q['depth']) - (q['depth'] - 1) / 2) * q['z_um']; g = np.array(a['sigma_bare']); y, e = np.array(a['D']) / g, np.array(a['SE']) / g; ax[0].plot(x, y, color=c, label=l); ax[0].fill_between(x, y - e, y + e, color=c, alpha=.25, lw=0)
    ax[0].set_title('PHerc0500P2, band = 1 standard error'); ax[0].legend(frameon=False)
    for k in K: q = A[k]['coarse']; a = q['raw']; x = (np.arange(q['depth']) - (q['depth'] - 1) / 2) * q['z_um']; ax[1].plot(x, np.array(a['D']) / np.array(a['sigma_bare']), lw=2.5 if k == 'P500' else 1, color='#D55E00' if k == 'P500' else {'P009': '#009E73', 'P814': '#0072B2'}.get(k, '#CC79A7' if k.startswith('P139') else '#56B4E9'), label={'P500': 'PHerc0500P2', 'P009': 'PHerc0009B', 'P814': 'PHerc0814', 'P139w030': 'PHerc0139', 'P841a': 'PHerc0841'}.get(k))
    ax[1].set_title('All segments at about 9 um'); ax[1].legend(frameon=False)
    for a in ax: a.axhline(0, color='0.6', lw=.8); a.set_xlabel('depth from the traced sheet (um)')
    ax[0].set_ylabel('(ink - bare) / papyrus spread'); fig.tight_layout(); fig.savefig(f'{O}/A_profiles.png', dpi=130)
