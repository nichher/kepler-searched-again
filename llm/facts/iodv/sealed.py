"""THE SEALED RUN of v2 (v2_plan.md, v2_freeze.md). One run; refuses to run twice. Frozen method on ALL nights (extract2, NITER template
iterations with leave-one-night-out, chunk offsets and weights from all nights), scored on the SEALED (even-numbered) nights only.
Score: d = our night velocity - published (mean over the co-added frames), mean of the scored nights removed per star; rms per star,
pooled over the four stars, and pooled over the three steady stars. The v1 numbers of the same nights come from out/gate2_*.txt."""
import sys, os, json, time; import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np
from iodc import v2, harness as H, combine, orbit
v2.X2 = True; OUT = H.ROOT + '/out/v2_sealed.json'
if os.path.exists(OUT): sys.exit('the sealed run has been made; not repeating')
G = {}; pool = {'v2': [], 'v1': [], 'star': []}; rows = []
for st in v2.STARS:
    Oall = H.observations(st, extra=v2.EXTRA[st]); O, s = v2.nights(st, 'all'); tem = H.template(st)
    L, R1 = v2.cached(f'chain{v2.NITER}_{st}_all', lambda: v2.chain_obs(O, tem, keep_first=True))
    ok = np.array([np.isfinite(r['vel']).sum() >= 300 for r in L])          # night rule of gate 2: at least 300 chunks with a velocity
    V = np.array([r['vel'] - r['dv'] for r in L]); V[~ok] = np.nan; dv = np.array([r['dv'] for r in L]); rv, err, off, sig, Wt = combine.chunk_series(V[ok], None)
    jd = np.array([o.jd for o in O])[ok]; bc, bjd = combine.bary(jd, rv + dv[ok], tem.voff, combine.load_stars()[st]); tr = np.array([o.truth for o in O])[ok]; idx = s[ok]
    sealed = idx % 2 == 1; d = bc - tr; g1 = np.loadtxt(H.ROOT + f'/out/gate2_{st}.txt'); d1 = (g1[:, 1] - g1[:, 3])[idx]     # v1: same nights
    def rms(x, m):
        m = m & np.isfinite(x); return float(np.std(x[m])), int(m.sum()), x[m] - np.mean(x[m])
    both = np.isfinite(d) & np.isfinite(d1); r2, n2, z2 = rms(d, sealed & both); r1, n1, z1 = rms(d1, sealed & both); t2, nt, _ = rms(d, ~sealed & both); t1, _, _ = rms(d1, ~sealed & both)
    hs = v2.halfsplit(V[ok]); G[st] = dict(nights_total=len(Oall), nights_extracted=len(O), nights_fitted=int(ok.sum()), sealed_scored=n2, sealed_rms_v2=r2, sealed_rms_v1=r1,
                 tuning_scored=nt, tuning_rms_v2=t2, tuning_rms_v1=t1, halfsplit=hs, formal=float(np.median(err)), sealed_nights_missing=[Oall[k].night for k in range(1, len(Oall), 2) if k not in set(idx[np.isfinite(d)])])
    pool['v2'].append(z2); pool['v1'].append(z1); pool['star'] += [st] * n2
    for k in range(len(bc)): rows.append(f"{st} {Oall[idx[k]].night} {'sealed' if sealed[k] else 'tuning'} {bjd[k]:.5f} {bc[k]:.3f} {err[k]:.3f} {tr[k]:.3f} {d1[k] - np.nanmean(d1):.2f}")
    if st == '75732':      # the known planets: amplitudes at the published periods from our velocities and from the published ones (same nights)
        m = np.isfinite(tr); one = np.ones(m.sum()); G[st].update(K_ours=orbit.kfit_multi(bjd[m], bc[m], one), K_published=orbit.kfit_multi(bjd[m], tr[m], one), K_ours_all_nights=orbit.kfit_multi(bjd, bc, np.ones(len(bc))))
        x = tr[m] - tr[m].mean(); y = bc[m] - bc[m].mean(); sl = float(x @ y / (x @ x)); G[st].update(slope_ours_vs_published=sl, slope_err=float(np.std(y - sl * x) / np.sqrt(x @ x)))
    print(st, json.dumps(G[st]), flush=True)
a2, a1 = np.concatenate(pool['v2']), np.concatenate(pool['v1']); stn = np.array(pool['star']); q = stn != '75732'; rng = np.random.default_rng(1); i = rng.integers(0, len(a2), (4000, len(a2)))
P = lambda x: float(np.sqrt(np.mean(x ** 2)))
G['pooled'] = dict(n=len(a2), v2=P(a2), v1=P(a1), v2_ci68=[float(v) for v in np.percentile(np.sqrt(np.mean(a2[i] ** 2, 1)), [16, 84])], steady3_n=int(q.sum()), steady3_v2=P(a2[q]), steady3_v1=P(a1[q]),
                   frac_bootstrap_v2_better=float(np.mean((a2[i] ** 2).sum(1) < (a1[i] ** 2).sum(1))))
G['when'] = time.strftime('%FT%TZ', time.gmtime()); G['niter'] = v2.NITER
print('pooled', json.dumps(G['pooled'])); json.dump(G, open(OUT, 'w'), indent=1)
open(H.ROOT + '/out/v2_sealed_nights.txt', 'w').write('# star night set BJD_TDB rv_v2 err published d_v1(mean removed over all nights)\n' + '\n'.join(rows) + '\n')
