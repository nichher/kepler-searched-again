"""Kepler long-cadence FITS -> flat table for building a NASA tpsInputStruct (gate 3b).
Columns: cadence, startMJD, midMJD, endMJD, flux, sigma, targetGap, cadenceGap, quarter, quality.
Covers cadences start..end (DR25 TPS used 1105..72531, i.e. Q1-Q17).
Usage: export_tps.py FITSDIR OUT START END [KIC]   (with KIC, every file's KEPLERID must match)
KR_INVERT=1: invert the flux about its per-quarter median (false-alarm runs; self-lensing search); refused
together with KR_INJECT / KR_INJECT_RANDOM=1 (see below). KR_SCRAMBLE=1: season-preserving year scramble
(tools/season_scramble.py), the second DR25-style false-alarm run; refused with KR_INVERT or injection. Injection depth for a target MES: tools/inj_depth.py."""
import glob, os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inj_depth import (target_depth_ppm, search_valid, transit_shape, check_params, parse_range,  # noqa: E402
                       ANOMALY_BITS)
from astropy.io import fits


def clip_single(flux, cadgap, K):
    """KR_CLIP_SINGLE: cadences that deviate from their neighbourhood by more than K robust sigma while
    BOTH neighbours do not (> 2 sigma): one-cadence spikes and dips (cosmic rays, pointing jitter, some
    quality-flagged points) that NASA's outlier step lets through and that dominate the false single
    events. A real transit lasts >= 2 cadences (>= ~1 h); only sub-hour single-cadence transits would be
    lost. Returns the boolean mask of cadences to gap (flux itself is not changed)."""
    bad = np.zeros(flux.size, bool)
    ok = np.flatnonzero(np.isfinite(flux) & ~cadgap)
    x = flux[ok]
    if x.size > 20:
        from numpy.lib.stride_tricks import sliding_window_view as swv
        win = swv(np.pad(x, 4, mode='edge'), 9)
        med = np.median(np.delete(win, 4, axis=1), axis=1)   # 8 neighbours, centre excluded
        res = x - med                                          # residual from the local median
        # robust sigma of the residuals over a ~2-day running window (8 neighbours alone are too few)
        w = 97
        sg = 1.4826 * np.median(swv(np.pad(np.abs(res), w // 2, mode='edge'), w), axis=1)
        sg = np.where(sg > 0, sg, np.inf)
        dev = np.abs(res) / sg
        left = np.r_[np.inf, dev[:-1]]; right = np.r_[dev[1:], np.inf]
        bad[ok[(dev > K) & (left < 2) & (right < 2)]] = True
    return bad


d, out = sys.argv[1], sys.argv[2]
c_start, c_end = int(sys.argv[3]), int(sys.argv[4])
kic = int(sys.argv[5]) if len(sys.argv) > 5 else None
n = c_end - c_start + 1
mid = np.full(n, np.nan); flux = np.full(n, np.nan); sig = np.full(n, np.nan)
qtr = np.full(n, -1); qual = np.zeros(n, np.int64); present = np.zeros(n, bool)
for f in sorted(glob.glob(f'{d}/*_llc.fits')):
    h = fits.open(f); t = h[1].data; q = h[0].header['QUARTER']
    assert kic is None or int(h[0].header['KEPLERID']) == kic, f'{f}: KEPLERID {h[0].header["KEPLERID"]} is not {kic}'
    cad = t['CADENCENO'].astype(np.int64); k = cad - c_start; m = (k >= 0) & (k < n)
    k = k[m]
    assert not present[k].any() and not (qtr[k] >= 0).any(), f'{f}: cadences already filled by another file'
    tt = t['TIME'][m]; okt_ = np.isfinite(tt)
    mid[k[okt_]] = tt[okt_]; flux[k] = t['PDCSAP_FLUX'][m]; sig[k] = t['PDCSAP_FLUX_ERR'][m]
    qtr[k] = q; qual[k] = t['SAP_QUALITY'][m]; present[k[okt_]] = True   # no valid TIME -> cadence gap
idx = np.arange(n); okt = np.isfinite(mid)
# fill missing timestamps: interpolate inside, extrapolate at the long-cadence spacing outside
step = 29.4243814 / 1440
fill = np.interp(idx, idx[okt], mid[okt])
lo, hi = idx[okt][0], idx[okt][-1]
fill[:lo] = mid[lo] - (lo - idx[:lo]) * step
fill[hi + 1:] = mid[hi] + (idx[hi + 1:] - hi) * step
mid = fill
# KR_SCRAMBLE=1: season-preserving year scramble for false-alarm runs (tools/season_scramble.py). Slots keep
# their own timestamps and quarter labels; only the data move. Refused with KR_INVERT=1 or any injection:
# each false-alarm run is one transformation of the real data.
if os.environ.get('KR_SCRAMBLE') == '1':
    if (os.environ.get('KR_INVERT') == '1' or os.environ.get('KR_INJECT')
            or os.environ.get('KR_INJECT_RANDOM') == '1'):
        sys.exit('export_tps.py: KR_SCRAMBLE=1 cannot be combined with KR_INVERT=1 or KR_INJECT / KR_INJECT_RANDOM=1')
    from season_scramble import scramble_cols
    _sc = scramble_cols(qtr, {'flux': flux, 'sig': sig, 'qual': qual, 'present': present},
                        {'flux': np.nan, 'sig': np.nan, 'qual': 0, 'present': False})
    flux, sig, qual, present = _sc['flux'], _sc['sig'], _sc['qual'], _sc['present']
    # a slot whose source quarter has no data at all becomes an inter-quarter gap (quarter -1), as for a
    # quarter the star was never observed in, so stitching never sees a quarter without valid cadences
    for _q in range(1, 17):
        _slot = qtr == _q
        if _slot.any() and not present[_slot].any():
            qtr[_slot] = -1
    print('season scramble: Q1-Q16 data moved by year (1<->4, 2<->3), seasons kept')
half = 29.4243814 / 1440 / 2
bkjd2mjd = 2454833.0 - 2400000.5
cadgap = ~present
# Cadences in no file keep quarter -1: NASA's stitching treats quarters < 0 as inter-quarter gaps
# (it relabels intra-quarter gaps itself, get_segments_and_gap_fill_info.m).
qf = qtr.copy()
# KR_INJECT="P_days,t0_mjd,depth_ppm,dur_h[;...]": injection tests (stretch goal 4). Each signal is a
# trapezoid transit (ingress/egress 10% of the duration each) multiplied into the valid flux before
# anything else (clipping, gap fill), so the search sees it exactly as it would a real one. Planet
# recovery = the search reporting a detection at that period/epoch.
import os as _os
_specs = list(filter(None, (_os.environ.get('KR_INJECT') or '').split(';')))
# Injection and KR_INVERT=1 are refused together: inverting after injecting turns the injected dip into a
# brightening, and injecting into an inverted light curve tests nothing the false-alarm run needs.
# Injected and inverted copies of the same stars are separate runs.
if _os.environ.get('KR_INVERT') == '1' and (_specs or _os.environ.get('KR_INJECT_RANDOM') == '1'):
    sys.exit('export_tps.py: KR_INJECT / KR_INJECT_RANDOM=1 cannot be combined with KR_INVERT=1 '
             '(the injected dip would be inverted); run injected and inverted copies separately')
# KR_INJECT_RANDOM=1: one random signal per star, seeded by the KIC (reproducible): period log-uniform in
# [KR_INJ_PMIN, KR_INJ_PMAX] days (default 0.2-1.0), depth log-uniform 100-3000 ppm, duration = a
# circular-orbit Sun-like duration (13 h x (P/365 d)^(1/3)) times U(0.3, 1) (random impact parameter),
# epoch uniform in one period from the start. KR_INJ_DUR="lo,hi" (hours) overrides the duration: uniform in [lo, hi].
if _os.environ.get('KR_INJECT_RANDOM') == '1' and kic is not None:
    _r = np.random.default_rng(kic)
    _pmin = float(_os.environ.get('KR_INJ_PMIN', '0.2')); _pmax = float(_os.environ.get('KR_INJ_PMAX', '1.0'))
    try:   # validation only: the draws below are unchanged
        parse_range(f'{_pmin!r},{_pmax!r}', 'KR_INJ_PMIN,KR_INJ_PMAX')
        _mesr = _os.environ.get('KR_INJ_MES')
        _mesrange = parse_range(_mesr, 'KR_INJ_MES') if _mesr else None
    except ValueError as e:
        sys.exit(f'export_tps.py: {e}')
    _P = float(np.exp(_r.uniform(np.log(_pmin), np.log(_pmax))))
    _u = float(_r.uniform(0.3, 1.0))
    _dh = float(13.0 * (_P / 365.25) ** (1 / 3) * _u)
    _dr = _os.environ.get('KR_INJ_DUR')   # "lo,hi" hours: duration uniform in [lo, hi] instead (long-duration tests), from
    if _dr:                               # the same draw, so period, depth and epoch are unchanged
        try:
            _dlo, _dhi = parse_range(_dr, 'KR_INJ_DUR')
        except ValueError as e:
            sys.exit(f'export_tps.py: {e}')
        _dh = float(_dlo + (_dhi - _dlo) * (_u - 0.3) / 0.7)
    _dep = float(np.exp(_r.uniform(np.log(100), np.log(3000))))
    _t0 = float(np.nanmin(mid) + bkjd2mjd + _r.uniform(0, _P))
    if _mesrange:   # KR_INJ_MES="lo,hi": depth set for a target MES drawn uniform in [lo, hi] (host-stage tests)
        _lo, _hi = _mesrange
        _mes = float(_r.uniform(_lo, _hi))
        # The depth comes from the very numbers written to the spec and injected (rounded as serialised),
        # on the cadences the search sees (inj_depth.search_valid), for the trapezoid actually injected.
        _P, _t0, _dh = float(f'{_P:.6f}'), float(f'{_t0:.6f}'), float(f'{_dh:.4f}')
        _valid = search_valid(present, flux, mid, sig, qual)
        _Kc = float(_os.environ.get('KR_CLIP_SINGLE', '0') or 0)
        if _Kc > 0:   # cadences the clipping below would remove from this (still noise-only) flux
            _valid &= ~clip_single(flux, cadgap, _Kc)
        try:
            _dep = target_depth_ppm(flux, qtr, mid + bkjd2mjd, _P, _t0, _dh, _mes, valid=_valid)
        except ValueError as e:
            sys.exit(f'export_tps.py: KR_INJ_MES for KIC {kic}: {e}')
        _specs.append(f'{_P:.6f},{_t0:.6f},{_dep:.6f},{_dh:.4f},{_mes:.3f}')
    else:
        _specs.append(f'{_P:.6f},{_t0:.6f},{_dep:.1f},{_dh:.4f}')
# every spec is checked before anything is written or any flux is touched
for _spec in _specs:
    try:
        _v = [float(x) for x in _spec.split(',')]
        if len(_v) < 4:
            raise ValueError(f'needs P,t0,depth,dur, got {_spec!r}')
        check_params(_v[0], _v[1], _v[3])
        if not (np.isfinite(_v[2]) and 0 < _v[2] < 1e6):
            raise ValueError(f'depth must be finite and between 0 and 1e6 ppm (a dip), got {_v[2]!r}')
    except ValueError as e:
        sys.exit(f'export_tps.py: bad injection spec {_spec!r}: {e}')
if _specs:
    with open(out + '.inject', 'w') as _f:
        _f.write(''.join(f'inj {kic} ' + s_.replace(',', ' ') + '\n' for s_ in _specs))
_injsig = []
for _spec in _specs:
    _P, _t0, _dep, _dh = (float(x) for x in _spec.split(',')[:4])
    _shape = transit_shape(mid + bkjd2mjd, _P, _t0, _dh)   # trapezoid, ingress/egress 10% each
    _injsig.append(-_dep * 1e-6 * _shape)
    _ok = np.isfinite(flux)
    flux[_ok] = flux[_ok] * (1.0 - _dep * 1e-6 * _shape[_ok])
    print(f'injected P={_P} d t0={_t0} depth={_dep} ppm dur={_dh} h: {int((_shape > 0).sum())} cadences')
# KR_CLIP_SINGLE=K (e.g. 6): improvement over DR25 for single-event work (clip_single above). Applied after
# any injection, as to a real transit. Off by default.
_K = float(_os.environ.get('KR_CLIP_SINGLE', '0') or 0)
if _K > 0:
    _bad = clip_single(flux, cadgap, _K)
    flux[_bad] = np.nan
    print(f'clipped {int(_bad.sum())} single-cadence outliers (> {_K:g} sigma)')
tgtgap = ~np.isfinite(flux) | cadgap | ~(np.isfinite(sig) & (sig >= 0))
# KR_GLITCH_MASK=CSV: shared-glitch time mask (data/glitch_mask/weird_full_intervals.csv, start_bkjd/end_bkjd columns):
# cadences inside an interval become target gaps (zero weight; an injected signal there is lost too, as for a real
# transit). KR_GLITCH_MID_ONLY=1 keeps only intervals with near_gap == 0 (mid-data glitches; the others sit at data-gap
# edges the search already treats as edges); KR_GLITCH_MIN_STARS=N keeps only intervals with n_stars >= N.
_gm = _os.environ.get('KR_GLITCH_MASK')
if _gm:
    import csv as _csv
    _minst = int(_os.environ.get('KR_GLITCH_MIN_STARS', '0') or 0)
    _mid = _os.environ.get('KR_GLITCH_MID_ONLY') == '1'
    _gmask = np.zeros(n, bool)
    for _r in _csv.DictReader(open(_gm)):
        if int(_r['n_stars']) < _minst or (_mid and _r['near_gap'] != '0'):
            continue
        _gmask |= (mid >= float(_r['start_bkjd'])) & (mid <= float(_r['end_bkjd']))
    print(f'glitch mask: {int((_gmask & ~tgtgap).sum())} more cadences gapped ({int(_gmask.sum())} in intervals)')
    tgtgap = tgtgap | _gmask
# Injection runs: each injected signal as a fraction of the flux (what quarter stitching's flux / median - 1
# carries), 0 on the cadences the search does not see as data, one float64 file per inj line:
# OUT.inject.sig<j>.f64. kr_search (KR_INJ_FILE=OUT.inject) whitens it with the star's own noise.
for _j, _sg in enumerate(_injsig):
    _sg = np.where(tgtgap | ((qual & ANOMALY_BITS) != 0), 0.0, _sg)
    _sg.astype('<f8').tofile(f'{out}.inject.sig{_j}.f64')
# KR_INVERT=1: inverted light curve (as DR25's false-alarm runs). Real transits become brightenings and
# drop out; what the search then finds is false alarms, or genuine brightenings (self-lensing binaries: a
# white dwarf magnifying its companion once per orbit).
# The reflection point is the median NASA itself takes: quarter stitching (median_correct_time_series.m)
# subtracts and divides by the median of each data segment. A segment is a quarter's cadences from its
# first to its last valid one (gaps touching an inter-quarter gap become part of it,
# get_segments_and_gap_fill_info.m); gaps inside a segment have been filled by linear interpolation
# between valid cadences (fill_optional_field_values.m) when the median is taken. Linear interpolation
# commutes with the reflection, so reflecting the valid cadences about that median m gives a segment
# whose NASA median is again m: NASA's normalized inverted series is then exactly the negative of the
# normal one, with the same scale. Gaps, uncertainties and quality flags are unchanged.
# Not mirrored: TPS fills positive whitened outliers only, so after inversion ordinary dips (now upward)
# are trimmed and brightenings are not. That is NASA's DR25 inverted-run behaviour too, so the false-alarm
# rate of this run compares with NASA's published inverted TCEs, not with the normal run's.
import os
INVERT = os.environ.get('KR_INVERT') == '1'
if INVERT:
    for q in np.unique(qtr[qtr >= 0]):
        cad = np.flatnonzero(qtr == q)
        good = cad[~tgtgap[cad]]
        if good.size == 0:
            continue
        seg = np.arange(good.min(), good.max() + 1)
        vals = np.interp(seg, good, flux[good])          # NASA's linear fill of intra-segment gaps
        med = np.median(vals)
        flux[good] = 2 * med - flux[good]
flux[tgtgap] = 0; sig[tgtgap] = 0
tab = np.column_stack([c_start + idx, mid - half + bkjd2mjd, mid + bkjd2mjd, mid + half + bkjd2mjd,
                       flux, sig, tgtgap, cadgap, qf, qual])
# inverted: full double precision so the written flux keeps the reflection exact; normal runs keep the validated 6
ffmt = '%.17g' if INVERT else '%.6f'
np.savetxt(out, tab, fmt=['%d', '%.8f', '%.8f', '%.8f', ffmt, ffmt, '%d', '%d', '%d', '%d'])
# KR_TABLE_BIN=1 (speed, KBonus): also write OUT.f64, the text above parsed back (column-major float64), which
# make_tps_input.m reads in place of Octave's ASCII load (~0.8 s per star). numpy's loadtxt parses with correct
# rounding, as Octave's load does: bitwise equal on real and synthetic tables (%.8f, %.6f, %.17g).
if os.environ.get('KR_TABLE_BIN') == '1':
    np.asfortranarray(np.loadtxt(out, dtype='<f8', ndmin=2)).T.tofile(out + '.f64')
elif os.path.exists(out + '.f64'):
    os.remove(out + '.f64')                                  # never leave a sidecar from an older table
assert okt.sum() >= 2, 'need at least two valid timestamps'
print(f'{n} cadences {c_start}-{c_end}; target gaps {tgtgap.sum()}, cadence gaps {cadgap.sum()}, quarters {sorted(set(qf))}')
