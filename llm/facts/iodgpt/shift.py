"""Where are the star's lines? A search over +-250 km/s by cross-correlation with the star's own template, order by order, done before the fit.

The fit starts at the velocity that the Earth's motion alone would give and finds the minimum near by. A shift of more than a few km/s (a close binary,
a wrong star) lies beyond its reach: it then settles on some other velocity without any sign of failure. This search has no such limit, but is
good to about 0.1 km/s only, so it is used to check the fit and, with the rules `next`, to start it in the right place."""
import numpy as np
from . import data, hires

CL = data.CL
RANGE = 250e3      # m/s on both sides of the expected velocity
STEP = 600.0       # m/s, about half a pixel
FAR = 5000.0       # m/s: smaller shifts are left to the fit, which then starts where it always did (it finds shifts up to about 10 km/s)
AGREE = 2000.0     # m/s: a fit further than this from a clear peak is not at the star's lines
CLEAR = 4.5        # height of the peak above the rest of the correlation, in units of the scatter of that rest: spectra without lines stay below 4, sharp lines give about 30
RIVAL = 0.7        # a second peak at least this high makes the answer ambiguous (two stars in the slit)
WIDTH = 25e3       # m/s: what belongs to one peak


class Search:
    def __init__(self, atlas, tem):
        from .inject import stitch
        self.tem, self.atlas, self.lines = tem, atlas, {}
        for o, (w, f) in stitch(tem).items(): self.lines[o] = (np.log(w), f)

    def __call__(self, obs):
        """dict: shift (m/s, against the expected velocity), height, second (height of the next peak / height of the first), clear."""
        from scipy.ndimage import gaussian_filter1d, uniform_filter1d
        dv = self.tem.bvc - obs.bvc; oc = data.order_correction(obs, self.tem); h = STEP / CL; m = int(RANGE / STEP); total = np.zeros(2 * m + 1); aw, af = self.atlas
        D = 0.5 * np.log((1 + dv / CL) / (1 - dv / CL))
        def smooth(y, win=251): z = y - uniform_filter1d(y, win, mode='nearest'); return np.clip(z, -.6, .6)
        for o, (lw, f) in self.lines.items():
            k = o + oc
            if not 0 <= k < len(obs.wave): continue
            w = obs.wave[k]; px = np.arange(len(w)); y = obs.flux[k] / obs.cont[k]; g = obs.good[k].copy()
            if aw[0] < w[-1] and aw[-1] > w[0]:      # take most of the iodine out
                fine = np.interp(np.linspace(0, len(w) - 1, 8 * len(w)), px, w); i = gaussian_filter1d(np.interp(fine, aw, af, 1, 1), 8 * hires.SIGMA_PX)[::8][:len(w)]; i = np.interp(px, np.linspace(0, len(w) - 1, 8 * len(w))[::8][:len(w)], i); y = y / np.clip(i / np.median(i), .3, None)
            G = np.arange(np.log(w[0]), np.log(w[-1]), h); a = smooth(np.interp(G, np.log(w[g]), y[g]))
            pixel = np.median(np.diff(np.log(w))); t = gaussian_filter1d(f, max(hires.SIGMA_PX * pixel / np.median(np.diff(lw)), .1)); E = G - D; t = np.where((E > lw[0]) & (E < lw[-1]), np.interp(E, lw, t), np.nan); use = np.isfinite(t)
            if use.sum() < 200: continue
            t = np.where(use, smooth(np.where(use, t, np.nanmedian(t))), 0); n = 2 * len(G) + 2 * m; c = np.fft.irfft(np.fft.rfft(a, n) * np.conj(np.fft.rfft(t, n)), n); total += np.concatenate([c[-m:], c[:m + 1]]) / np.sqrt((a @ a) * (t @ t) + 1e-30)
        v = (np.arange(2 * m + 1) - m) * STEP; j = int(np.argmax(total)); far = np.abs(v - v[j]) > WIDTH; base = np.median(total[far]); sd = 1.4826 * np.median(np.abs(total[far] - base)) + 1e-12; top = total[j] - base; height = float(top / sd); second = float((total[far].max() - base) / (top + 1e-12)); x = v[j]
        if 0 < j < 2 * m: q = total[j - 1] - 2 * total[j] + total[j + 1]; x += STEP * 0.5 * (total[j - 1] - total[j + 1]) / q if q < 0 else 0
        return dict(shift=float(x), height=height, second=second, clear=bool(height >= CLEAR and second < RIVAL and 0 < j < 2 * m))
