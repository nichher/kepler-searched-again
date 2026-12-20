"""Limb-darkened, cadence-integrated transit shape for injection-recovery tests (KR_INJ_LD in export_tps.py,
scripts/injfa_vetcache.py). Same model as tools/analysis/vet_scorecard.py (branch vet-scorecard): quadratic limb
darkening with the small-planet approximation (intensity at the planet centre times the covered area), a chord
crossed at constant speed (P >> duration), integrated over each 29.4-min long cadence with NSUB sub-samples.

shape(t, P, t0, dur_h, b, k, u1, u2) is the flux deficit divided by the nominal central depth k^2 I(b) (1 at
mid-transit for a non-grazing chord; < 1 at the peak for grazing chords), 0 out of transit. dur_h is the first-to-
fourth-contact duration. depth_ppm * 1e-6 * shape is subtracted from the normalised flux."""
import math
import numpy as np

CAD_D = 29.4243814 / 1440.0
NSUB = 7


def _intensity(r, u1, u2):
    norm = 1 - u1 / 3 - u2 / 6
    mu = np.sqrt(np.clip(1 - r * r, 0, 1))
    return (1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) / norm


def _overlap(z, p):
    """fraction (0..1) of a disk of radius p at centre distance z that lies on the unit disk"""
    z = np.asarray(z, float); f = np.zeros_like(z)
    full = z <= 1 - p; f[full] = 1.0
    part = (z > 1 - p) & (z < 1 + p)
    zz = z[part]
    k0 = np.arccos(np.clip((p * p + zz * zz - 1) / (2 * p * zz), -1, 1))
    k1 = np.arccos(np.clip((1 - p * p + zz * zz) / (2 * zz), -1, 1))
    area = p * p * k0 + k1 - 0.5 * np.sqrt(np.clip(4 * zz * zz - (1 + zz * zz - p * p) ** 2, 0, None))
    f[part] = area / (math.pi * p * p)
    return f


def central_factor(b, u1, u2):
    """I(b): normalised intensity at impact parameter b (depth = k^2 I(b))"""
    return float(_intensity(np.array([min(b, 1.0)]), u1, u2)[0])


def k_from_depth(depth_ppm, b, u1, u2):
    return math.sqrt(depth_ppm * 1e-6 / max(central_factor(b, u1, u2), 1e-3))


def shape(t_mjd, P, t0, dur_h, b, k, u1=0.40, u2=0.25):
    t = np.asarray(t_mjd, float)
    p = float(k); dur_d = dur_h / 24.0
    half_chord = math.sqrt(max((1 + p) ** 2 - b * b, 1e-6))
    out = np.zeros_like(t)
    ok = np.isfinite(t)
    tt = t[ok]
    acc = np.zeros_like(tt)
    for o in (np.arange(NSUB) + 0.5) / NSUB - 0.5:
        ph = (tt + o * CAD_D - t0 + 0.5 * P) % P - 0.5 * P
        x = ph / (0.5 * dur_d) * half_chord
        z = np.sqrt(b * b + x * x)
        acc += _overlap(z, p) * _intensity(np.clip(z, 0, 1), u1, u2)
    out[ok] = acc / NSUB / max(central_factor(b, u1, u2), 1e-3)
    return out
