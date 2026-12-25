"""The mesh of the PHerc0500P2 segment as a flat grid of positions and normals in the 9.362 um volume (z, y, x)."""
import io
import numpy as np
from scipy import ndimage as nd
import zio
P5 = 'PHerc0500P2/'; SG = P5 + 'segments/20250825181859--1/'; PUB = P5 + 'volumes/20250820143440-9.362um-1.2m-113keV-masked.zarr'
MESH = SG + 'mesh/20250825181859-on-20250820143440-9.362um.tifxyz/'; TEAM = SG + 'surface-volumes/9.362um-1.2m-113keV-volume-20250820143440.zarr'
NZ = 28; STEP = 20

def load_mesh():
    import tifffile
    x, y, z = [tifffile.imread(io.BytesIO(zio.get(MESH + c + '.tif'))).astype(np.float32) for c in 'xyz']; ok = (x > 0) & (y > 0) & (z > 0); return np.stack([z, y, x]), ok

def flat(M, ok, i, j, off=.5, sign=-1):   # .5 and -1: how the team's own flat volume was cut (match 0.994, scan only)
    """positions (n,3) and unit normals (n,3) at flat-grid pixels i, j; good = all four mesh corners exist"""
    a, b = (i + off) / STEP, (j + off) / STEP; H, W = ok.shape; i0, j0 = np.clip(np.floor(a).astype(int), 0, H - 2), np.clip(np.floor(b).astype(int), 0, W - 2); u, v = (a - i0)[:, None], (b - j0)[:, None]
    c = lambda p, q: M[:, i0 + p, j0 + q].T
    good = ok[i0, j0] & ok[i0 + 1, j0] & ok[i0, j0 + 1] & ok[i0 + 1, j0 + 1] & (a >= 0) & (b >= 0) & (a <= H - 1) & (b <= W - 1)
    p = (1 - u) * (1 - v) * c(0, 0) + u * (1 - v) * c(1, 0) + (1 - u) * v * c(0, 1) + u * v * c(1, 1)
    d1 = (1 - v) * (c(1, 0) - c(0, 0)) + v * (c(1, 1) - c(0, 1)); d2 = (1 - u) * (c(0, 1) - c(0, 0)) + u * (c(1, 1) - c(1, 0))
    n = np.cross(d1, d2); n = sign * n / np.maximum(np.linalg.norm(n, axis=1), 1e-6)[:, None]; return p.astype(np.float32), n.astype(np.float32), good

def sample(V, origin, p, n, depth0=(NZ - 1) / 2, nz=NZ, step=1.0, order=1, shift=None):
    """V[(z,y,x) - origin] along p + (k - depth0) step n, shape (n, nz); shift: function of positions giving V's position"""
    k = ((np.arange(nz) - depth0) * step).astype(np.float32); q = p[:, None, :] + k[None, :, None] * n[:, None, :]
    if shift is not None: q = q + shift(q.reshape(-1, 3)).reshape(q.shape)
    q = q - np.asarray(origin, np.float32); return nd.map_coordinates(V, q.reshape(-1, 3).T, order=order, mode='constant', cval=0, output=np.float32, prefilter=order > 1).reshape(len(p), nz)

def ncc(a, b, axis=None):
    a = a - a.mean(axis, keepdims=True); b = b - b.mean(axis, keepdims=True); return (a * b).sum(axis) / np.sqrt((a * a).sum(axis) * (b * b).sum(axis) + 1e-12)
