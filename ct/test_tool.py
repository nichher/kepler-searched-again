"""The team's reconstruction program, as built here, on a made-up helical half-field scan: python test_tool.py TOOL DIR
Checks what test C relies on: heights, halves whose mean is the whole, the shell mask, filters made afterwards. Prints CPU speed."""
import os, sys, json, time, shutil, datetime
import numpy as np, h5py
ROWS, COLS, PX, TURN, NT, RISE, OFF = 48, 260, 9.362, 480, 6, 36., 110.
def master(root):
    """layout of an ESRF BM18 scan, after tests/test_reconstruct_tool.py of vc_tomography"""
    name = 's_HA'; d = f'{root}/{name}/{name}_0001'; os.makedirs(d); r = np.random.default_rng(3); n = NT * TURN; H = np.concatenate([np.zeros(TURN), .5 + RISE * np.arange((NT - 2) * TURN) / TURN, np.full(TURN, .5 + (NT - 2) * RISE)]); ang = np.arange(n) * 360. / TURN + .3
    B = 2500; rad = 225 * np.sqrt(r.random(B)); ph = r.random(B) * 2 * np.pi; bx, by = rad * np.cos(ph), rad * np.sin(ph); bz = r.uniform(-30, ROWS + (NT - 2) * RISE + 30, B); s = r.uniform(1.0, 2.5, B); am = r.uniform(.004, .02, B); col = np.arange(COLS) - (COLS - 1) / 2 - OFF; row = np.arange(ROWS); P = np.empty((n, ROWS, COLS), np.uint16)
    for k in range(n):
        t = np.deg2rad(ang[k]); u = bx * np.cos(t) + by * np.sin(t); v = bz - H[k]; q = (v > -9) & (v < ROWS + 9); line = (np.exp(-.5 * ((row[:, None] - v[q]) / s[q]) ** 2) * am[q]).astype(np.float32) @ np.exp(-.5 * ((col[None] - u[q, None]) / s[q, None]) ** 2).astype(np.float32); P[k] = 100 + r.poisson(20000 * np.exp(-line))
    fl = lambda: (20100 + r.normal(0, 140, (100, ROWS, COLS))).astype(np.uint16); E = [('2.1', 'dark images', 2, np.full((20, ROWS, COLS), 100, np.uint16)), ('3.1', 'flat images 1', 1, fl()), ('4.1', 'projections 0 - 1', 0, P), ('5.1', 'flat images 2', 1, fl())]; m = f'{d}/{name}_0001.h5'; st = h5py.string_dtype()
    with h5py.File(m, 'w') as f:
        g = f.create_group('1.1'); g['title'], g['start_time'], g['end_time'], g['sample/name'] = 'tomo:helical', '2025-05-10T10:00:00+02:00', '2025-05-10T10:05:00+02:00', name; tc = g.create_group('technique/tomoconfig')
        for k, v in (('detector', [b'det3']), ('rotation', [b'mrsrot', b'srot']), ('translation_z', [b'mrsz', b'sz']), ('translation_y', [b'mryrot', b'yrot'])): tc.create_dataset(k, data=np.array(v, dtype=object), dtype=st)
        for k, v, u in (('energy', 113., 'keV'), ('effective_propagation_distance', 1200., 'mm'), ('sample_pixel_size', PX, 'um')): g[f'technique/scan/{k}'] = v; g[f'technique/scan/{k}'].attrs['units'] = u
        for k, (en, ti, key, fr) in enumerate(E):
            e = f.create_group(en); e['title'], e['technique/image_key'] = ti, key; e['start_time'], e['end_time'] = f'2025-05-10T10:0{k}:00+02:00', f'2025-05-10T10:0{k}:50+02:00'; e['measurement/current'] = np.array([80., 80.5]); e['measurement/current'].attrs['units'] = 'mA'; e['instrument/positioners/yrot'] = OFF * PX * 1e-3; e['instrument/positioners/yrot'].attrs['units'] = 'mm'; e['instrument/positioners/sz'] = 0.
            sub = f'{d}/scan{k + 2:04d}'; os.makedirs(sub)
            with h5py.File(sub + '/det3_0000.h5', 'w') as lf: lf.create_dataset('/entry_0000/instrument/det3/data', data=fr, chunks=(1, ROWS, COLS))
            lay = h5py.VirtualLayout(shape=fr.shape, dtype=np.uint16); lay[:] = h5py.VirtualSource(f'scan{k + 2:04d}/det3_0000.h5', '/entry_0000/instrument/det3/data', shape=fr.shape); e.create_virtual_dataset('instrument/det3/image', lay)
            if key == 0: e['measurement/mrsrot'] = ang; e['measurement/mrsrot'].attrs['units'] = 'deg'; e['measurement/mrsz'] = -H * PX * 1e-3; e['measurement/mrsz'].attrs['units'] = 'mm'
    mid = float(H[n // 2]); ax = (COLS - 1) / 2 + OFF; o3 = [(i, j) for i in range(4) for j in range(4) if 0 < i + j <= 3]
    return m, dict(step='geometry', model='joint', scans=[m], layout=dict(rows=ROWS, cols=COLS, frames_per_turn=TURN, pixel_um=PX, row_sign=-1., anchor=0, scans=[dict(name='HA', mid_height=mid, coarse_axis=ax, stretches=[dict(name='helix', index=0, helix=True, frames=n, first=0, end=n, offset=0)])]), row_time=dict(seconds_per_row=0., frame_period_s=.03, frames_per_row=0., measured=None),
        map=dict(i=[a for a, _ in o3], j=[b for _, b in o3], eu=[0.] * len(o3), ev=[0.] * len(o3), c0=COLS / 2, cs=COLS / 2, v0=(ROWS - 1) / 2, vs=ROWS / 2), parameters=dict(roll=0., pitch=0., stage=dict(height_once=[0., 0.], axis_twice=[0., 0.]), about_height=0., scans=[dict(name='HA', axis=ax, axis_slope=0., axial_scale=0., column_scale=0., d=[0., 0.], height=0., stretch_height=dict(helix=0.), mid_height=mid, height_once=[0., 0.], rotation=[0., 0., 0.])])), (bx, by, bz, s)

if __name__ == '__main__':
    tool, W = sys.argv[1:3]; W += '/tooltest'; shutil.rmtree(W, ignore_errors=True); os.makedirs(W + '/out/logs'); t = time.time(); m, cal, bl = master(W + '/proj'); json.dump(cal, open(W + '/geo.json', 'w')); print('made-up scan %.0f s' % (time.time() - t)); os.environ.update(CT_WORK=W, CT_OUT=W + '/out', CT_PROJ=W + '/proj', CT_TOOL=tool)
    import c_run as R, c_lib as C
    R.SHAPE = (191, 480, 480); geo = dict(geometry=W + '/geo.json'); roi = [40, 440, 40, 440]
    import subprocess; q = subprocess.run([tool, W + '/proj', '--device', 'cpu', '--cache_dir', W + '/cal', '--out_root', W + '/rec', '--tag', 'one', '--fractions', '0.5', '--set', 'geometry=' + W + '/geo.json'], capture_output=True, text=True); print(q.stdout[-900:], q.stderr[-900:]); assert q.returncode == 0
    j = json.load(open(W + '/rec/one/manifest.json')); z = j['slices'][0]['z']; import tifffile; one = tifffile.imread(j['slices'][0]['tiff']); N = one.shape[0]; print('slice', z, one.shape)
    t = time.time(); A, h, lo = R.tool('all', z - 32, z + 32, roi, geo); s = time.time() - t; assert h - lo == z - 32; nc = os.cpu_count(); print('cores busy %.1f of %d' % (R.tool.cores, nc)); assert R.tool.cores > (1.2 if nc < 8 else 2.5), 'the program runs on one core'; H = [R.tool(f'h{k}', h, h + 64, roi, dict(geo, angle_subset=f'{k}/2'), heights=True)[0] for k in (0, 1)]; M = (H[0] + H[1]) / 2; c = C.ncc(M, A); print('mean of halves against all %.4f' % c, 'halves with each other %.3f' % C.ncc(*H)); assert c > .98
    F = R.tool('db', h, h + 64, roi, dict(geo, filters='paganin(delta_beta=100)+unsharp(sigma=1.2,coeff=4)'), heights=True)[0]; G = C.refilter(A, db=100); e = 14; k = (slice(e, -e),) * 3; c = C.ncc(F[k], G[k]); print('filter afterwards against rebuilt %.4f (unchanged volume %.4f)' % (c, C.ncc(F[k], A[k]))); assert c > .97
    # the mask: same numbers where it keeps, nothing elsewhere
    n = int(j['provenance']['reconstructor']['doable'][1] - j['provenance']['reconstructor']['doable'][0]); R.SHAPE = (n, N, N); Z = W + '/mask.zarr'; lev = np.zeros([-(-v // 4) for v in R.SHAPE], bool); lev[:, 40:52, 20:100] = True
    for l, sh in ((0, R.SHAPE), (1, lev.shape)): R.level_meta(Z, l, sh)
    R.write_group(Z); R.write_level(Z, lev); U = R.tool('mask', h, h + 64, roi, geo, u8=True, heights=True)[0]; w = np.repeat(np.repeat(np.repeat(lev, 4, 0), 4, 1), 4, 2)[h - lo:h - lo + 64, roi[2]:roi[3], roi[0]:roi[1]]; P = np.clip(np.rint((A - R.LO) / (R.HI - R.LO) * 255), 0, 255)
    d = np.abs(U.astype(float) - P)[w]; print('mask: kept %.3f of asked, difference %.2f grey, outside %.4f' % ((U[w] > 0).mean(), np.median(d), (U[~w] > 0).mean())); assert np.median(d) <= 1 and (U[~w] > 0).mean() < .05
    S0 = open(W + '/out/logs/tool_all.log').read().strip().splitlines(); print('\n'.join(S0[-4:])); print('speed: %.0f million pixel-views per s' % (64 * 400 * 400 * TURN * ROWS / RISE / s / 1e6)); shutil.rmtree(W); print('tool self-test passed')
