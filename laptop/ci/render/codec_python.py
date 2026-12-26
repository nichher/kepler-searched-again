"""The Python readers on the same real chunks: as stored, and with the shuffle bit cleared.  codec_python.py CHUNK..."""
import importlib.metadata as md, json, sys, tempfile, time
from pathlib import Path
import numcodecs, numcodecs.blosc, numpy as np
numcodecs.blosc.use_threads = False
only = sys.argv.pop(1).split('=')[1].split(',') if sys.argv[1].startswith('--only=') else ['zarr', 'tensorstore']
files = [Path(p).read_bytes() for p in sys.argv[1:]]; nbytes = [int.from_bytes(f[4:8], 'little') for f in files]
side = round(nbytes[0] ** (1 / 3)); files = [f for f, n in zip(files, nbytes) if n == side ** 3]
clear = [f[:2] + bytes([f[2] & 0xfe]) + f[3:] for f in files]
def best(run):
    t = []
    for _ in range(7):
        s = time.process_time(); run(); t.append(time.process_time() - s)
    return min(t)
def row(name, version, runs):
    a, b = (best(r) for r in runs); gb = len(files) * side ** 3 / 1e9
    print(f'| {name} | {version} | {gb / a:.2f} | {gb / b:.2f} | {a / b:.2f}x | {"same" if np.array_equal(runs[0](), runs[1]()) else "DIFFERENT"} |', flush=True)
codec = numcodecs.Blosc()
row('numcodecs (own c-blosc)', f'{numcodecs.__version__}, c-blosc {numcodecs.blosc.VERSION_STRING}', [lambda x=x: np.stack([np.frombuffer(codec.decode(f), 'u1') for f in x]) for x in (files, clear)])
with tempfile.TemporaryDirectory() as tmp:
    paths = []
    for shuffle, x in ((1, files), (0, clear)):
        root = Path(tmp) / f's{shuffle}'; root.mkdir(); paths.append(str(root))
        (root / '.zarray').write_text(json.dumps(dict(zarr_format=2, shape=[side * len(x), side, side], chunks=[side] * 3, dtype='|u1', order='C', fill_value=0,
            filters=None, dimension_separator='.', compressor=dict(id='blosc', cname='zstd', clevel=1, shuffle=shuffle, blocksize=0))))
        for i, f in enumerate(x): (root / f'{i}.0.0').write_bytes(f)
    if 'zarr' in only:
        import zarr
        row('zarr (through numcodecs)', zarr.__version__, [lambda p=p: zarr.open_array(p, mode='r')[:] for p in paths])
    if 'tensorstore' in only:
        import tensorstore
        context = tensorstore.Context({'data_copy_concurrency': {'limit': 1}, 'cache_pool': {'total_bytes_limit': 0}})
        row('tensorstore (own c-blosc)', md.version('tensorstore'), [lambda p=p: tensorstore.open(dict(driver='zarr', kvstore=dict(driver='file', path=p)), context=context).result().read().result() for p in paths])
