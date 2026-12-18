"""Row-band cutouts from public Roman L2 *_cal.asdf images over checked HTTP range requests.

A WFI L2 file is ~330 MB; a 256-row band of the science array is ~4 MB. The ASDF layout makes partial reads
possible: the YAML tree at the head names the block ('source') of each array, the block index at the tail
gives each block's offset, and each block has a 54-byte header (magic, header size, flags, compression,
allocated/used/data sizes, checksum). Uncompressed blocks are read row-range directly. 'lz4' blocks (what the
Roman pipeline writes today) are a sequence of chunks, each a 4-byte big-endian length then an lz4.block frame
of 4 MiB uncompressed; we hop the chunk headers (8 bytes each) and fetch only the chunks that overlap the band.
Other compressions fall back to reading the whole block.
"""
import os
import re
import struct
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ts'))
from httprange import get_range, RangeError  # noqa: E402

BASE = 'https://stpubdata.s3.amazonaws.com/roman/public'
_ARR = re.compile(r'^  (\w+): !core/ndarray-[\d.]+\n    source: (\d+)\n    datatype: (\w+)\n'
                  r'    byteorder: (\w+)\n    shape: \[([\d, ]+)\]', re.M)
_DT = {'float32': 'f4', 'float16': 'f2', 'uint32': 'u4', 'uint16': 'u2', 'int16': 'i2', 'float64': 'f8'}
CHUNK = 1 << 22  # asdf Lz4Compressor default compression_block_size


def parse_tree(head):
    """Arrays at the top level of the 'roman' node: name -> (source, dtype, shape)."""
    end = head.find(b'\n...')
    if end < 0:
        raise ValueError('ASDF tree end not found in head bytes')
    t = head[:end].decode('utf8', 'replace')
    out = {}
    for m in _ARR.finditer(t):
        bo = '<' if m.group(4) == 'little' else '>'
        out[m.group(1)] = (int(m.group(2)), np.dtype(bo + _DT[m.group(3)]), tuple(int(x) for x in m.group(5).split(',')))
    return out, end


def parse_block_index(tail):
    i = tail.rfind(b'#ASDF BLOCK INDEX')
    if i < 0:
        raise ValueError('no ASDF block index')
    return [int(x) for x in re.findall(rb'^- (\d+)', tail[i:], re.M)]


def parse_block_header(b):
    if b[:4] != b'\xd3BLK':
        raise ValueError('bad block magic')
    hsz = struct.unpack('>H', b[4:6])[0]
    flags, comp, alloc, used, dsize = struct.unpack('>I4sQQQ', b[6:6 + 32])
    return dict(hdr=6 + hsz, flags=flags, comp=comp.rstrip(b'\0').decode(), alloc=alloc, used=used, dsize=dsize)


class L2File:
    def __init__(self, url, head=262144):
        self.url = url
        self.st = {}
        tail, self.size = get_range(url, suffix=65536, stats=self.st)
        self.index = parse_block_index(tail)
        h, _ = get_range(url, 0, head - 1, size=self.size, stats=self.st)
        while b'\n...' not in h and len(h) < self.size:
            more, _ = get_range(url, len(h), min(self.size, 2 * len(h)) - 1, size=self.size, stats=self.st)
            h += more
        self.arrays, _ = parse_tree(h)
        self.hdr = {}

    def block(self, src):
        if src not in self.hdr:
            off = self.index[src]
            b, _ = get_range(self.url, off, off + 63, size=self.size, stats=self.st)
            bh = parse_block_header(b)
            bh['off'] = off
            bh['data0'] = off + bh['hdr']
            self.hdr[src] = bh
        return self.hdr[src]

    def rows(self, name, y0, y1):
        """Rows [y0, y1) of a 2-D array (full width)."""
        src, dt, shape = self.arrays[name]
        if len(shape) != 2:
            raise ValueError(f'{name} is not 2-D')
        ny, nx = shape
        y0, y1 = max(0, y0), min(ny, y1)
        bh = self.block(src)
        if bh['dsize'] != ny * nx * dt.itemsize:
            raise ValueError(f'{name}: block data size {bh["dsize"]} != {ny}x{nx}x{dt.itemsize}')
        e0, e1 = y0 * nx, y1 * nx
        if bh['comp'] == '':
            b, _ = get_range(self.url, bh['data0'] + e0 * dt.itemsize, bh['data0'] + e1 * dt.itemsize - 1,
                             size=self.size, stats=self.st)
            return np.frombuffer(b, dt).reshape(y1 - y0, nx)
        if bh['comp'] == 'lz4':
            return self._rows_lz4(bh, dt, nx, e0, e1).reshape(y1 - y0, nx)
        # zlib/bzp2/other: whole block
        raw, _ = get_range(self.url, bh['data0'], bh['data0'] + bh['used'] - 1, size=self.size, stats=self.st)
        import zlib, bz2
        dec = zlib.decompress(raw) if bh['comp'] == 'zlib' else bz2.decompress(raw) if bh['comp'] == 'bzp2' else None
        if dec is None:
            raise ValueError(f'unsupported compression {bh["comp"]}')
        return np.frombuffer(dec, dt)[e0:e1].reshape(y1 - y0, nx)

    def _chunks(self, bh):
        if 'chunks' in bh:
            return bh['chunks']
        p, end, ch = bh['data0'], bh['data0'] + bh['used'], []
        while p < end:
            b, _ = get_range(self.url, p, p + 7, size=self.size, stats=self.st)
            ln = struct.unpack('>I', b[:4])[0]
            usz = struct.unpack('<I', b[4:8])[0]  # lz4.block store_size header
            ch.append((p + 4, ln, usz))
            p += 4 + ln
        if p != end:
            raise ValueError('lz4 chunk walk overran the block')
        bh['chunks'] = ch
        return ch

    def _rows_lz4(self, bh, dt, nx, e0, e1):
        import lz4.block
        ch = self._chunks(bh)
        out, pos = [], 0
        b0, b1 = e0 * dt.itemsize, e1 * dt.itemsize
        for (p, ln, usz) in ch:
            c0, c1 = pos, pos + usz
            if c1 > b0 and c0 < b1:
                raw, _ = get_range(self.url, p, p + ln - 1, size=self.size, stats=self.st)
                dec = lz4.block.decompress(raw)
                if len(dec) != usz:
                    raise ValueError('lz4 chunk size mismatch')
                out.append(dec[max(0, b0 - c0):min(usz, b1 - c0)])
            pos = c1
        if pos != bh['dsize']:
            raise ValueError('lz4 chunks do not add up to the data size')
        return np.frombuffer(b''.join(out), dt)


def cutout(url, y0, y1, x0, x1, names=('data', 'err', 'dq')):
    f = L2File(url)
    out = {}
    for n in names:
        if n in f.arrays:
            out[n] = np.array(f.rows(n, y0, y1)[:, x0:x1])
    out['nreq'] = f.st.get('nreq', 0)
    out['bytes'] = f.st.get('bytes', 0)
    return out


if __name__ == '__main__':
    import time
    prog, name, y0, y1, x0, x1 = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7])
    t = time.time()
    c = cutout(f'{BASE}/{prog}/L2/{name}', y0, y1, x0, x1)
    print({k: (v.shape, v.dtype, float(np.nanmedian(v.astype(float)))) if hasattr(v, 'shape') else v for k, v in c.items()},
          round(time.time() - t, 2), 's')
