"""pixels.py A B        are two folders of rendered slices the same picture, pixel by pixel?"""
import sys
from pathlib import Path
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
for a in sorted(Path(sys.argv[1]).glob('*.tif')):
    b = Path(sys.argv[2]) / a.name; x, y = (np.asarray(Image.open(p)).astype(int) for p in (a, b)); d = abs(x - y)
    print(a.name, 'pixels same:', not d.any(), '| different', int((d > 0).sum()), 'of', d.size, '| largest', int(d.max()), '| file bytes same:', a.read_bytes() == b.read_bytes())
