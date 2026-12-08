# decam-null.py - how often does noise alone give the combined signal seen at RL00jqX's predicted spots? Same aperture as
# decam-look.py, at the prediction and at N random offsets (the SAME pixel offset applied in every frame, as a fake prediction
# would be). Reports the per-frame S/N at the prediction, the combined (inverse-variance) S/N, and the share of random offsets
# whose combined S/N is at least as high.
#   python decam-null.py N  file1 ra1 dec1  file2 ra2 dec2 ...
import sys, math, random
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import warnings; warnings.filterwarnings('ignore')
N = int(sys.argv[1]); a = sys.argv[2:]; frames = []
for k in range(0, len(a), 3):
    hl = fits.open(a[k]); h = next(x for x in hl if x.data is not None and getattr(x.data, 'ndim', 0) == 2)
    x, y = WCS(h.header).all_world2pix([[float(a[k + 1]), float(a[k + 2])]], 0)[0]
    img = h.data.astype(float); frames.append((a[k], img, x, y))
def snr(img, x, y):
    xi, yi = int(round(x)), int(round(y)); c = img[yi - 20:yi + 20, xi - 20:xi + 20]
    if c.shape != (40, 40): return None
    yy, xx = np.mgrid[0:40, 0:40]; rr = np.hypot(xx - (x - xi + 20), yy - (y - yi + 20))
    med = np.median(c); mad = 1.4826 * np.median(np.abs(c - med))
    ap = c[rr < 4]; ann = c[(rr > 8) & (rr < 14)]
    if np.any(np.abs(ap - med) > 40 * mad): return None   # a star in the aperture: not blank sky
    return (ap - np.median(ann)).sum() / (mad * math.sqrt(len(ap)))
def comb(vals): return sum(vals) / math.sqrt(len(vals))
at = [snr(img, x, y) for _, img, x, y in frames]
obs = comb(at)
print('at prediction:', ' '.join(f'{f.split("/")[-1][:5]} {s:.2f}' for (f, *_), s in zip(frames, at)), f' combined {obs:.2f}')
random.seed(20261031); got = []
while len(got) < N:
    dx, dy = random.uniform(-300, 300), random.uniform(-300, 300)
    if math.hypot(dx, dy) < 30: continue
    v = [snr(img, x + dx, y + dy) for _, img, x, y in frames]
    if any(s is None for s in v): continue
    got.append(comb(v))
got = np.array(got)
print(f'random offsets: {N}, combined S/N mean {got.mean():.2f} sd {got.std():.2f}; >= observed: {(got >= obs).sum()} ({100 * (got >= obs).mean():.1f}%)')
