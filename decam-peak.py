# decam-peak.py - rule A of the narrow-track test (RESULT.md 2026-10-31 00:52): the brightest 3x3-smoothed local peak within
# 2.0" of the prediction, in decam-look.py's units, and its RA/Dec by the chip WCS (flux-weighted centroid in a 5x5 box).
#   python decam-peak.py <chip.fits.fz> <ra> <dec>
import sys, json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from numpy.lib.stride_tricks import sliding_window_view as sw
import warnings; warnings.filterwarnings('ignore')
f, ra, dec = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
hl = fits.open(f); h = next(x for x in hl if x.data is not None and getattr(x.data, 'ndim', 0) == 2)
w = WCS(h.header); x, y = w.all_world2pix([[ra, dec]], 0)[0]; xi, yi = int(round(x)), int(round(y)); half = 60
cut = h.data.astype(float)[yi - half:yi + half, xi - half:xi + half]
med = np.median(cut); mad = 1.4826 * np.median(np.abs(cut - med))
sm = np.pad(sw(cut, (3, 3)).mean(axis=(2, 3)), 1, mode='edge')
yy, xx = np.mgrid[0:cut.shape[0], 0:cut.shape[1]]; rr = np.hypot(xx - (x - xi + half), yy - (y - yi + half))
best = None
for j in range(2, cut.shape[0] - 2):
    for i in range(2, cut.shape[1] - 2):
        if rr[j, i] * 0.263 <= 2.0 and sm[j, i] == sm[j - 2:j + 3, i - 2:i + 3].max():
            s = (sm[j, i] - med) / (mad / 3)
            if best is None or s > best[0]: best = (s, i, j)
s, i, j = best
box = cut[j - 2:j + 3, i - 2:i + 3] - med; box = np.clip(box, 0, None)
cy, cx = np.mgrid[j - 2:j + 3, i - 2:i + 3]; px = (box * cx).sum() / box.sum(); py = (box * cy).sum() / box.sum()
pra, pdec = w.all_pix2world([[px - half + xi, py - half + yi]], 0)[0]
mjd = hl[0].header['MJD-OBS'] + hl[0].header['EXPTIME'] / 2 / 86400
print(json.dumps({'file': f, 'peak': round(float(s), 2), 'offArcsec': round(float(rr[j, i] * 0.263), 2), 'ra': float(pra), 'dec': float(pdec), 't': mjd, 'accept': bool(s >= 3.0)}))
