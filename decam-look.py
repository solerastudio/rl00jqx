# decam-look.py - cut the predicted spot of RL00jqX out of one DECam chip, mark the prediction, and measure what is there.
#   python decam-look.py <chip.fits.fz> <ra> <dec> <out.png> [half=60]
import sys, math
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import warnings; warnings.filterwarnings('ignore')
f, ra, dec, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
half = int(sys.argv[5]) if len(sys.argv) > 5 else 60
hl = fits.open(f)
h = next(x for x in hl if x.data is not None and getattr(x.data, 'ndim', 0) == 2)
w = WCS(h.header); x, y = w.all_world2pix([[ra, dec]], 0)[0]
img = h.data.astype(float); xi, yi = int(round(x)), int(round(y))
cut = img[yi - half:yi + half, xi - half:xi + half]
med = np.median(cut); mad = 1.4826 * np.median(np.abs(cut - med))
print(f'pixel {x:.1f},{y:.1f}  cut {cut.shape}  sky {med:.1f}  noise {mad:.2f}  MAGZERO {h.header.get("MAGZERO", hl[0].header.get("MAGZERO"))}')
# aperture at the prediction, r = 4 px (~1"), sky annulus 8-14 px
yy, xx = np.mgrid[0:cut.shape[0], 0:cut.shape[1]]; rr = np.hypot(xx - (x - xi + half), yy - (y - yi + half))
ap = cut[rr < 4] - med; ann = cut[(rr > 8) & (rr < 14)]
flux = ap.sum() - len(ap) * (np.median(ann) - med); err = mad * math.sqrt(len(ap))
print(f'aperture at prediction: flux {flux:.1f} +- {err:.1f}  S/N {flux / err:.1f}')
# brightest local peaks within 30 px of the prediction (smoothed 3x3)
from numpy.lib.stride_tricks import sliding_window_view as sw
sm = np.pad(sw(cut, (3, 3)).mean(axis=(2, 3)), 1, mode='edge')
cand = [(sm[j, i], i, j) for j in range(2, cut.shape[0] - 2) for i in range(2, cut.shape[1] - 2)
        if rr[j, i] < 30 and sm[j, i] == sm[j - 2:j + 3, i - 2:i + 3].max() and (sm[j, i] - med) > 4 * mad / 3]
for v, i, j in sorted(cand, reverse=True)[:6]:
    print(f'  peak {((v - med) / (mad / 3)):5.1f} sigma(3x3) at {i - half + xi - x:+.1f},{j - half + yi - y:+.1f} px from prediction ({rr[j, i] * 0.263:.1f}")')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(5, 5), dpi=120)
ax.imshow(np.clip((cut - med) / mad, -2, 6), origin='lower', cmap='gray')
ax.add_patch(plt.Circle((x - xi + half, y - yi + half), 8, fill=False, color='orange', lw=1))
ax.set_title(f'{out.split("/")[-1]}  (circle r = 2.1")'); ax.axis('off'); fig.savefig(out, bbox_inches='tight')
