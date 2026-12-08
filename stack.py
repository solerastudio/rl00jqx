# stack.py - median-stack the seven nightly Rubin cutouts of RL00jqX (fetched by look.mjs, already centred on the object's
# predicted position) and report centre v surrounding ring for each kind: template (reference sky), science, difference.
# A mover shows in science and difference and is absent from the template.
#   python stack.py [stamps-RL00jqX] [out.png]
import sys, numpy as np
from PIL import Image
d = sys.argv[1] if len(sys.argv) > 1 else 'stamps-RL00jqX'
out = sys.argv[2] if len(sys.argv) > 2 else None
y, x = np.mgrid[0:30, 0:30]; r = np.hypot(x - 14.5, y - 14.5)
centre, ring = r <= 2.5, (r >= 6) & (r <= 10)
tiles = []
for kind in ('template', 'science', 'difference'):
    m = np.median([np.asarray(Image.open(f'{d}/{n:02d}-{kind}.png'), float) for n in range(7)], axis=0)
    s = (m - m.min()) / (m.max() - m.min()) * 255
    print(f'{kind:10s} centre {s[centre].mean():5.0f}  ring {s[ring].mean():5.0f}')
    tiles.append(s)
if out:
    im = np.concatenate([np.pad(t, ((0, 0), (0, 1)), constant_values=255) for t in tiles], axis=1)
    Image.fromarray(im.astype(np.uint8)).resize((im.shape[1] * 8, 240), Image.NEAREST).save(out)
