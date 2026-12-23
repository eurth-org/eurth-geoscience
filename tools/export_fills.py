"""The fill of every overlay alone, as a PNG for checking (the band each pixel shows, without lines, labels or symbols).

    python tools/export_fills.py BUILD OUT

For each overlay: the IOAA plates' fill layer (BUILD/clim/layers_ioaaKEY_NAME_overlay/fill.png) and the IGS sheets'
band layer before its transparency (BUILD/layers_X_overlay/heat.png). A fill of 255 colours or fewer is written as an
indexed PNG: palette index 0 is "nothing" (transparent), 1..n the colours of the bands; the palette and the share of
each colour go into OUT/fills.json. A fill with more colours (a smooth scale) is written as it is (RGBA).
Names: OUT/IOAA/ioaa_plateKEY_NAME_fill.png and OUT/IGS/NAME_fill.png (NAME from the layers folder).
"""
import glob, json, os, re, sys
import numpy as np
from PIL import Image

build, out = sys.argv[1], sys.argv[2]
os.makedirs(os.path.join(out, 'IOAA'), exist_ok=True); os.makedirs(os.path.join(out, 'IGS'), exist_ok=True)
INFO = {}


def write(src, dst):
    a = np.array(Image.open(src).convert('RGBA'))
    on = a[..., 3] > 0
    rgb = a[on][:, :3].astype(np.uint32); code = (rgb[:, 0] << 16) | (rgb[:, 1] << 8) | rgb[:, 2]
    u, inv = np.unique(code, return_inverse=True)                       # fast: one integer a colour
    cols = np.stack([(u >> 16) & 255, (u >> 8) & 255, u & 255], 1)
    if 0 < len(cols) <= 255:
        idx = np.zeros(a.shape[:2], np.uint8); idx[on] = inv.ravel() + 1
        im = Image.fromarray(idx, 'P')
        pal = [0, 0, 0] + cols.astype(int).ravel().tolist(); im.putpalette(pal + [0]*(768 - len(pal)))
        im.save(dst, transparency=0)
        cnt = np.bincount(idx.ravel(), minlength=len(cols) + 1)
        INFO[os.path.relpath(dst, out)] = dict(kind='indexed', colours=['#%02x%02x%02x' % tuple(c) for c in cols],
                                               pixels=[int(c) for c in cnt[1:]], src=os.path.relpath(src, build))
    else:
        Image.fromarray(a).save(dst)
        INFO[os.path.relpath(dst, out)] = dict(kind='rgba', colours=int(len(cols)), src=os.path.relpath(src, build))


for d in sorted(glob.glob(os.path.join(build, 'clim', 'layers_ioaa*_overlay'))):
    m = re.match(r'layers_ioaa([0-9]+[a-z]?)_(.+)_overlay$', os.path.basename(d))
    f = os.path.join(d, 'fill.png')
    if m and os.path.exists(f): write(f, os.path.join(out, 'IOAA', f'ioaa_plate{m.group(1)}_{m.group(2)}_fill.png'))
for d in sorted(glob.glob(os.path.join(build, 'layers_*'))):
    name = os.path.basename(d)[len('layers_'):]
    if name.endswith('_sheet'): continue
    # the band layer: heat.png (before its transparency), else heat_overlay.png (the extra overlays), else units.png
    # (the geologic map and provinces); an overlay of lines and symbols only has none
    f = next((os.path.join(d, c) for c in ('heat.png', 'heat_overlay.png', 'units.png') if os.path.exists(os.path.join(d, c))), None)
    if f is None: continue
    write(f, os.path.join(out, 'IGS', f'{name}_fill.png'))
json.dump(INFO, open(os.path.join(out, 'fills.json'), 'w'), indent=1)
print(len(INFO), 'fills;', sum(v['kind'] == 'indexed' for v in INFO.values()), 'indexed')
