# overlays of maps B, C and D of SIM 2026-29 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('flood.npz')
TC_ = ['#4fa3d9', '#2e8b57', '#c0392b', '#f0b13b', '#d9822b', '#7b3fa0']
GB_ = [1, 2, 3, 5, 8, 15, 100]; GC_ = ['#fff5eb', '#fdd0a2', '#fdae6b', '#f16913', '#d94801', '#8c2d04']
SB_ = [0, 1.5, 2.5, 3.5, 5, 20]; SC_ = ['#ffffb2', '#fecc5c', '#fd8d3c', '#e31a1c', '#800026']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
ty = G['ftype'].astype(int); g = G['g100']/10; s = G['surge']/10
for key, cls, msk, cols, png in (('type', ty - 1, ty > 0, TC_, 'eurth_flood_cause_overlay.png'),
                                ('growth', np.digitize(g, GB_[1:-1]), g > 0, GC_, 'eurth_flood_growth_overlay.png'),
                                ('surge', np.digitize(s, SB_[1:-1]), s > 0, SC_, 'eurth_storm_surge_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_fl_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_fl_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
