# overlays of maps B, C and D of SIM 2026-25 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('bathy.npz')
GEC = ['#cfeefa', '#9fd3ea', '#7fb9d9', '#5b8fbf', '#c9c4e6', '#e8a07a', '#e7d27d', '#b5562f', '#2b2b6e']
GRB_ = [0, 0.25, 0.5, 1, 2, 5, 90]; GRC_ = ['#f7fbff', '#d0e1f2', '#94c4df', '#4a98c9', '#1764ab', '#08306b']
RSB_ = [-5000, -1000, -500, -200, 200, 500, 1000, 5000]; RSC_ = ['#2166ac', '#67a9cf', '#d1e5f0', '#f7f7f7', '#fddbc7', '#ef8a62', '#b2182b']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
sea = G['zone'] >= 0; res = G['res'].astype(np.float32)
for key, cls, msk, cols, png in (('geo', G['geo'].astype(int), G['geo'] >= 0, GEC, 'eurth_seafloor_provinces_overlay.png'),
                                ('grad', np.digitize(G['grad']/100, GRB_[1:-1]), sea, GRC_, 'eurth_seafloor_gradient_overlay.png'),
                                ('res', np.digitize(res, RSB_[1:-1]), sea & (res > -30000), RSC_, 'eurth_residual_depth_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_bathy_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_bathy_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
