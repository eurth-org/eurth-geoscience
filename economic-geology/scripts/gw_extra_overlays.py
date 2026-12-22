# overlays of maps B, C and D of the joint map 2026-1 at full size (70 %)
import numpy as np, os, json
from PIL import Image
G = np.load('gw.npz')
RB2_ = [0, 2, 20, 100, 300, 2000]; RC2_ = ['#f2f2f2', '#c9e2f2', '#8cc2e4', '#4895cc', '#1c5d9e']
PCB_ = [0, 500, 1000, 2500, 5000, 10000, 1e9]; PCC_ = ['#b2182b', '#ef8a62', '#fddbc7', '#d1e5f0', '#67a9cf', '#2166ac']
TPAL = ['#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00', '#a65628', '#f781bf', '#1b9e77', '#d95f02', '#7570b3', '#e7298a', '#66a61e', '#e6ab02', '#a6761d', '#1f78b4', '#b2df8a', '#fb9a99']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
land = G['rclass'] >= 0; pc = G['percap']; tb = G['trans']
for key, cls, msk, cols, png in (('rech', np.digitize(G['recharge'], RB2_[1:-1]), land, RC2_, 'eurth_groundwater_recharge_overlay.png'),
                                ('percap', np.digitize(np.nan_to_num(pc), PCB_[1:-1]), land & ~np.isnan(pc), PCC_, 'eurth_groundwater_per_person_overlay.png'),
                                ('trans', (tb - 1) % len(TPAL), tb > 0, TPAL, 'eurth_transboundary_aquifers_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_gw_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_gw_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
