# overlays of maps B, C and D of SIM 2026-27 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('basins.npz')
RUB_ = [0, 10, 50, 150, 300, 600, 1000, 5000]; RUC_ = ['#fff7e6', '#fde3b5', '#e8f1c4', '#bfe0c9', '#86c6d3', '#4b9ac4', '#1f5c9c']
REC_ = ['#2f5aa8', '#7fb3e6', '#a8d08d', '#3f9a5a', '#e07b39', '#c9a227', '#e9e0cf']
DRC_ = ['#8dd3c7', '#ffffb3', '#bebada', '#fb8072', '#80b1d3', '#fdb462', '#d9d9d9']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
land = ~G['sink'] & (G['drain'] >= 0)
reg = G['regime'].astype(int); dr = G['drain'].astype(int)
for key, cls, msk, cols, png in (('runoff', np.digitize(G['runoff'], RUB_[1:-1]), G['drain'] > 0, RUC_, 'eurth_runoff_overlay.png'),
                                ('regime', reg - 1, reg > 0, REC_, 'eurth_river_regimes_overlay.png'),
                                ('drain', dr - 1, dr > 0, DRC_, 'eurth_ocean_drainage_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_bas_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_bas_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
