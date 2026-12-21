# overlays of maps B, C and D of SIM 2026-23 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('soils.npz')
SC_ = ['#e9e4dc', '#f1df9b', '#c8d97a', '#79b65a', '#2f7d3a']
SOB = [0, 50, 100, 150, 250, 500, 1e9]; SOC_ = ['#fbf2d5', '#e6cf96', '#c9a463', '#9a7240', '#6a4a29', '#3b2716']
MRC = ['#f3d98c', '#c9d77a', '#e8a37b', '#7fb4d8', '#2f6ea8', '#6fcfc2']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
o = G['orders']; soil = (o > 0) & (o < 13)
for key, cls, msk, cols, png in (('suit', G['suit'].astype(int), G['suit'] >= 1, SC_, 'eurth_agricultural_suitability_overlay.png'),
                                ('soc', np.digitize(G['soc'], SOB[1:-1]), soil, SOC_, 'eurth_soil_carbon_overlay.png'),
                                ('moisture', G['moisture'].astype(int), G['moisture'] >= 0, MRC, 'eurth_soil_moisture_regimes_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_so_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_so_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
