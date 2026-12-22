# overlays of maps B, C and D of SIM 2026-30 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('landcover.npz')
DB_ = [0, 1, 10, 50, 100, 250, 1000, 1e7]; DC_ = ['#fff7ec', '#fee8c8', '#fdd49e', '#fdbb84', '#fc8d59', '#e34a33', '#b30000']
HB_ = [0, 1, 4, 8, 12, 20, 51]; HC_ = ['#1a9850', '#91cf60', '#d9ef8b', '#fee08b', '#fc8d59', '#d73027']
TB_ = [0, 0.1, 0.3, 0.5, 0.7, 1.01]; TCc_ = ['#f7fcf5', '#c7e9c0', '#74c476', '#238b45', '#00441b']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
cov = G['cover']; land = (cov > 0) & (cov != 1) & (cov != 2)
for key, cls, msk, cols, png in (('dens', np.digitize(G['density'], DB_[1:-1]), land, DC_, 'eurth_population_density_overlay.png'),
                                ('foot', np.digitize(G['footprint']/10, HB_[1:-1]), land, HC_, 'eurth_human_footprint_overlay.png'),
                                ('tree', np.digitize(G['treecover'], TB_[1:-1]), land & (G['treecover'] >= 0), TCc_, 'eurth_forest_cover_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_lc_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_lc_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
