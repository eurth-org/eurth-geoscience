# overlays of maps B and C of SIM 2026-32 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('hydropower.npz'); BZ = np.load('basins.npz')
BCC = ['#eef3f8', '#c6dbef', '#9ecae1', '#6baed6', '#3182bd', '#08519c']; BB_ = [0, 10, 25, 50, 100, 200, 1e6]
PCC = ['#fdd49e', '#fc8d59', '#b30000']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
for key, cls, msk, cols, png in (('basins', np.digitize(G['btech'], BB_[1:-1]), BZ['basin'] > 0, BCC, 'eurth_hydropower_basins_overlay.png'),
                                ('pumped', np.clip(G['ps'].astype(int) - 1, 0, 2), G['ps'] > 0, PCC, 'eurth_pumped_storage_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_hp_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_hp_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
