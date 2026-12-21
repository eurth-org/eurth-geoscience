# overlays of maps B, C and D of SIM 2026-22 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('glacial.npz')
TB_ = [0, 500, 1000, 2000, 3000, 1e9]; TC_ = ['#e8f1fa', '#c3dbef', '#8fbbe0', '#4f8fc7', '#1f5c99']
GIC = ['#e7f0e8', '#9cc5a1', '#2f7f53']
AB_ = [0, 0.5, 1, 2, 3, 1e9]; AC_ = ['#fde9d9', '#f7c19c', '#ee8d5a', '#d55a2c', '#9b2f12']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
for key, cls, msk, cols, png in (('lgm_thk', np.digitize(G['lgm_thk'], TB_[1:-1]), G['lgm_ice'], TC_, 'eurth_lgm_ice_thickness_overlay.png'),
                                ('ground_ice', np.maximum(G['ground_ice'].astype(int) - 1, 0), G['ground_ice'] > 0, GIC, 'eurth_ground_ice_overlay.png'),
                                ('active_layer', np.digitize(G['active_layer'], AB_[1:-1]), G['permafrost'] > 0, AC_, 'eurth_active_layer_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_gl_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_gl_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
