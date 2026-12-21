# overlays of maps B, C and D of SIM 2026-19 at full size: classes at 70 % on land, the lowest clear
import numpy as np, os
from PIL import Image
G = np.load('ground.npz')
EB = [0, 0.001, 0.003, 0.01, 0.03, 0.1, 9]; EC = ['#ffffff', '#fde3c8', '#f9c08e', '#f08a5d', '#d3473c', '#8c1d2e']
UB = [0, 1, 3, 10, 30, 100, 1e9]; UC = ['#ffffff', '#efe3f0', '#d4b9da', '#c994c7', '#df65b0', '#ae0d4f']
QB = [0, 0.001, 0.003, 0.01, 0.03, 0.1, 9]; QC = ['#ffffff', '#deebf7', '#9ecae1', '#6baed6', '#3182bd', '#08519c']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
for key, bnd, cols, png in (('eq_landslide', EB, EC, 'eurth_earthquake_landslides_overlay.png'), ('subsidence', UB, UC, 'eurth_subsidence_overlay.png'),
                            ('liquefaction', QB, QC, 'eurth_liquefaction_overlay.png')):
    cls = np.clip(np.digitize(G[key], bnd[1:-1]), 0, len(cols) - 1); cls = np.repeat(np.repeat(cls, 2, 0), 2, 1)
    rg = np.zeros(cls.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[cls]; rg[..., 3] = np.where(cls >= 1, 178, 0)
    os.makedirs(f'layers_gf_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_gf_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
