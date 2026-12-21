# overlays of maps B, C and D of SIM 2026-17b: classes at 70 % on land
import numpy as np, os
from PIL import Image
S = np.load('site.npz')
VSB = [0, 180, 240, 300, 360, 490, 620, 760, 1500, 1e9]
VSC = ['#6a1b9a', '#3f51b5', '#2e86c1', '#4fb3bf', '#8fce8a', '#e3e37a', '#f2b45a', '#d9733f', '#9c3b2c']
FB = [0, 0.85, 0.95, 1.05, 1.2, 1.4, 1.7, 2.1, 9]
FC = ['#3b6fb6', '#9cc3e4', '#f2f2f2', '#fde0a1', '#f9b25a', '#ec7a2c', '#cf3e1f', '#8f1717']
PCOLS = ['#ffffff', '#dceef6', '#b3dae9', '#8cc7c4', '#b9de95', '#eef08c', '#f9d35e', '#f7a643', '#ec6d2b', '#d23a22', '#a01c1c', '#62101a']
PB = [0, 0.02, 0.04, 0.08, 0.12, 0.16, 0.24, 0.32, 0.40, 0.60, 0.80, 1.00, 10]
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
for key, bnd, cols, png in (('vs30', VSB, VSC, 'eurth_site_vs30_overlay.png'), ('fpga', FB, FC, 'eurth_site_amplification_overlay.png'),
                            ('surf', PB, PCOLS, 'eurth_site_surface_pga_overlay.png')):
    v = S[key]; cls = np.clip(np.digitize(v, bnd[1:-1]), 0, len(cols) - 1)
    cls = np.repeat(np.repeat(cls, 2, 0), 2, 1); land = np.repeat(np.repeat(v > 0, 2, 0), 2, 1)
    rg = np.zeros(cls.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[cls]; rg[..., 3] = np.where(land, 178, 0)
    os.makedirs(f'layers_flt_{key}', exist_ok=True)
    Image.fromarray(rg).save(f'layers_flt_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
