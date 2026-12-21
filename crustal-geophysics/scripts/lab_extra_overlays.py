# overlays of maps B, C and D of SIM 2026-24 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('lab.npz')
MB_ = [0, 25, 50, 100, 150, 200, 400]; MC_ = ['#f7fcf5', '#c7e9c0', '#74c476', '#31a354', '#006d2c', '#00441b']
TB_ = [0, 10, 20, 40, 60, 80, 200]; TC_ = ['#fcfbfd', '#dadaeb', '#bcbddc', '#9e9ac8', '#756bb1', '#54278f']
HB_ = [0, 800, 1000, 1200, 1300, 1400, 2000]; HC_ = ['#fff5eb', '#fdd0a2', '#fd8d3c', '#e6550d', '#a63603', '#5a1a02']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
for key, A, B, cols, png in (('mantle', G['mantle'], MB_, MC_, 'eurth_lithospheric_mantle_overlay.png'),
                             ('te', G['te'], TB_, TC_, 'eurth_elastic_thickness_overlay.png'),
                             ('t100', G['t100'], HB_, HC_, 'eurth_temperature_100km_overlay.png')):
    c = up(np.clip(np.digitize(A, B[1:-1]), 0, len(cols) - 1))
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = 178
    os.makedirs(f'layers_lab_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_lab_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
