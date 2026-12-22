# overlays of maps B, C and D of SIM 2026-31 at full size (70 %)
import numpy as np, os
from PIL import Image
G = np.load('multihazard.npz')
NCC = ['#f2f0f7', '#cbc9e2', '#9e9ac8', '#756bb1', '#54278f']
HCC = ['#7b3294', '#d7301f', '#2c7fb8', '#41ab5d', '#1d4f9c', '#a6611a']
EB_ = [0, 1, 10, 50, 200, 1000, 1e7]; ECC = ['#fee5d9', '#fcbba1', '#fc9272', '#fb6a4a', '#de2d26', '#a50f15']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
mhi = G['mhi']/10; land = mhi > 0
D = np.load('landcover.npz')['density'].astype(np.float32)
for key, cls, msk, cols, png in (('nhigh', np.clip(G['nhigh'].astype(int), 0, 4), land, NCC, 'eurth_number_of_hazards_overlay.png'),
                                ('dominant', G['dominant'].astype(int) - 1, G['dominant'] > 0, HCC, 'eurth_main_hazard_overlay.png'),
                                ('exposed', np.digitize(D, EB_[1:-1]), land & (mhi >= 4), ECC, 'eurth_people_exposed_overlay.png')):
    c = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[c]; rg[..., 3] = np.where(m, 178, 0)
    os.makedirs(f'layers_mh_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_mh_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
