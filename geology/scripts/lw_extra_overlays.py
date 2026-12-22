# overlays of maps B, C and D of SIM 2026-28 at full size (70 %)
import numpy as np, os, json, cv2
from PIL import Image
G = np.load('lakes.npz'); J = json.load(open('lakes.json'))
FB_ = [0, 0.02, 0.05, 0.1, 0.2, 0.4, 1.01]; FC_ = ['#f7fcf0', '#d8f0c8', '#a8dcb5', '#66c2a4', '#2a9d77', '#00663f']
PB_ = [0, 5, 20, 50, 100, 5000]; PCc_ = ['#f6eddc', '#d8b98a', '#a77e4b', '#6b4a24', '#3a2410']
OC_ = ['#1f4e9e', '#4fb0e8', '#c2392b', '#e3a33a', '#7c63b8', '#2ba39a', '#888888']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
H, W = G['wetland'].shape
fr = G['frac']; pc = G['peat_c'].astype(np.float32)
a = np.cos(np.radians(90 - (np.arange(H) + 0.5)/H*180))[:, None]*np.ones((1, W), np.float32); land = fr >= 0
c = 44; pcc = cv2.resize(cv2.resize(pc*a, (W//c, H//c), interpolation=cv2.INTER_AREA)/np.maximum(cv2.resize(land*a, (W//c, H//c), interpolation=cv2.INTER_AREA), 1e-6), (W, H), interpolation=cv2.INTER_NEAREST)
org = G['origin'].astype(int)
for key, cls, msk, cols, png in (('frac', np.digitize(fr, FB_[1:-1]), land, FC_, 'eurth_wetland_share_overlay.png'),
                                ('peat', np.digitize(pcc, PB_[1:-1]), land & (pcc > 0.5), PCc_, 'eurth_peatland_carbon_overlay.png'),
                                ('origin', org - 1, org > 0, OC_, 'eurth_lake_origin_overlay.png')):
    cc = up(np.clip(cls, 0, len(cols) - 1)); m = up(msk)
    rg = np.zeros(cc.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[cc]; rg[..., 3] = np.where(m, 178 if key != 'origin' else 230, 0)
    os.makedirs(f'layers_lw_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_lw_{key}/heat_overlay.png'); Image.fromarray(rg).save(png); print(png)
