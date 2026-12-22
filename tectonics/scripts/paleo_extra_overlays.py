# overlays of maps B, C and D of SIM 2026-26 (300, 100 and 50 Ma) at full size (70 %), the deep ocean clear
import numpy as np, os
from PIL import Image
G = np.load('paleo.npz')
PC = ['#5b86b5', '#b3dcef', '#a9c77e', '#dccb92', '#a5704a', '#ffffff']
rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in PC], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
for t in (300, 100, 50):
    c = up(G[f'c{t}']); rg = np.zeros(c.shape + (4,), np.uint8); rg[..., :3] = rgb[c]; rg[..., 3] = np.where(c > 0, 178, 0)
    os.makedirs(f'layers_paleo_{t}', exist_ok=True); Image.fromarray(rg).save(f'layers_paleo_{t}/heat_overlay.png'); Image.fromarray(rg).save(f'eurth_palaeogeography_{t}ma_overlay.png'); print(t)
