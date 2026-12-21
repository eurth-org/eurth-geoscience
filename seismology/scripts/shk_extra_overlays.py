# overlays of maps B, C and D: the colour classes at 70 %, the lowest class clear
import numpy as np, os
from scipy import ndimage as ndi
from PIL import Image
G = np.load('shaking.npz')
COLS = ['#ffffff', '#dceef6', '#b3dae9', '#8cc7c4', '#b9de95', '#eef08c', '#f9d35e', '#f7a643', '#ec6d2b', '#d23a22', '#a01c1c', '#62101a']
PB = [0, 0.02, 0.04, 0.08, 0.12, 0.16, 0.24, 0.32, 0.40, 0.60, 0.80, 1.00, 10]
SB = [0, 0.04, 0.08, 0.16, 0.24, 0.32, 0.48, 0.64, 0.80, 1.20, 1.60, 2.00, 10]
RGB = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in COLS], np.uint8)
OH, OW = 4000, 8000
def up8(A):
    a = np.log(np.maximum(A, 1e-4)); a = np.concatenate([a[:, -2:], a, a[:, :2]], 1)
    z = ndi.zoom(a, (OH/A.shape[0], OW/A.shape[1]), order=3, mode='nearest'); off = int(round(2*OW/A.shape[1]))
    return np.exp(z[:OH, off:off + OW])
for key, bnd, png in (('pga475', PB, 'eurth_expected_shaking_pga475_overlay.png'), ('sa02_2475', SB, 'eurth_expected_shaking_sa02_overlay.png'),
                      ('sa10_2475', SB, 'eurth_expected_shaking_sa10_overlay.png')):
    v = up8(G[key]); cls = np.clip(np.digitize(v, bnd) - 1, 0, 11)
    rg = np.zeros((OH, OW, 4), np.uint8); rg[..., :3] = RGB[cls]; rg[..., 3] = np.where(cls >= 1, 178, 0)
    os.makedirs(f'layers_shk_{key}', exist_ok=True)
    Image.fromarray(rg).save(f'layers_shk_{key}/heat_overlay.png'); Image.fromarray(rg).save(png)
    print(png)
