# overlay of map B of SIM 2026-18: ash at cruise altitude (70 %) and the modelled air routes
import numpy as np, json, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import ndimage as ndi
from PIL import Image
Z = np.load('volchaz.npz'); J = json.load(open('volchaz.json'))
DB = [0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 10]
DC = ['#ffffff', '#ece7f2', '#d0d1e6', '#a6bddb', '#74a9cf', '#3690c0', '#0570b0', '#034e7b']
A = Z['aloft']; z = ndi.zoom(np.concatenate([A[:, -2:], A, A[:, :2]], 1), 4, order=1)[:4000, 8:8008]
cls = np.clip(np.digitize(z, DB[1:-1]), 0, len(DC) - 1)
rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in DC], np.uint8)
rg = np.zeros((4000, 8000, 4), np.uint8); rg[..., :3] = rgb[cls]; rg[..., 3] = np.where(cls >= 1, 178, 0)
os.makedirs('layers_vh_aloft', exist_ok=True); Image.fromarray(rg).save('layers_vh_aloft/heat_overlay.png')
fig = plt.figure(figsize=(40, 20), dpi=200); ax = fig.add_axes([0, 0, 1, 1]); ax.axis('off')
for r in sorted(J['routes'], key=lambda r: r['days']):
    q = np.array(r['pts'])*2; hot = r['days'] >= 0.1
    for sh in (-8000, 0, 8000): ax.plot(q[:, 0] + sh, q[:, 1], color='#b2182b' if hot else '#555555', lw=2.4 if hot else 1.0, alpha=0.95 if hot else 0.7)
ax.set_xlim(0, 8000); ax.set_ylim(4000, 0); fig.savefig('layers_vh_aloft/routes.png', dpi=200, transparent=True); plt.close(fig)
im = Image.open('layers_vh_aloft/heat_overlay.png').convert('RGBA'); im.alpha_composite(Image.open('layers_vh_aloft/routes.png').convert('RGBA'))
im.save('eurth_volcanic_ash_aviation_overlay.png'); print('eurth_volcanic_ash_aviation_overlay.png')
