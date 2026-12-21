# overlays of maps B, C and D of SIM 2026-21 at full size, 70 % on land, the lowest class clear
import numpy as np, os, json
from PIL import Image
G = np.load('surficial.npz'); J = json.load(open('surficial.json'))
KC = ['#3e8ed0', '#8fbde3', '#d9a3d8', '#c0504d']
DBB = [0, 1, 3, 10, 30, 100, 1e9]; DBC = ['#ffffff', '#f6e8c3', '#dfc27d', '#bf812d', '#8c510a', '#543005']
QB = [0, 1, 10, 30, 60, 100, 1e9]; QC = ['#ffffff', '#e5f5e0', '#a1d99b', '#74c476', '#31a354', '#006d2c']
def rgb(cols): return np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], np.uint8)
up = lambda a: np.repeat(np.repeat(a, 2, 0), 2, 1)
k = up(G['karst']); rg = np.zeros(k.shape + (4,), np.uint8); m = k > 0; rg[m, :3] = rgb(KC)[k[m] - 1]; rg[..., 3] = np.where(m, 190, 0)
os.makedirs('layers_sf_karst', exist_ok=True); Image.fromarray(rg).save('layers_sf_karst/heat_overlay.png')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig = plt.figure(figsize=(40, 20), dpi=200); ax = fig.add_axes([0, 0, 1, 1]); ax.axis('off')
for c in J['caves']:
    ax.plot(2*c['x'], 2*c['y'], marker='o', ms=9, mfc='#222222', mec='white', mew=1.5)
    ax.text(2*c['x'] + 14, 2*c['y'] - 12, c['name'], fontsize=11, color='#111111', fontweight='bold')
ax.set_xlim(0, 8000); ax.set_ylim(4000, 0); fig.savefig('layers_sf_karst/caves.png', dpi=200, transparent=True); plt.close(fig)
im = Image.open('layers_sf_karst/heat_overlay.png').convert('RGBA'); im.alpha_composite(Image.open('layers_sf_karst/caves.png').convert('RGBA')); im.save('eurth_karst_caves_overlay.png')
for key, bnd, cols, png in (('depth_bedrock', DBB, DBC, 'eurth_depth_to_bedrock_overlay.png'), ('quat', QB, QC, 'eurth_quaternary_thickness_overlay.png')):
    cls = up(np.clip(np.digitize(G[key], bnd[1:-1]), 0, len(cols) - 1)); land = up(G['units'] > 0) & (up(G['units']) != 12)
    rg = np.zeros(cls.shape + (4,), np.uint8); rg[..., :3] = rgb(cols)[cls]; rg[..., 3] = np.where(land & (cls >= 1), 178, 0)
    os.makedirs(f'layers_sf_{key}', exist_ok=True); Image.fromarray(rg).save(f'layers_sf_{key}/heat_overlay.png'); Image.fromarray(rg).save(png)
print('ok')
