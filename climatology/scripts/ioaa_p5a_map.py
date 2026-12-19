"""IOAA Climate Atlas of Eurth, Plate 5a: Koppen-Geiger classification 1991-2020 (1991-2020 normals)."""
import numpy as np, json, cv2
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, LinearSegmentedColormap
from matplotlib.patches import Rectangle
import matplotlib.patheffects as pe
from scipy import ndimage as ndi
from ioaa_layers import tag, mark, export
PANEL = ''
plt.rcParams['font.family'] = 'Fira Sans'
INK = '#1a1a1a'; NAVY = '#0a3566'
halo = [pe.withStroke(linewidth=1.6, foreground='white')]
KD = np.load('ioaa_koppen.npz'); KJ = json.load(open('ioaa_koppen.json')); KST = KJ['stats']
AG = KD['agree']
from classes import C as KC
K8 = np.load('cls3.npy')                                                  # map of record, full resolution (8000 x 4000)
PA = AG
H, W = PA.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
KCOL = np.array([c[2] for c in KC] + [(255, 255, 255)], np.uint8)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 5a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Climate classification, sheet 1 of 2", fontsize=9.5, color='#555', va='center', ha='right')
mark('header', fig)
# ---------- maps ----------
def frame(ax):
    ax.set_xlim(0, W); ax.set_ylim(H, 0)
    for lon in range(-180, 181, 30): tag(PANEL+'grid', ax.axvline((lon+180)/360*W, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
    for lat in range(-90, 91, 30): tag(PANEL+'grid', ax.axhline((90-lat)/180*H, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
    ax.set_xticks([(l+180)/360*W for l in range(-180, 181, 60)])
    ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 60)], fontsize=7.5, color='#333')
    ax.set_yticks([(90-l)/180*H for l in range(-90, 91, 30)])
    ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=7.5, color='#333')
    ax.tick_params(length=3, width=0.5, color='#333', direction='out')
    for s_ in ax.spines.values(): s_.set_linewidth(0.9)
    tag(PANEL+'coast', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.4, zorder=4))
    tag(PANEL+'frame', ax)
def iso(ax, F, levels, bold=None, fmt='%d', col='#262626'):
    Fs = cv2.resize(ndi.gaussian_filter(F, 5), (W//2, H//2), interpolation=cv2.INTER_AREA)
    xx = np.linspace(0, W, W//2); yy = np.linspace(0, H, H//2)
    cs = ax.contour(xx, yy, Fs, levels=levels, colors=col, linewidths=0.35, alpha=0.75, zorder=5); tag(PANEL+'iso', cs)
    lw = [bold] if bold is not None else []
    if lw: tag(PANEL+'iso', ax.contour(xx, yy, Fs, levels=lw, colors=col, linewidths=0.9, zorder=5))
    # label only the long lines, a few labels each
    for lev, col_ in zip(cs.levels, cs.collections if hasattr(cs, 'collections') else [None]*len(cs.levels)):
        pass
    segs = cs.allsegs
    for lev, ss in zip(cs.levels, segs):
        for sgm in ss:
            if len(sgm) < 350: continue
            for k in range(int(len(sgm)*(0.15 + 0.7*((lev*0.618) % 1))), len(sgm), 900)[:2]:
                x, y = sgm[k]; dx, dy = sgm[min(k+3, len(sgm)-1)] - sgm[max(k-3, 0)]
                ang = np.degrees(np.arctan2(-dy, dx)); ang = ang-180 if ang > 90 else (ang+180 if ang < -90 else ang)
                tag(PANEL+'labels', ax.text(x, y, fmt % lev, fontsize=4.8, color=col, rotation=ang, ha='center', va='center', zorder=6,
                        fontweight='bold' if lev == bold else 'normal', path_effects=[pe.withStroke(linewidth=2.2, foreground='white')]))
MW = 0.462; MH = MW*FW/FH/2










lat = 90 - (np.arange(H)+0.5)*180/H
H8, W8 = K8.shape
L8 = np.load('lv_new.npy') >= 1
# land cells without a class (the legend box and small lakes of the source map) take the nearest class, for display
_, (_iy, _ix) = ndi.distance_transform_edt(~(K8 >= 0), return_indices=True)
K8 = np.where(L8 & (K8 < 0), K8[_iy, _ix], K8)
rgb = KCOL[np.where(K8 >= 0, K8, len(KC))]
rgb[~L8] = (232, 240, 247)
# ---------- A. Koppen map ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(rgb, extent=(0, W, H, 0), interpolation='nearest', zorder=1))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. KÖPPEN–GEIGER CLIMATES, 1991–2020", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "classification of record; 30 classes (legend below)", fontsize=8, color='#555', va='bottom', ha='right')
# ---------- B. check ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
AGC = np.array([(0.91, 0.94, 0.97, 1), (0.40, 0.70, 0.40, 1), (0.99, 0.80, 0.35, 1), (0.84, 0.19, 0.15, 1)], np.float32)
img = AGC[AG]; img[LAND & (AG == 0)] = (0.80, 0.80, 0.80, 1)
tag('B_fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=1))
frame(ax)
fig.text(0.515, 0.575+MH+0.012, "B. CHECK AGAINST THE IOAA NORMALS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "class computed from Plates 1 and 2 compared with Map A", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.515, 0.548
for k, (t, c) in enumerate(((f"Same class ({KST['same']:.0f} % of land)", AGC[1]), (f"Same main climate, other subtype ({KST['same_main']:.0f} %)", AGC[2]),
                            (f"Other main climate ({KST['diff']:.0f} %)", AGC[3]))):
    xx_ = lx + (k % 2)*0.20; yy_ = ly - (k // 2)*0.014
    fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=c, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, yy_, t, fontsize=8, color='#333', va='center')
mark('legend', fig)
# ---------- C. legend with areas ----------
fig.text(0.045, 0.505, "C. CLIMATE CLASSES AND THEIR SHARE OF THE LAND", fontsize=11, fontweight='bold', color=INK)
groups = [('A', 'Tropical'), ('B', 'Arid'), ('C', 'Temperate'), ('D', 'Continental'), ('E', 'Polar')]
colx = [0.045, 0.245, 0.445]; y0 = 0.485; col = 0; y = y0
sh = KST['class_share']; gs = KST['group_share']
order = [g for g, _ in groups]
rows = []
for g, gn in groups:
    rows.append(('H', f"{g}  {gn.upper()}  {gs[g]:.1f} %", None))
    for c in KC:
        if c[0][0] == g: rows.append(('R', f"{c[0]}  {c[1]}", (c[2], sh[c[0]])))
per = int(np.ceil(len(rows)/3))
for k, (kind, t, extra) in enumerate(rows):
    x = colx[k // per]; yy_ = y0 - (k % per)*0.0128
    if kind == 'H':
        fig.text(x, yy_, t, fontsize=7.8, fontweight='bold', color=INK, va='center')
    else:
        colr, v = extra
        fig.add_artist(Rectangle((x, yy_-0.0045), 0.016, 0.009, transform=fig.transFigure, facecolor=np.array(colr)/255, edgecolor='#555', lw=0.3))
        fig.text(x+0.02, yy_, t, fontsize=7.2, color=INK, va='center')
        fig.text(x+0.19, yy_, f"{v:.1f} %", fontsize=7.2, color=INK, va='center', ha='right')
mark('profile', fig)
# ---------- D. notes on the check ----------
X1 = 0.045; y = 0.485 - per*0.0128 - 0.020
fig.add_artist(plt.Line2D([X1, 0.645], [y+0.010, y+0.010], transform=fig.transFigure, color=INK, lw=0.9))
fig.text(X1, y, "D. THE CHECK", fontsize=9.5, fontweight='bold', color=INK, va='top'); y -= 0.018
pairs = KST['diff_pairs']
names = {'A': 'tropical', 'B': 'arid', 'C': 'temperate', 'D': 'continental', 'E': 'polar'}
ptxt = "; ".join(f"{names[k[0]]} on the map, {names[k[-1]]} in the normals {v:.0f} %" for k, v in list(pairs.items())[:4])
_agr = (f"Main climate agrees on {KST['same'] + KST['same_main']:.0f} % of the land, the full class on {KST['same']:.0f} %. Where the main climate differs:\n{ptxt}.\n"
        if KST['diff'] >= 0.05 else f"Main climate and full class agree on {KST['same']:.1f} % of the land: every cell of the map meets the rules with the IOAA normals.\n")
fig.text(X1, y, _agr + 
         "The map is more continental than the energy-balance model alone (colder winters, warmer summers in the D climates):\n"
         "the temperatures of Plate 1 were corrected toward it and the precipitation plates follow it. The revision of 19 December 2026\n"
         "gave 0.9 % of the land the class its relief and latitude allow (extreme-cold plateaus, subtropical coasts, high mountains).\n"
         "Map A fills the legend box of the source map with the surrounding ice cap; the check covers it too.", fontsize=7.2, color='#444', va='top', linespacing=1.35)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 5a. Köppen–Geiger Classification\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Map A is the Köppen–Geiger map of Eurth,\n"
         "the classification of record. Map B checks it against the IOAA normals: the classes computed again from\n"
         "the monthly temperature of Plate 1 and precipitation of Plate 2b with the rules of Beck et al. (2018,\n"
         "2023; C/D boundary at 0 °C). Temperature and precipitation were made consistent with the map (revision\n"
         "of 19 December 2026, which settled its conflicts with relief and latitude). Land without a class in the\n"
         "source map (its legend box) takes the nearest class. Plate 5b (classification and vegetation) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ["Beck, H.E., and others, 2023, High-resolution (1 km) Köppen-Geiger maps for 1901–2099 based on\n   constrained CMIP6 projections: Scientific Data, v. 10, 724.",
           "IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.",
           "WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p."]:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0155
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 5a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa5a_sheet')
fig.savefig('ioaa_plate5a_koppen_1991_2020.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = KCOL[np.where(K8 >= 0, K8, len(KC))]; rg[..., 3] = np.where(L8 & (K8 >= 0), 178, 0)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa5a_koppen_overlay'); f2.savefig('ioaa_plate5a_koppen_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
im2 = img.copy(); im2[..., 3] = np.where(LAND & (AG > 0), 0.7, 0)
tag('fill', a2.imshow(im2, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa5a_check_overlay'); f2.savefig('ioaa_plate5a_check_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
