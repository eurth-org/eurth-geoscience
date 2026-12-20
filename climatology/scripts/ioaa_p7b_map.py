"""IOAA Climate Atlas of Eurth, Plate 7b: drought."""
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
DD = np.load('ioaa_drought.npz'); DJ = json.load(open('ioaa_drought.json')); DS = DJ['stats']
FREQ = DD['freq']; WB = DD['wb']; COLD = DD['cold']
from classes import C as KC
K8 = np.load('cls3.npy')                                                  # map of record, full resolution (8000 x 4000)
H, W = FREQ.shape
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 7b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Aridity and drought, sheet 2 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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










H8, W8 = 4000, 8000
L8 = np.load('lv_new.npy') >= 1
def up(A):
    A = np.where(LAND, A, ndi.grey_dilation(np.where(LAND, A, -1e9), size=3))
    A = np.where(A < -1e8, 0, A)
    return cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
F8 = up(FREQ); WB8 = up(WB); C8 = cv2.resize(COLD.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR) > 0.5
SEA = np.array([232, 240, 247], np.uint8); COLDC = np.array([238, 240, 242], np.uint8)
FB = [0, 1, 3, 10, 20, 35, 101]
FCOL = np.array([(250, 246, 214), (248, 222, 150), (244, 178, 92), (226, 120, 52), (186, 58, 30), (110, 22, 18)], np.uint8)
fi = np.digitize(F8, FB[1:-1])
imgA = np.where(L8[..., None], FCOL[fi], SEA); imgA[L8 & C8] = COLDC
WBB = [-1e9, -1500, -1000, -600, -300, -100, 0, 250, 500, 1000, 2000, 1e9]
WCOL = np.array([(120, 50, 20), (168, 84, 34), (206, 128, 60), (232, 176, 104), (246, 220, 160), (250, 240, 210),
                 (214, 234, 236), (166, 210, 222), (110, 176, 206), (56, 128, 186), (24, 74, 140)], np.uint8)
wi = np.digitize(WB8, WBB[1:-1])
imgB = np.where(L8[..., None], WCOL[wi], SEA); imgB[L8 & C8] = COLDC
# ---------- A. frequency of severe droughts ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(imgA, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. FREQUENCY OF SEVERE DROUGHTS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "years per century with less than 60 % of the normal precipitation", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.030, 0.548
labs = ['Fewer than 1', '1–3', '3–10', '10–20', '20–35', '35 or more']
for k, t in enumerate(labs + ['Cold lands and ice']):
    xx_ = lx + (k % 4)*0.118; yy_ = ly - (k // 4)*0.014
    c = FCOL[k] if k < 6 else COLDC
    fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=c/255, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, yy_, t + (' per century' if k == 0 else ''), fontsize=7.6, color='#333', va='center')
# ---------- B. water balance ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(imgB, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
fig.text(0.515, 0.575+MH+0.012, "B. ANNUAL WATER BALANCE", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "precipitation minus potential evapotranspiration, mm per year", fontsize=8, color='#555', va='bottom', ha='right')
cb = fig.add_axes([0.540, 0.540, 0.40, 0.010])
from matplotlib.colors import ListedColormap, BoundaryNorm
edges = [-2000, -1500, -1000, -600, -300, -100, 0, 250, 500, 1000, 2000, 3000]
cbar = matplotlib.colorbar.ColorbarBase(cb, cmap=ListedColormap(WCOL/255), norm=BoundaryNorm(edges, len(WCOL)), orientation='horizontal', spacing='uniform', ticks=edges[1:-1])
cbar.ax.tick_params(labelsize=7, length=2); cbar.outline.set_linewidth(0.5)
fig.text(0.540, 0.556, "deficit", fontsize=7.6, color='#7a3a12', va='center'); fig.text(0.94, 0.556, "surplus", fontsize=7.6, color='#184a8c', va='center', ha='right')
fig.text(0.74, 0.528, f"Surplus on {DS['surplus_pct']:.0f} % of the land (cold lands and ice excluded)", fontsize=7.2, color='#555', ha='center', va='top')
mark('legend', fig)
# ---------- C. drought scale ----------
X1 = 0.045; y = 0.505
fig.text(X1, y, "C. DROUGHT SCALE FOR BULLETINS (IONIAN DROUGHT MONITOR STYLE)", fontsize=11, fontweight='bold', color=INK); y -= 0.024
SC = DS['scale']; TB = DS['table']
cx = [X1, X1+0.21, X1+0.255] + [X1+0.315 + i*0.062 for i in range(5)] + [X1+0.66]
hdr = ["Climate (Köppen)", "Normal, mm", "Variability"] + [f"{s['code']}" for s in SC] + ["Severe / century"]
for x_, t in zip(cx, hdr):
    fig.text(x_, y, t, fontsize=7.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.012
sub = ["", "", "(CV)"] + [f"{s['name'].split()[0]}" for s in SC] + ["(< 60 %)"]
for x_, t in zip(cx, sub):
    fig.text(x_, y, t, fontsize=6.6, color='#555', va='center', ha='left' if x_ == X1 else 'right')
y -= 0.010
sub2 = ["", "", ""] + [f"≤ {s['pctile']}th pct, SPEI ≤ {s['spei']:.1f}" for s in SC] + [""]
for x_, t in zip(cx, sub2):
    fig.text(x_, y, t, fontsize=5.6, color='#555', va='center', ha='left' if x_ == X1 else 'right')
y -= 0.006; fig.add_artist(plt.Line2D([X1, X1+0.66], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.010
for t in TB:
    vals = [t['group'], f"{t['p_normal']:,.0f}", f"{t['cv']:.0f} %"] + [f"{v:.0f} %" for v in t['pct']] + [f"{t['freq']:.1f}"]
    for x_, v in zip(cx, vals):
        fig.text(x_, y, v, fontsize=7.4, color=INK, va='center', ha='left' if x_ == X1 else 'right')
    y -= 0.0125
fig.add_artist(plt.Line2D([X1, X1+0.66], [y+0.006, y+0.006], transform=fig.transFigure, color=INK, lw=0.4))
fig.text(X1, y-0.002, "Each D column: the share of the normal 12-month precipitation below which that level begins (median of the climate). For a bulletin: take the\n"
         "climate of the place, compare the rain of the last 12 months with the table (D0 abnormally dry, D1 moderate, D2 severe, D3 extreme, D4 exceptional).\n"
         "D2 comes back about once in 10 years, D3 once in 20, D4 once in 50, in every climate; what differs is how deep the shortfall must be.",
         fontsize=6.8, color='#444', va='top', linespacing=1.4)
y -= 0.050
mark('table', fig)
# ---------- D. nations ----------
fig.text(X1, y, "D. NATIONS", fontsize=9.5, fontweight='bold', color=INK, va='top'); y -= 0.020
fig.text(X1, y, "Most frequent severe droughts (per century)", fontsize=7.8, fontweight='bold', color=INK, va='center')
fig.text(X1+0.36, y, "Largest annual water deficit (mm)", fontsize=7.8, fontweight='bold', color=INK, va='center'); y -= 0.014
for k in range(6):
    for j, (lst, fmt) in enumerate(((DS['nations_freq'], lambda d: f"{d['freq']:.0f}"), (DS['nations_deficit'], lambda d: f"{d['wb']:,.0f}"))):
        for col in range(2):
            d = lst[k + col*6]; x_ = X1 + j*0.36 + col*0.165
            fig.text(x_, y, f"{k+1+col*6:>2}  {d['name']}", fontsize=7.2, color=INK, va='center')
            fig.text(x_+0.13, y, fmt(d), fontsize=7.2, color=INK, va='center', ha='right')
    y -= 0.0115
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 7b. Drought\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. The year-to-year variation of the rains falls with\n"
         "their amount, as on the Earth (coefficient of variation 60 % at 100 mm, 28 % at 500 mm, 15 % at 2,000 mm),\n"
         "and rises where they fall in one season (seasonality of Plate 2b). Annual totals follow a gamma distribution\n"
         "(as for the SPI and SPEI). A severe drought year has less than 60 % of the normal precipitation. Water\n"
         f"balance: precipitation (Plate 2a) minus Thornthwaite PET (Plate 7a). Land mean: {DS['freq_land']:.0f} severe drought years per\n"
         "century. Plate 7a (aridity) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['McKee-Mori, T.B., Doesken, N.J., and Kleist, J., 1993, The relationship of drought\n   frequency and duration to time scales: 8th Conference on Applied Climatology, IMS, p.\n   179–184.',
           'Vicenti-Serrano, S.M., Beguería, S., and López-Moreno, J.I., 2010, A multiscalar drought index\n   sensitive to global warming, the SPEI: Journal of Climate of Ionio, v. 23, p. 1696–1718.',
           'Svoboda-Kato, M., and others, 2002, The Drought Monitor: Bulletin of the Ionian\n   Meteorological Society, v. 83, p. 1181–1190.',
           'Nicolosi, S.E., 1980, The nature of rainfall fluctuations in subtropical Azania: Monthly\n   Weather Review of Ionio, v. 108, p. 473–487.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 7b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa7b_sheet')
fig.savefig('ioaa_plate7b_drought.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
for key, img in (('frequency', imgA), ('balance', imgB)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = np.where(L8 & ~C8, 178, 0)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa7b_{key}_overlay'); f2.savefig(f'ioaa_plate7b_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
