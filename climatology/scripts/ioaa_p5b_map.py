"""IOAA Climate Atlas of Eurth, Plate 5b: Koppen-Geiger main groups and transitions with +2 C."""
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
GD = np.load('ioaa_groups.npz'); GJ = json.load(open('ioaa_groups.json')); GS = GJ['stats']; CATS = GJ['cats']
TR = GD['tr']
from classes import C as KC
K8 = np.load('cls3.npy')                                                  # map of record, full resolution (8000 x 4000)
H, W = TR.shape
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 5b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Climate classification, sheet 2 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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
_, (_iy, _ix) = ndi.distance_transform_edt(~(K8 >= 0), return_indices=True)
K8 = np.where(L8 & (K8 < 0), K8[_iy, _ix], K8)
GI = np.array(['ABCDE'.index(c[0][0]) for c in KC] + [5], np.int8)
G8 = np.where(L8 & (K8 >= 0), GI[np.where(K8 >= 0, K8, len(KC))], 5)            # main group, full resolution
GNAME = ['Tropical', 'Arid', 'Temperate', 'Continental', 'Polar']
GCOL = np.array([(38, 84, 214), (232, 158, 52), (64, 168, 78), (44, 170, 196), (166, 172, 180), (232, 240, 247)], np.uint8)
pale = (GCOL.astype(float)*0.35 + 255*0.65).astype(np.uint8); pale[5] = (232, 240, 247)
TCOL = {1: (0, 112, 128), 2: (24, 120, 40), 3: (20, 50, 190), 4: (214, 64, 20), 5: (130, 190, 60)}
# transition belts on the full grid: smoothed vote of each category (no grid steps)
TR8 = np.zeros((H8, W8), np.int8); best = np.zeros((H8, W8), np.float32)
for c_ in TCOL:
    if not (TR == c_).any(): continue
    v = cv2.resize(cv2.GaussianBlur((TR == c_).astype(np.float32), (0, 0), 0.8), (W8, H8), interpolation=cv2.INTER_LINEAR)
    sel = (v > 0.5) & (v > best); TR8[sel] = c_; best[sel] = v[sel]
TR8[~L8] = 0
def bnd(G):
    e = np.zeros(G.shape, bool)
    e[:, 1:] |= (G[:, 1:] != G[:, :-1]) & (G[:, 1:] < 5) & (G[:, :-1] < 5)
    e[1:, :] |= (G[1:, :] != G[:-1, :]) & (G[1:, :] < 5) & (G[:-1, :] < 5)
    return e
# ---------- A. main groups ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(GCOL[G8], extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
e8 = cv2.dilate(bnd(G8).astype(np.uint8), np.ones((3, 3), np.uint8)) > 0
ln = np.zeros((H8, W8, 4), np.uint8); ln[e8] = (30, 30, 30, 200)
tag('A_bnd', ax.imshow(ln, extent=(0, W, H, 0), interpolation='antialiased', zorder=2))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. MAIN CLIMATE GROUPS, 1991–2020", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "the five Köppen–Geiger groups of Plate 5a", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.030, 0.548
for k, gname in enumerate(GNAME):
    xx_ = lx + k*0.092
    fig.add_artist(Rectangle((xx_, ly-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=GCOL[k]/255, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, ly, f"{'ABCDE'[k]}  {gname}", fontsize=8, color='#333', va='center')
# ---------- B. transitions ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(pale[G8], extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
tb = np.zeros((H8, W8, 4), np.uint8)
for c_, col_ in TCOL.items(): tb[TR8 == c_] = (*col_, 255)
tag('B_belt', ax.imshow(tb, extent=(0, W, H, 0), interpolation='antialiased', zorder=2))
frame(ax)
fig.text(0.515, 0.575+MH+0.012, "B. TRANSITION BELTS WITH +2 °C OF GLOBAL WARMING", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "land whose main group would change; see Plate 12", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.515, 0.548
T_ = GS['transitions']
for k, (c_, short, desc) in enumerate([c for c in CATS if T_[c[1]]['pct'] > 0.05]):
    xx_ = lx + (k % 2)*0.235; yy_ = ly - (k // 2)*0.014
    fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=np.array(TCOL[c_])/255, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, yy_, f"{short}  {desc.split(':')[0]}  ({T_[short]['pct']:.1f} % of land)", fontsize=8, color='#333', va='center')
mark('legend', fig)
# ---------- C. table ----------
X1 = 0.045; y = 0.505
fig.text(X1, y, "C. MAIN GROUPS NOW AND WITH +2 °C", fontsize=11, fontweight='bold', color=INK); y -= 0.024
cols = [X1, X1+0.16, X1+0.25, X1+0.34, X1+0.43]
for x_, t in zip(cols, ["Group", "1991–2020", "+2 °C", "Change", ""]):
    fig.text(x_, y, t, fontsize=8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.006; fig.add_artist(plt.Line2D([X1, X1+0.36], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.010
for k, g in enumerate('ABCDE'):
    a0, a1 = GS['group_now'][g], GS['group_2c'][g]
    fig.add_artist(Rectangle((X1, y-0.004), 0.012, 0.008, transform=fig.transFigure, facecolor=GCOL[k]/255, edgecolor='#555', lw=0.3))
    fig.text(X1+0.017, y, f"{g}  {GNAME[k]}", fontsize=7.8, color=INK, va='center')
    fig.text(cols[1], y, f"{a0:.1f} %", fontsize=7.8, color=INK, va='center', ha='right')
    fig.text(cols[2], y, f"{a1:.1f} %", fontsize=7.8, color=INK, va='center', ha='right')
    fig.text(cols[3], y, f"{a1-a0:+.1f}", fontsize=7.8, color=('#b03a10' if a1-a0 < -0.05 else '#1d6b2a' if a1-a0 > 0.05 else INK), va='center', ha='right')
    y -= 0.0135
y -= 0.002; fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.006, y+0.006], transform=fig.transFigure, color=INK, lw=0.6))
fig.text(X1, y-0.004, f"Land changing main group: {GS['changed']:.1f} % ({sum(v['area_mkm2'] for v in T_.values()):.1f} million km²)", fontsize=7.8, color=INK, va='center')
# transitions table
y2 = 0.481; X2 = 0.445
fig.text(X2, y2, "Transition", fontsize=8, fontweight='bold', color=INK, va='center')
fig.text(X2+0.235, y2, "Million km²", fontsize=8, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X2+0.29, y2, "Shift, km", fontsize=8, fontweight='bold', color=INK, va='center', ha='right')
y2 -= 0.006; fig.add_artist(plt.Line2D([X2, X2+0.29], [y2, y2], transform=fig.transFigure, color=INK, lw=0.6)); y2 -= 0.010
SK = GS['shift_km']; skey = {'E→D': 'ED', 'D→C': 'DC', 'C→A': 'CA', '→B': 'B'}
for c_, short, desc in CATS:
    if T_[short]['pct'] <= 0.05: continue
    fig.add_artist(Rectangle((X2, y2-0.004), 0.012, 0.008, transform=fig.transFigure, facecolor=np.array(TCOL[c_])/255, edgecolor='#555', lw=0.3))
    fig.text(X2+0.017, y2, f"{short}  {desc.split(':')[0]}", fontsize=7.6, color=INK, va='center')
    fig.text(X2+0.235, y2, f"{T_[short]['area_mkm2']:.1f}", fontsize=7.6, color=INK, va='center', ha='right')
    fig.text(X2+0.29, y2, f"{SK.get(skey.get(short, ''), 0):.0f}", fontsize=7.6, color=INK, va='center', ha='right')
    y2 -= 0.0135
mark('table', fig)
# ---------- D. notes ----------
y = min(y, y2) - 0.030
fig.add_artist(plt.Line2D([X1, 0.735], [y+0.012, y+0.012], transform=fig.transFigure, color=INK, lw=0.9))
fig.text(X1, y, "D. HOW THE BELTS ARE DRAWN", fontsize=9.5, fontweight='bold', color=INK, va='top'); y -= 0.018
fig.text(X1, y,
    f"Warming pattern at +2 °C global mean (IPCC AR6 global warming level, simplified from CMIP6): land +{GS['dT_land']:.1f} °C, sea +{GS['dT_sea']:.1f} °C, Arctic land +{GS['dT_arctic']:.1f} °C;\n"
    "winters warm more than summers at middle and high latitudes. Precipitation: +3 % per °C poleward of 50°, +2 % per °C in the deep tropics,\n"
    "−2.5 % per °C in the subtropics (22–38°), where the dry belts widen. A warmer climate also raises the Köppen dryness threshold (20 × mean temperature).\n"
    "Each group boundary is a threshold (warmest month 10 °C for E/D, coldest month 0 °C for D/C and 18 °C for C/A, the dryness threshold for B); it moves\n"
    "by the change of its variable divided by the variable's large-scale gradient (climate velocity, Loria and others, 2009). The belts are the land it passes over.\n"
    "Ice caps (EF) are kept: an ice sheet does not melt away in a few decades. The belts are where the groups are most sensitive, not a forecast for a date.",
    fontsize=7.2, color='#444', va='top', linespacing=1.4)
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 5b. Main Groups and Transitions\nNormals 1991–2020 and +2 °C", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Map A groups the 30 classes of the Köppen–Geiger\n"
         "map of Eurth (Plate 5a, revision of 19 December 2026) into its five main groups. Map B shows the transition\n"
         "belts: land whose main group would change with +2 °C of global warming (see D). Plate 12 (future\n"
         "climate) develops the scenarios. Plate 5a (classification) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Becchi, H.E., and others, 2018, Present and future Köppen-Geiger climate classification maps\n   at 1-km resolution: Scientific Data of Ionio, v. 5, 180214.',
           'IPCC-Ionio, 2021, Climate Change 2021: The Physical Science Basis, Working Group I\n   contribution to the Sixth Assessment Report: Ionio, Cambridge University Press, chapters\n   4 and 8, and Atlas.',
           'Loria, S.R., and others, 2009, The velocity of climate change: Nature Ionica, v. 462, p.\n   1052–1055.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 5b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa5b_sheet')
fig.savefig('ioaa_plate5b_groups_transitions.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = GCOL[G8]; rg[..., 3] = np.where(G8 < 5, 178, 0)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
lnn = np.zeros((H8, W8, 4), np.uint8); lnn[bnd(G8)] = (30, 30, 30, 220)
tag('bnd', a2.imshow(lnn, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa5b_groups_overlay'); f2.savefig('ioaa_plate5b_groups_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
tb2 = tb.copy(); tb2[..., 3] = np.where(TR8 > 0, 200, 0)
tag('belt', a2.imshow(tb2, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa5b_transitions_overlay'); f2.savefig('ioaa_plate5b_transitions_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
