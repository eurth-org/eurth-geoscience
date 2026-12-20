"""IOAA Climate Atlas of Eurth, Plate 6: biomes and ecoregions."""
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
BD = np.load('ioaa_biome.npz'); BJ = json.load(open('ioaa_biome.json')); BS = BJ['stats']; ECOS = BJ['ecoregions']
BIO = BD['bio']; ECO = BD['eco']
from classes import C as KC
K8 = np.load('cls3.npy')                                                  # map of record, full resolution (8000 x 4000)
H, W = 1000, 2000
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 6", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Biomes and ecoregions", fontsize=9.5, color='#555', va='center', ha='right')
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










H8, W8 = BIO.shape
L8 = np.load('lv_new.npy') >= 1
BCOL = np.array([(232, 240, 247), (30, 125, 45), (172, 190, 70), (95, 160, 120), (115, 175, 95), (40, 100, 92), (105, 140, 155),
                 (232, 196, 88), (242, 228, 160), (95, 175, 205), (196, 158, 128), (186, 206, 206), (222, 122, 72), (248, 226, 188),
                 (96, 40, 196), (250, 251, 252)], np.uint8)      # mangroves violet (Dec 2026: distinct from the coral reefs)
BNAME = [None] + BJ['biomes']
SH = BS['share']
NB = len(BNAME) - 1
pale = (BCOL.astype(float)*0.45 + 255*0.55).astype(np.uint8); pale[0] = BCOL[0]
def bnd(G):
    e = np.zeros(G.shape, bool)
    e[:, 1:] |= (G[:, 1:] != G[:, :-1]) & (G[:, 1:] > 0) & (G[:, :-1] > 0)
    e[1:, :] |= (G[1:, :] != G[:-1, :]) & (G[1:, :] > 0) & (G[:-1, :] > 0)
    return e
# ---------- A. biomes ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
img = BCOL[BIO]
tag('A_fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
mg = np.zeros((H8, W8, 4), np.uint8); mm = cv2.dilate((BIO == 14).astype(np.uint8), np.ones((9, 9), np.uint8)) > 0
mg[mm] = (*BCOL[14], 255)
tag('A_mangrove', ax.imshow(mg, extent=(0, W, H, 0), interpolation='antialiased', zorder=2))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. TERRESTRIAL BIOMES", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "the 14 biomes of WWF (Olson-Ueda and others, 2001); legend in C", fontsize=8, color='#555', va='bottom', ha='right')
# ---------- B. ecoregions and marine biomes ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(pale[BIO], extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
E8 = cv2.resize(ECO.astype(np.int32), (W8, H8), interpolation=cv2.INTER_NEAREST)
E8 = np.where(L8, E8, 0); E8 = np.where(E8 > 0, E8, np.where(L8, -BIO.astype(np.int32), 0))
eb = np.zeros((H8, W8, 4), np.uint8); eb[cv2.dilate(bnd(np.where(L8, E8 + 100000, 0)).astype(np.uint8), np.ones((2, 2), np.uint8)) > 0] = (40, 40, 40, 210)
tag('B_eco', ax.imshow(eb, extent=(0, W, H, 0), interpolation='antialiased', zorder=2))
REEF, KELP, PROT = BD['reef'], BD['kelp'], BD['prot']
mar = np.zeros((H8, W8, 4), np.uint8)
mar[cv2.dilate(KELP.astype(np.uint8), np.ones((7, 7), np.uint8)) > 0] = (120, 90, 30, 235)
mar[cv2.dilate(REEF.astype(np.uint8), np.ones((7, 7), np.uint8)) > 0] = (236, 84, 104, 245)
tag('B_marine', ax.imshow(mar, extent=(0, W, H, 0), interpolation='antialiased', zorder=3))
mg2 = np.zeros((H8, W8, 4), np.uint8); mm2 = cv2.dilate((BIO == 14).astype(np.uint8), np.ones((13, 13), np.uint8)) > 0
mg2[mm2] = (*BCOL[14], 255)
tag('B_mangrove', ax.imshow(mg2, extent=(0, W, H, 0), interpolation='antialiased', zorder=4))
PRO = json.load(open('protected_lore.json'))
from matplotlib.patches import Polygon as _Poly
for a in PRO['areas']:
    pts = np.array(a['polygon'], float)/4.0
    tag('B_protected', ax.add_patch(_Poly(pts, closed=True, facecolor='none', edgecolor='#1b6e2e', hatch='////', lw=0.9, zorder=4)))
    cx_, cy_ = pts.mean(0)
    tag('B_protected', ax.text(cx_, cy_, a['name'].replace(' Underwater', '\nUnderwater'), fontsize=4.8, color='#1b6e2e', ha='center', va='center',
                               fontweight='bold', zorder=6, path_effects=halo))
TOP = ECOS[:40]
for i, e in enumerate(TOP, 1):
    e['num'] = i
    tag('B_num', ax.text(e['x']/4.0, e['y']/4.0, str(i), fontsize=5.4, fontweight='bold', color=INK, ha='center', va='center', zorder=7,
                         path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
frame(ax)
fig.text(0.515, 0.575+MH+0.012, "B. MAIN ECOREGIONS AND MARINE BIOMES", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "ecoregions of 60,000 km² or more; numbers as in D", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.515, 0.548
items = [((236, 84, 104), f"Coral reef zone ({BS['reef_zone_km2']/1e6:.1f} million km²)"), ((120, 90, 30), f"Kelp forest zone ({BS['kelp_zone_km2']/1e6:.1f} million km²)"),
         (tuple(BCOL[14]), f"Mangroves ({BS['mangrove_km2']/1e3:.0f},000 km²)"), (None, "Protected area of the lore"), ((40, 40, 40), "Ecoregion boundary")]
for k, (c, t) in enumerate(items):
    xx_ = lx + (k % 3)*0.155; yy_ = ly - (k // 3)*0.014
    if c is None:
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor='none', edgecolor='#1b6e2e', hatch='////', lw=0.6))
    elif k == 4:
        fig.add_artist(plt.Line2D([xx_, xx_+0.016], [yy_, yy_], transform=fig.transFigure, color='#282828', lw=0.8))
    else:
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=np.array(c)/255, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, yy_, t, fontsize=7.6, color='#333', va='center')
mark('legend', fig)
# ---------- C. biomes legend with shares ----------
X1 = 0.045; y0 = 0.505
fig.text(X1, y0, "C. BIOMES AND THEIR SHARE OF THE LAND", fontsize=11, fontweight='bold', color=INK)
y = y0 - 0.022
for b in range(1, NB + 1):
    fig.add_artist(Rectangle((X1, y-0.0045), 0.016, 0.009, transform=fig.transFigure, facecolor=BCOL[b]/255, edgecolor='#555', lw=0.3))
    fig.text(X1+0.02, y, f"{b if b <= 14 else ''}  {BNAME[b]}", fontsize=7.3, color=INK, va='center')
    fig.text(X1+0.255, y, f"{SH[BNAME[b]]:.1f} %", fontsize=7.3, color=INK, va='center', ha='right')
    y -= 0.0128
mark('profile', fig)
# ---------- D. main ecoregions ----------
X2 = 0.33; y = y0
fig.text(X2, y, "D. MAIN ECOREGIONS (THE 40 LARGEST)", fontsize=11, fontweight='bold', color=INK)
per = 20
for i, e in enumerate(TOP):
    x_ = X2 + (i // per)*0.215; yy_ = y0 - 0.022 - (i % per)*0.0108
    fig.add_artist(Rectangle((x_, yy_-0.0035), 0.009, 0.007, transform=fig.transFigure, facecolor=BCOL[e['biome']]/255, edgecolor='#555', lw=0.3))
    fig.text(x_+0.012, yy_, f"{e['num']}", fontsize=6.6, fontweight='bold', color=INK, va='center')
    fig.text(x_+0.024, yy_, e['name'], fontsize=6.6, color=INK, va='center')
    fig.text(x_+0.205, yy_, f"{e['area_km2']/1e3:,.0f}", fontsize=6.6, color='#444', va='center', ha='right')
fig.text(X2, y0 - 0.022 - per*0.0108 - 0.004, f"Areas in thousands of km². {BS['n_eco']} ecoregions of 60,000 km² or more in all; names from the mountain ranges, deserts and nations they contain.",
         fontsize=6.6, color='#555', va='top')
mark('table', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 6. Biomes and Ecoregions\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Biomes after WWF (Olson-Ueda and others, 2001), from\n"
         "the Köppen map of Plate 5a (the ground colour of the political map), the relief and the IOAA normals:\n"
         "precipitation and dry months of Plate 2 refine forests, savannas and steppe; mountains above the tree line\n"
         "are montane grasslands. Flooded grasslands: seasonal lowlands along rivers. Mangroves: low, wet tropical\n"
         "coasts with a sea of 20 °C or more. Marine biomes from Plate 4 (zones where they grow): coral reefs on\n"
         "shelves with a coldest month of 20 °C or more, away from upwelling and large rivers; kelp on cool shelves.\n"
         "Protected areas and Dobbarrier Reef from the lore.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Olson-Ueda, D.M., and others, 2001, Terrestrial ecoregions of the world: a new map of life on\n   Eurth: BioScience of Ionio, v. 51, p. 933–938.',
           'Dinerstein-Abe, E., and others, 2017, An ecoregion-based approach to protecting half the\n   terrestrial realm: BioScience of Ionio, v. 67, p. 534–545.',
           'Spaldini, M.D., and others, 2007, Marine ecoregions of the world: a bioregionalization of coastal\n   and shelf areas: BioScience of Ionio, v. 57, p. 573–583.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 6", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa6_sheet')
fig.savefig('ioaa_plate6_biomes_ecoregions.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = BCOL[BIO]; rg[..., 3] = np.where(L8, 178, 0)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
mg3 = np.zeros((H8, W8, 4), np.uint8); mg3[cv2.dilate((BIO == 14).astype(np.uint8), np.ones((5, 5), np.uint8)) > 0] = (*BCOL[14], 255)
tag('mangrove', a2.imshow(mg3, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa6_biomes_overlay'); f2.savefig('ioaa_plate6_biomes_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
eb2 = np.zeros((H8, W8, 4), np.uint8); eb2[bnd(np.where(L8, E8 + 100000, 0))] = (40, 40, 40, 230)
tag('eco', a2.imshow(eb2, extent=(0, W, H, 0), interpolation='nearest'))
mar2 = np.zeros((H8, W8, 4), np.uint8); mar2[KELP] = (120, 90, 30, 230); mar2[REEF] = (236, 84, 104, 240)
tag('marine', a2.imshow(mar2, extent=(0, W, H, 0), interpolation='nearest'))
for a in PRO['areas']:
    pts = np.array(a['polygon'], float)/4.0
    tag('protected', a2.add_patch(_Poly(pts, closed=True, facecolor='none', edgecolor='#1b6e2e', hatch='////', lw=1.5)))
for e in TOP:
    tag('num', a2.text(e['x']/4.0, e['y']/4.0, f"{e['num']} {e['name']}", fontsize=9, fontweight='bold', color=INK, ha='center', va='center',
                       path_effects=[pe.withStroke(linewidth=2.5, foreground='white')]))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa6_ecoregions_overlay'); f2.savefig('ioaa_plate6_ecoregions_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
