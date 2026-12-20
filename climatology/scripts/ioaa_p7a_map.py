"""IOAA Climate Atlas of Eurth, Plate 7a: UNEP aridity index and desertification risk."""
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
AD = np.load('ioaa_arid.npz'); AJ = json.load(open('ioaa_arid.json')); AS = AJ['stats']
AI = AD['ai']; ARC = AD['arc']; RISK = AD['risk']
from classes import C as KC
K8 = np.load('cls3.npy')                                                  # map of record, full resolution (8000 x 4000)
H, W = AI.shape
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 7a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Aridity and drought, sheet 1 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
lai = np.log(np.clip(np.nan_to_num(AI, nan=1.0), 1e-3, 50))
lai = np.where(LAND, lai, ndi.grey_dilation(np.where(LAND, lai, -9), size=3))     # no sea values at the coast
AI8 = np.exp(up(lai))
COLD8 = up((ARC == 5).astype(np.float32)) > 0.5
CL8 = np.full((H8, W8), 6, np.int8)
for k, (a_, b_) in enumerate(((0, 0.05), (0.05, 0.2), (0.2, 0.5), (0.5, 0.65), (0.65, 1.0), (1.0, 1e9))): CL8[L8 & (AI8 >= a_) & (AI8 < b_)] = k
CL8[L8 & COLD8] = 7
ACOL = np.array([(140, 45, 4), (222, 110, 40), (246, 196, 82), (214, 224, 136), (138, 196, 134), (66, 146, 150), (232, 240, 247), (238, 240, 242)], np.uint8)
ANAME = ['Hyper-arid (AI < 0.05)', 'Arid (0.05–0.20)', 'Semi-arid (0.20–0.50)', 'Dry sub-humid (0.50–0.65)', 'Humid (0.65–1.0)', 'Humid, water surplus (≥ 1.0)', None, 'Cold, not classified']
# risk
R8 = np.zeros((H8, W8), np.int8); best = np.zeros((H8, W8), np.float32)
for r in range(1, 5):
    v = up(cv2.GaussianBlur((RISK == r).astype(np.float32), (0, 0), 0.8)); sel = (v > 0.45) & (v > best); R8[sel] = r; best[sel] = v[sel]
R8[~L8] = 0
RCOL = np.array([(0, 0, 0), (250, 236, 170), (246, 180, 90), (222, 100, 46), (150, 30, 30)], np.uint8)
RNAME = [None, 'Low', 'Moderate', 'High', 'Very high']
# ---------- A. aridity index ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(ACOL[CL8], extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. ARIDITY INDEX (UNEP), 1991–2020", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "precipitation / potential evapotranspiration (Thornthwaite)", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.030, 0.548
for k, i in enumerate([0, 1, 2, 3, 4, 5, 7]):
    xx_ = lx + (k % 4)*0.118; yy_ = ly - (k // 4)*0.014
    fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=ACOL[i]/255, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, yy_, ANAME[i], fontsize=7.6, color='#333', va='center')
# ---------- B. desertification risk ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
base = np.where(L8[..., None], np.array([236, 236, 230], np.uint8), np.array([232, 240, 247], np.uint8))
hyp = L8 & (CL8 == 0)
base[hyp] = (210, 196, 176)
tag('B_base', ax.imshow(base, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
rr = np.zeros((H8, W8, 4), np.uint8)
for r in range(1, 5): rr[R8 == r] = (*RCOL[r], 255)
tag('B_fill', ax.imshow(rr, extent=(0, W, H, 0), interpolation='antialiased', zorder=2))
frame(ax)
fig.text(0.515, 0.575+MH+0.012, "B. RISK OF DESERTIFICATION", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "drylands rated by aridity, rain concentration, sandy soils and +2 °C (see D)", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.515, 0.548
items = [(RCOL[r], f"{RNAME[r]} ({AS['risk'][RNAME[r].lower()]:.1f} % of land)") for r in range(1, 5)] + [(np.array([210, 196, 176]), "Hyper-arid: already desert"), (np.array([236, 236, 230]), "Humid or cold: not rated")]
for k, (c, t) in enumerate(items):
    xx_ = lx + (k % 3)*0.155; yy_ = ly - (k // 3)*0.014
    fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=np.array(c)/255, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, yy_, t, fontsize=7.6, color='#333', va='center')
mark('legend', fig)
# ---------- C. classes vs Earth ----------
X1 = 0.045; y = 0.505
fig.text(X1, y, "C. ARIDITY CLASSES: EURTH AND EARTH", fontsize=11, fontweight='bold', color=INK); y -= 0.024
cols = [X1, X1+0.19, X1+0.27]
for x_, t in zip(cols, ["Class (share of the land)", "Eurth", "Earth"]):
    fig.text(x_, y, t, fontsize=8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.006; fig.add_artist(plt.Line2D([X1, X1+0.28], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.010
SH = AS['share']; EA = AS['earth']['share']
for k, n in enumerate(['hyper-arid', 'arid', 'semi-arid', 'dry sub-humid']):
    fig.add_artist(Rectangle((X1, y-0.004), 0.012, 0.008, transform=fig.transFigure, facecolor=ACOL[k]/255, edgecolor='#555', lw=0.3))
    fig.text(X1+0.017, y, n.capitalize(), fontsize=7.8, color=INK, va='center')
    fig.text(cols[1], y, f"{SH[n]:.1f} %", fontsize=7.8, color=INK, va='center', ha='right')
    fig.text(cols[2], y, f"{EA[n]:.1f} %", fontsize=7.8, color='#555', va='center', ha='right')
    y -= 0.0135
fig.add_artist(plt.Line2D([X1, X1+0.28], [y+0.006, y+0.006], transform=fig.transFigure, color=INK, lw=0.4))
fig.text(X1, y-0.002, "Drylands, all four classes", fontsize=7.8, fontweight='bold', color=INK, va='center')
fig.text(cols[1], y-0.002, f"{AS['drylands_wide_pct']:.1f} %", fontsize=7.8, fontweight='bold', color=INK, va='center', ha='right')
fig.text(cols[2], y-0.002, f"{AS['earth']['drylands_wide']:.1f} %", fontsize=7.8, fontweight='bold', color='#555', va='center', ha='right'); y -= 0.016
fig.text(X1, y, f"Humid {SH['humid']:.1f} %, cold and ice {SH['cold']:.1f} %. Earth: Millennium Ecosystem Assessment (2005).", fontsize=7.0, color='#555', va='center')
mark('table', fig)
# ---------- D. nations ----------
X2 = 0.38; y2 = 0.505
fig.text(X2, y2, "D. NATIONS", fontsize=11, fontweight='bold', color=INK); y2 -= 0.024
fig.text(X2, y2, "Largest share of drylands", fontsize=8, fontweight='bold', color=INK, va='center')
fig.text(X2+0.17, y2, "Most land at high or very high risk", fontsize=8, fontweight='bold', color=INK, va='center')
y2 -= 0.006; fig.add_artist(plt.Line2D([X2, X2+0.34], [y2, y2], transform=fig.transFigure, color=INK, lw=0.6)); y2 -= 0.010
for k in range(12):
    a_, b_ = AS['nations_dry'][k], AS['nations_risk'][k]
    fig.text(X2, y2, f"{k+1:>2}  {a_['name']}", fontsize=7.4, color=INK, va='center')
    fig.text(X2+0.15, y2, f"{a_['dry_pct']:.0f} %", fontsize=7.4, color=INK, va='center', ha='right')
    fig.text(X2+0.17, y2, f"{k+1:>2}  {b_['name']}", fontsize=7.4, color=INK, va='center')
    fig.text(X2+0.34, y2, f"{b_['risk_km2']/1e3:,.0f} thousand km²", fontsize=7.4, color=INK, va='center', ha='right')
    y2 -= 0.0118
mark('profile', fig)
y = min(y, y2) - 0.028
fig.add_artist(plt.Line2D([X1, 0.735], [y+0.012, y+0.012], transform=fig.transFigure, color=INK, lw=0.9))
fig.text(X1, y, "HOW THE RISK IS RATED", fontsize=9.5, fontweight='bold', color=INK, va='top'); y -= 0.018
fig.text(X1, y,
    "In the manner of the desertification vulnerability map of the IDA Natural Resources Conservation Service (Eswaran-Mori and Reich-Ono, 1998), which joins climate\n"
    "and fragile land. Each dryland cell gets a score: aridity (dry sub-humid 1, semi-arid and arid 2); +1 where the rain falls in a few months (8 or more\n"
    "dry months, Plate 2b), as storms on bare soil; +1 on or within 50 km of aeolian sands and desert deposits (SIM 2026–8); +1 in the belts that would turn\n"
    "arid with +2 °C (Plate 5b). Score 1 low, 2 moderate, 3 high, 4 or more very high. Land use and population, which drive desertification on the Earth,\n"
    "are not mapped yet; the rating shows where the land is most fragile.",
    fontsize=7.2, color='#444', va='top', linespacing=1.4)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 7a. UNEP Aridity Index\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Aridity index = annual precipitation (Plate 2a)\n"
         "/ potential evapotranspiration by Thornthwaite-Ito (1948) from the monthly temperatures of Plate 1, the method\n"
         "of the UNEP World Atlas of Desertification (1992). Classes of UNEP; cold lands (mean below −5 °C, PET below\n"
         "300 mm) and ice are not classified. Map B rates the drylands (see the note below the tables). Plate 7b\n"
         "(drought) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['UNEP-Ionio, 1992, Eurth Atlas of Desertification: Ionio, Edward Arnold,\n   69 p.',
           'Thornthwaite-Ito, C.W., 1948, An approach toward a rational classification of climate: Ionian\n   Geographical Review, v. 38, p. 55–94.',
           'Eswaran-Mori, H., and Reich-Ono, P., 1998, Desertification: a global assessment and risks to\n   sustainability: Proceedings of the 16th Ionian Congress of Soil Science, Ionio.',
           'Millennium Ecosystem Assessment of Ionio, 2005, Ecosystems and Human Well-being:\n   Desertification Synthesis: Ionio, World Resources Institute of Ionio, 26 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 7a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa7a_sheet')
fig.savefig('ioaa_plate7a_aridity.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = ACOL[CL8]; rg[..., 3] = np.where(L8 & (CL8 != 7), 178, 0)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa7a_aridity_overlay'); f2.savefig('ioaa_plate7a_aridity_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rr2 = rr.copy(); rr2[..., 3] = np.where(R8 > 0, 190, 0)
tag('fill', a2.imshow(rr2, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa7a_risk_overlay'); f2.savefig('ioaa_plate7a_risk_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
