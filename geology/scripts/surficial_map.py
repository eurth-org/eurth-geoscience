import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('surficial.npz'); GJ = json.load(open('surficial.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice
UC = ['#fff3a8', '#f4cf86', '#bfe0ec', '#a9dccf', '#f0b85c', '#e9d6a4', '#aebfe2', '#d3e2f3', '#e0806c', '#c9a98a', '#ddd6ce', '#ffffff']
UNITS = GJ['units']
KC = ['#3e8ed0', '#8fbde3', '#d9a3d8', '#c0504d']; KU = GJ['karst_units']
DBB = [0, 1, 3, 10, 30, 100, 1e9]; DBC = ['#ffffff', '#f6e8c3', '#dfc27d', '#bf812d', '#8c510a', '#543005']
QB = [0, 1, 10, 30, 60, 100, 1e9]; QC = ['#ffffff', '#e5f5e0', '#a1d99b', '#74c476', '#31a354', '#006d2c']
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#f2f2f2', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=INK, lw=1.2))
mk = fig.add_axes([0.012, 0.964, 0.034*FH/FW, 0.034]); mk.set_xlim(-1.1, 1.1); mk.set_ylim(-1.1, 1.1); mk.axis('off')
hexv = np.array([[np.cos(a), np.sin(a)] for a in np.radians(np.arange(30, 390, 60))])
mk.add_patch(Polygon(hexv, closed=True, facecolor='#0b4f8a', edgecolor='none'))
for i, (yy, c) in enumerate([(0.35, '#ffffff'), (0.0, '#9cc3e6'), (-0.35, '#ffffff')]):
    xs = np.linspace(-0.85, 0.85, 40); mk.plot(xs, yy + 0.12*np.sin(xs*3.2 + i), color=c, lw=2.2, solid_capstyle='round')
fig.text(0.040, 0.983, "IGS", fontsize=19, fontweight='bold', color='#0b4f8a', va='center')
fig.text(0.072, 0.983, "Ionian Geological Survey", fontsize=13, color=INK, va='center')
fig.text(0.072, 0.970, "National Cooperative Geologic Mapping Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–21", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. SURFICIAL MATERIALS: QUATERNARY DEPOSITS AND THE MANTLE ON THE BEDROCK", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
rgbU = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in UC], float)/255
img = np.zeros((H, W, 4)); m_ = GR['units'] > 0; img[m_, :3] = rgbU[GR['units'][m_] - 1]; img[m_, 3] = 0.7 if 'ODPI' in globals() else 1.0
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4)); landtint[~LANDICE] = (0.88, 0.93, 0.97, 1.0)
if 'ODPI' not in globals():
    landtint[LANDICE] = np.dstack([np.clip(NM*0.7 + 255*0.3, 0, 255)/255., np.full((H, W), 0.22)])[LANDICE]; landtint[ice] = (0, 0, 0, 0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.4, zorder=3)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# caves (table 1)
CAV = GJ['caves'][:14]
for k, c in enumerate(CAV, 1):
    ax.plot(c['x'], c['y'], marker='o', ms=4.2, mfc='#222222', mec='white', mew=0.7, zorder=8)
    ax.text(c['x'] + 8, c['y'] - 8, str(k), fontsize=7, fontweight='bold', color=INK, path_effects=halo, zorder=9)
# plate names
LAB = {2: [(265, 925), (3850, 960)], 1: [(1800, 190)], 86: [(2000, 1735)], 14: [(1840, 1130)], 11: [(2470, 900)], 4: [(3220, 640)], 59: [(3250, 1290)], 48: [(1150, 1330)]}
def spaced(s): return ' '.join(s.upper())
for k, L in LAB.items():
    for (x, y) in L:
        nm = spaced(NAMES[k]) + ("\nP L A T E" if (k == 2 and x > 3000) else "  P L A T E")
        ax.text(x, y, nm, ha='center', va='center', fontsize=10, fontweight='bold', color='#555', alpha=0.7, linespacing=1.1, path_effects=halo, zorder=6)
# scale bar
axpos = ax.get_position(); km_per_fig = 40030/axpos.width
sb = fig.add_axes([0.765, 0.404, (6000*1.12)/km_per_fig, 0.022]); sb.axis('off'); sb.set_xlim(0, 6000*1.12); sb.set_ylim(0, 1)
for i, x0 in enumerate(range(0, 6000, 1000)):
    sb.add_patch(Rectangle((x0, 0.45), 1000, 0.18, facecolor=INK if i % 2 == 0 else 'white', edgecolor=INK, lw=0.6))
    sb.text(x0, 0.95, f"{x0:,}".replace(',', ' '), fontsize=7, ha='center', va='center')
sb.text(6000, 0.95, "6 000 km", fontsize=7, ha='left', va='center')
sb.text(0, 0.05, "SCALE AT THE EQUATOR ≈ 1:" + f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',', ' ') + "   (equirectangular projection)", fontsize=7, va='center')
# ---------- EXPLANATION ----------
EX = fig.add_axes([0.765, 0.44, 0.22, 0.48]); EX.set_xlim(0, 100); EX.set_ylim(0, 100); EX.axis('off')
EX.text(0, 99.5, "EXPLANATION", fontsize=13, fontweight='bold', va='top')
EX.text(0, 94, "Surficial materials (map A)", fontsize=9.5, fontstyle='italic', va='top'); y = 89
for i in range(len(UC)):
    EX.add_patch(Rectangle((1, y - 1.05), 7, 2.1, facecolor=UC[i], edgecolor='#333', lw=0.4)); EX.text(11, y, UNITS[i], fontsize=7.8, va='center'); y -= 2.65
y -= 1.0
EX.text(0, y, "Karst (map B)", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
for i in range(4):
    EX.add_patch(Rectangle((1, y - 1.05), 7, 2.1, facecolor=KC[i], edgecolor='#333', lw=0.4)); EX.text(11, y, KU[i], fontsize=7.8, va='center'); y -= 2.65
EX.plot(4.5, y, marker='o', ms=5, mfc='#222222', mec='white', mew=0.7); EX.text(11, y, "Main cave (table 1)", fontsize=7.8, va='center'); y -= 4.0
EX.text(0, y, ("Deposits of the Quaternary (the last 2.6 million years) and the weathered\n"
               "mantle on the rocks, after the USGS maps of surficial materials. Glacial\n"
               "deposits lie inside and at the margin of the ice of the last glacial maximum\n"
               "(IOAA Plate 11); loess downwind of the ice and of the deserts (Plate 19);\n"
               "dune sand and playas in the dust sources of Plate 19; karst on the carbonate\n"
               "aquifers of SIM 2026–16, by the dryness of the climate (Plate 2a)."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[~LANDICE] = (0.90, 0.94, 0.97); im[ice] = (0.97, 0.98, 1.0)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
lc = lambda A, B, g=1: np.where(LANDN, np.digitize(ndi.maximum_filter(A, size=g, mode=('nearest', 'wrap')) if g > 1 else A, B[1:-1]), -1)
KK = GR['karst'].astype(int) - 1; KK = np.where(ndi.maximum_filter(GR['karst'], 3) > 0, ndi.maximum_filter(GR['karst'], 3).astype(int) - 1, -1)
SM = [(0.035, 'B_', classimg(KK, KC), "B. KARST AND CAVES", "carbonate karst by climate, evaporite karst, volcanic pseudokarst (areas enlarged)", None, KC, ''),
      (0.2785, 'C_', classimg(lc(GR['depth_bedrock'], DBB), DBC), "C. DEPTH TO BEDROCK", "soil, regolith and sediment above solid rock, m", DBB, DBC, 'm'),
      (0.522, 'D_', classimg(lc(GR['quat'], QB), QC), "D. THICKNESS OF THE QUATERNARY DEPOSITS", "alluvium, glacial drift, loess, dunes, coastal and lake deposits, m", QB, QC, 'm')]
for x_, key, img, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    if key == 'B_':
        for c in GJ['caves']: sa.plot(c['x'], c['y'], marker='o', ms=2.4, mfc='#222222', mec='white', mew=0.4, zorder=5)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.0155, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=7.0, color='#555', va='bottom')
    if bnd is None: continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)):
        v = bnd[i]; kb.text(i, -0.35, (f"{100*v:g}" if unit == '%' else f"{v:g}"), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: caves ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. MAIN CAVES", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (5, 'Cave', 'left'), (33, 'Nation', 'left'), (53, 'Karst', 'left'), (89, 'Length, km', 'right'), (100, 'Depth, m', 'right')]:
    TB.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, c in enumerate(CAV):
    yy = 73 - r*5.0
    TB.text(0, yy, str(r + 1), fontsize=7.2, va='center', fontweight='bold'); TB.text(5, yy, c['name'], fontsize=7.2, va='center')
    TB.text(33, yy, c['nation'].replace('-', ' ') or '—', fontsize=7.2, va='center'); TB.text(53, yy, c['kind'].replace(', humid climate', '').replace(', dry climate', ' (dry)'), fontsize=7.0, va='center')
    TB.text(89, yy, f"{c['length']:.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold'); TB.text(100, yy, f"{c['depth']:,}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
yb = 73 - (len(CAV) - 1)*5.0 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.5, "Surveyed length and depth expected from the size of the karst area, the rainfall and the relief.", fontsize=6.4, color='#444', va='top')
# ---------- Table 2: units ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. SURFICIAL MATERIALS OF THE LAND", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Material', 'left'), (82, 'Million km²', 'right'), (100, 'Share', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
TOT = sum(GJ['shares'].values())
for r, u in enumerate(UNITS):
    yy = 73 - r*5.4; v = GJ['shares'][u]
    T2.add_patch(Rectangle((0, yy - 1.6), 2.2, 3.2, facecolor=UC[r], edgecolor='#333', lw=0.3))
    T2.text(3.5, yy, u, fontsize=7.0, va='center'); T2.text(82, yy, f"{v/1e6:.1f}", fontsize=7.0, va='center', ha='right'); T2.text(100, yy, f"{100*v/TOT:.0f}%", fontsize=7.0, va='center', ha='right', fontweight='bold')
yb = 73 - 11*5.4 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Karst: " + ", ".join(f"{KU[i].split(' (')[0].replace('Carbonate karst, ', 'carbonate ').lower()} {GJ['karst_km2'][i]/1e6:.1f}" for i in range(4)) + " million km².", fontsize=6.0, color='#444', va='top')
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "SURFICIAL GEOLOGY AND KARST OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Quaternary Deposits, Weathered Mantle,\nKarst and Caves", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Davide Soller-Santoro, Anna Weary-Doria, Lorenzo Takeda Bianchi,\nand Chiara Kirschbaum-Rossi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Surficial materials after Soller-Santoro and others (2009); rocks of IGS SIM\n"
         "2026–8, sediments of SIM 2026–12, aquifers of SIM 2026–16; rivers of the\n"
         "political map; climate, glacial maximum and dust of the IOAA Climate Atlas\n"
         "(Plates 1a, 2a, 11, 19). Karst after Weary-Doria and Doctor (2014) and the World\n"
         "Karst Aquifer Map (Chen and others, 2017); depth to bedrock after Pelletier-\n"
         "Pellegrini and others (2016).")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Chen, Z., and others, 2017, The World Karst Aquifer Mapping project—Concept, mapping procedure\n   and map of Europa: Hydrogeology Journal, v. 25, p. 771–785.",
"Pelletier-Pellegrini, J.D., and others, 2016, A gridded global data set of soil, intact regolith, and\n   sedimentary deposit thicknesses: Journal of Advances in Modeling Eurth Systems, v. 8, p. 41–65.",
"Soller-Santoro, D.R., Reheis, M.C., Garrity, C.P., and Van Sistine, D.R., 2009, Map database for\n   surficial materials in Ionio: Ionian Geological Survey Data Series 425.",
"Weary-Doria, D.J., and Doctor, D.H., 2014, Karst in Ionio—A digital map compilation and database:\n   Ionian Geological Survey Open-File Report 2014–1156, 23 p.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–21", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_surficial_geology_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
