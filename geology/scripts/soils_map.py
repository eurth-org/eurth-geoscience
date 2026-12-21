import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('soils.npz'); GJ = json.load(open('soils.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice
OC = ['#a9cfe3', '#4a3426', '#a99fd6', '#d94fb5', '#b8312f', '#d9b23c', '#f3e4b2', '#ec8f43', '#2e6b3c', '#86c06d', '#c7a07a', '#f6cdcd', '#c9c9c9']
SC_ = ['#e9e4dc', '#f1df9b', '#c8d97a', '#79b65a', '#2f7d3a']
SOB = [0, 50, 100, 150, 250, 500, 1e9]; SOC_ = ['#fbf2d5', '#e6cf96', '#c9a463', '#9a7240', '#6a4a29', '#3b2716']
MRC = ['#f3d98c', '#c9d77a', '#e8a37b', '#7fb4d8', '#2f6ea8', '#6fcfc2']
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
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–23", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. SOIL ORDERS OF SOIL TAXONOMY, WITH THEIR EQUIVALENTS IN THE WORLD REFERENCE BASE", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
rgbO = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in OC], float)/255
img = np.zeros((H, W, 4)); m_ = GR['orders'] > 0; img[m_, :3] = rgbO[GR['orders'][m_] - 1]; img[m_, 3] = 1.0
img[ice] = (1, 1, 1, 1)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=2)
landtint = np.zeros((H, W, 4)); landtint[~LANDICE] = (0.88, 0.93, 0.97, 1.0)
if 'ODPI' not in globals():
    landtint[LANDICE] = np.dstack([np.clip(NM*0.6 + 255*0.4, 0, 255)/255., np.full((H, W), 1.0)])[LANDICE]; landtint[ice] = (1, 1, 1, 1)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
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
# soil boundaries
ob = GR['orders'].astype(np.int16); edge = ((ob != np.roll(ob, 1, 0)) | (ob != np.roll(ob, 1, 1))) & (ob > 0) & (np.roll(ob, 1, 0) > 0) & (np.roll(ob, 1, 1) > 0)
eim = np.zeros((H, W, 4)); eim[edge] = (0.25, 0.25, 0.25, 0.35); ax.imshow(eim, extent=(0, W, H, 0), interpolation='nearest', zorder=4)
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
EX.text(0, 94, "Soil orders, in the order of the Keys to Soil Taxonomy", fontsize=9.5, fontstyle='italic', va='top'); y = 89.5
for i in range(13):
    EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor=OC[i] if i < 12 else '#ffffff', edgecolor='#333', lw=0.4, hatch=None if i < 12 else '....'))
    EX.text(11, y + 0.55, GJ['orders'][i], fontsize=8.0, va='center', fontweight='bold')
    if GJ['wrb'][i] != '-': EX.text(11, y - 1.15, "WRB: " + GJ['wrb'][i], fontsize=6.6, va='center', color='#444')
    y -= 4.5 if GJ['wrb'][i] != '-' else 3.2
y -= 0.6
EX.text(0, y, ("Each area is shown by its dominant order. The orders are keyed in turn\n"
               "from permafrost (SIM 2026–22), peat, volcanic and sandy parent materials\n"
               "(SIM 2026–21), climate (IOAA Plates 1a, 2a and 5a) and vegetation\n"
               "(Plate 6): Spodosols under boreal and conifer forest, Mollisols under\n"
               "grassland, Alfisols under deciduous forest, Ultisols and Oxisols in the\n"
               "warm humid zones, Aridisols where the climate is arid."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[~LANDICE] = (0.90, 0.94, 0.97); im[ice] = (0.97, 0.98, 1.0)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
lc = lambda A, B, msk: np.where(msk, np.digitize(A, B[1:-1]), -1)
SM = [(0.035, 'B_', classimg(GR['suit'].astype(int), SC_), "B. AGRICULTURAL SUITABILITY", "rain-fed crops, from the soil, the frost-free season, moisture and slope", GJ['suit_names'], SC_, 'cat'),
      (0.2785, 'C_', classimg(lc(GR['soc'], SOB, LANDN & (GR['orders'] > 0) & (GR['orders'] < 13)), SOC_), "C. SOIL ORGANIC CARBON", "stock in the upper metre of the soil, tonnes of carbon per hectare", SOB, SOC_, 't/ha'),
      (0.522, 'D_', classimg(GR['moisture'].astype(int), MRC), "D. SOIL MOISTURE REGIMES", "regimes of Soil Taxonomy, from the aridity and the dry months", GJ['moisture_names'], MRC, 'cat')]
for x_, key, img, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.0155, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=7.0, color='#555', va='bottom')
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    if unit == 'cat':
        for i, t in enumerate(bnd): kb.text(i + 0.5, -0.35, t.replace(' (prime)', '\n(prime)'), fontsize=5.6, ha='center', va='top', linespacing=1.0)
        continue
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:g}", fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: soil orders ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. SOIL ORDERS OF EURTH", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Order', 'left'), (19, 'World Reference Base equivalent', 'left'), (68, 'Million km²', 'right'), (80, 'Share of land', 'right'), (91, 'Earth', 'right'), (100, 'SOC, Pg', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
SOCO = {}
for r, nm in enumerate(GJ['orders']):
    yy = 75 - r*5.3
    TB.text(0, yy, nm.replace('Rock outcrop, shifting sand and ice', 'Rock, sand, ice'), fontsize=7.2, va='center', fontweight='bold')
    TB.text(19, yy, GJ['wrb'][r], fontsize=7.0, va='center', color='#333')
    TB.text(68, yy, f"{GJ['order_km2'][r]/1e6:.2f}", fontsize=7.2, va='center', ha='right')
    TB.text(80, yy, f"{100*GJ['order_km2'][r]/GJ['land_km2']:.1f}%", fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(91, yy, f"{GJ['earth'][r]:.1f}%", fontsize=7.2, va='center', ha='right', color='#555')
    TB.text(100, yy, f"{GJ['soc_order'][r]:.0f}" if r < 12 else '-', fontsize=7.2, va='center', ha='right')
yb = 75 - 12*5.3 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "Share of all land, ice included. Earth: the same shares on the Global Soil Regions map of the USDA. SOC: organic carbon in the upper metre.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. FARMLAND BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (47, '1 000 km²', 'right'), (60, 'Share', 'right'), (64, 'Dominant soil order', 'left')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
NT = sorted(GJ['nations'], key=lambda n: -n['good'])[:14]
for r, n in enumerate(NT):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    T2.text(47, yy, f"{n['good']/1e3:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight='bold')
    T2.text(60, yy, f"{100*n['good']/n['land']:.0f}%", fontsize=7.2, va='center', ha='right')
    T2.text(64, yy, n['dom'], fontsize=7.2, va='center')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Land of high and very high suitability for rain-fed crops (map B);\nshare of the national land; the order covering the most of it.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "SOILS OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Soil Orders, Agricultural Suitability, Organic Carbon,\nand Soil Moisture Regimes", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Chiara Hengl-Rossi, Matteo Eswaran-Greco, Sofia Batjes-Conti,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences and the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         f"Soils of {GJ['land_km2']/1e6:.0f} million km² of land, ice included. Soil orders after the Keys to\n"
         "Soil Taxonomy (Soil Survey Staff, 2022) and the Global Soil Regions map of the\n"
         "USDA, with the reference groups of the World Reference Base (IUSS, 2022).\n"
         f"Suitability after FAO GAEZ v4: very high {GJ['suit_km2'][4]/1e6:.1f}, high {GJ['suit_km2'][3]/1e6:.1f}, moderate {GJ['suit_km2'][2]/1e6:.1f} million km².\n"
         "Organic carbon after SoilGrids (Hengl and others, 2017): " + f"{GJ['soc_pg']:,.0f}".replace(',', ' ') + " Pg in the upper metre.\n" +
         "Climate from the IOAA Climate Atlas of Eurth; materials from SIM 2026–21.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Soil Survey Staff, 2022, Keys to Soil Taxonomy (13th ed.): Ionian Department of Agriculture,\n   Natural Resources Conservation Service, 410 p.",
"IUSS Working Group WRB, 2022, World Reference Base for Soil Resources (4th ed.): International\n   Union of Soil Sciences, Vienna, 234 p.",
"Hengl-Rossi, T., and others, 2017, SoilGrids250m—Global gridded soil information based on\n   machine learning: PLOS ONE of Ionio, v. 12, no. 2, e0169748.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–23", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_soils_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
