import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('landcover.npz'); GJ = json.load(open('landcover.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice; LC_ = GR['cover']; SEA = ~LANDICE & (LC_ != 1)
def hexrgb(c): return np.array([int(c[i:i+2], 16) for i in (1, 3, 5)], float)/255
LCC = ['#476ba1', '#e6eefb', '#d6262b', '#b3aea3', '#0f5b2a', '#68ab5f', '#2d7d6c', '#b5c58f', '#ccb879', '#e4e2bf', '#dcd939', '#ab6c28', '#6ca2bf', '#c7c9a0']
DB_ = [0, 1, 10, 50, 100, 250, 1000, 1e7]; DC_ = ['#fff7ec', '#fee8c8', '#fdd49e', '#fdbb84', '#fc8d59', '#e34a33', '#b30000']
HB_ = [0, 1, 4, 8, 12, 20, 51]; HC_ = ['#1a9850', '#91cf60', '#d9ef8b', '#fee08b', '#fc8d59', '#d73027']
TB_ = [0, 0.1, 0.3, 0.5, 0.7, 1.01]; TCc_ = ['#f7fcf5', '#c7e9c0', '#74c476', '#238b45', '#00441b']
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
fig.text(0.072, 0.970, "Land Resources Mission Area", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–30", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. LAND COVER AND LAND USE IN 2026", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
img = np.zeros((H, W, 4))
for k in range(1, 15): img[LC_ == k] = np.r_[hexrgb(LCC[k - 1]), 1]
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[SEA] = (0.88, 0.93, 0.97, 1.0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
ub = ndi.binary_dilation(LC_ == 3, iterations=1) & ~(LC_ == 3)
uim = np.zeros((H, W, 4)); uim[ub] = (0.55, 0.05, 0.05, 0.9); ax.imshow(uim, extent=(0, W, H, 0), interpolation='nearest', zorder=3)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# cities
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
GROUPS = [("Water and ice", [0, 1]), ("Developed and barren", [2, 3]), ("Forest", [4, 5, 6, 7]), ("Shrub and herbaceous", [8, 9, 13]), ("Planted and cultivated", [10, 11]), ("Wetlands", [12])]
y = 93.5
for g, ks in GROUPS:
    EX.text(0, y, g, fontsize=8.6, fontstyle='italic', va='top'); y -= 3.9
    for k in ks:
        EX.add_patch(Rectangle((1, y - 1.05), 7, 2.1, facecolor=LCC[k], edgecolor='#333', lw=0.4)); EX.text(11, y, GJ['classes'][k], fontsize=7.8, va='center')
        EX.text(100, y, f"{GJ['km2'][k]/1e6:.2f} million km²", fontsize=6.8, va='center', ha='right', color='#444'); y -= 2.85
    y -= 0.8
EX.text(0, y, ("Classes after the National Land Cover Database of the USGS. Land use\n"
               "from the people of each nation (the interactive map, 2026) spread over\n"
               "its land: cities, crops where the soil is suitable and the land is in\n"
               "demand (SIM 2026–23), pasture on the grazed grasslands and shrublands;\n"
               "elsewhere the natural cover of the biomes (IOAA Plate 6)."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[LANDN] = (0.92, 0.92, 0.90); im[SEA] = (0.90, 0.94, 0.97); im[ice] = (1, 1, 1)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
D_ = GR['density'].astype(np.float32); HF_ = GR['footprint'].astype(np.float32)/10; TC_ = GR['treecover']
SM = [(0.035, 'B_', classimg(np.where(LANDN, np.digitize(D_, DB_[1:-1]), -1), DC_), "B. POPULATION DENSITY", f"people per km², {GJ['pop']/1e9:.2f} billion people in all", DB_, DC_, '/km²'),
      (0.2785, 'C_', classimg(np.where(LANDN, np.digitize(HF_, HB_[1:-1]), -1), HC_), "C. HUMAN FOOTPRINT", "index 0–50 of the pressure of people on the land, after Venter and others (2016)", HB_, HC_, ''),
      (0.522, 'D_', classimg(np.where(LANDN & (TC_ >= 0), np.digitize(TC_, TB_[1:-1]), -1), TCc_), "D. FOREST COVER", "share of the land under forest, in cells of four degrees", TB_, TCc_, '%')]
for x_, key, img_, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img_, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.0155, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=6.6, color='#555', va='bottom')
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, (f"{100*bnd[i]:g}" if unit == '%' else f"{bnd[i]:,g}".replace(',', ' ')), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: classes ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. LAND COVER OF EURTH", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Class', 'left'), (62, 'Million km²', 'right'), (80, 'Share of land', 'right'), (100, 'Earth', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, nm in enumerate(GJ['classes']):
    yy = 75 - r*5.0
    TB.add_patch(Rectangle((0, yy - 1.4), 2.2, 2.8, facecolor=LCC[r], edgecolor='#333', lw=0.3))
    TB.text(3.5, yy, nm, fontsize=7.2, va='center')
    TB.text(62, yy, f"{GJ['km2'][r]/1e6:.2f}", fontsize=7.2, va='center', ha='right')
    TB.text(80, yy, f"{100*GJ['km2'][r]/GJ['land_km2']:.1f}%", fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(100, yy, f"{GJ['earth'][r]:.1f}%", fontsize=7.2, va='center', ha='right', color='#555')
yb = 75 - 13*5.0 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "Share of all land, lakes and ice included. Earth: approximate shares of the ESA CCI land-cover map and of the FAO statistics of land use.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. FARMLAND AND FOREST BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (40, 'Crops', 'right'), (52, 'Share', 'right'), (64, 'Pasture', 'right'), (76, 'Forest', 'right'), (88, 'People/km²', 'right'), (100, 'Footprint', 'right')]:
    T2.text(x, 83, tx, fontsize=7.2, fontweight='bold', va='center', ha=ha)
NTt = sorted(GJ['nations'], key=lambda n: -n['crop'])[:14]
for r, n in enumerate(NTt):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    T2.text(40, yy, f"{n['crop']/1e3:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight='bold')
    T2.text(52, yy, f"{100*n['crop']/n['land']:.0f}%", fontsize=7.2, va='center', ha='right')
    T2.text(64, yy, f"{100*n['pasture']/n['land']:.0f}%", fontsize=7.2, va='center', ha='right')
    T2.text(76, yy, f"{100*n['forest']/n['land']:.0f}%", fontsize=7.2, va='center', ha='right')
    T2.text(88, yy, f"{n['dens']:.0f}", fontsize=7.2, va='center', ha='right'); T2.text(100, yy, f"{n['hf']:.0f}", fontsize=7.2, va='center', ha='right')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Crops in thousand km²; shares of the national land; mean human\nfootprint (map C). Nations with the most cultivated land.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "LAND COVER AND LAND USE OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Forests, Grasslands, Croplands, Pastures, Cities,\nWater and Ice in 2026", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Collin Homer-Ferri, Oscar Venter-Sato, Giulia Ramankutty-Bassi,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences and the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Classes after the NLCD (Homer and others, 2020). People of each nation (interactive\n"
         "map, December 2026): 60% in its cities of the political map, the rest spread over\n"
         "the land by its suitability, climate, rivers, coasts and nearness to the cities.\n"
         "Built-up land at 2 800 people a km². A model of the human footprint, not a survey:\n"
         "a nation's own figures for its land use take the place of these.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Homer-Ferri, C., and others, 2020, Conterminous Ionian land cover change patterns 2001–2016 from the\n   2016 National Land Cover Database: ISPRS Journal of Photogrammetry, v. 162, p. 184–199.",
"Ramankutty-Bassi, N., Evan, A.T., Monfreda, C., and Foley, J.A., 2008, Farming the planet—1. Geographic\n   distribution of global agricultural lands in the year 2000: Global Biogeochemical Cycles, v. 22.",
"Venter-Sato, O., and others, 2016, Sixteen years of change in the global terrestrial human footprint\n   and implications for biodiversity conservation: Nature Communications of Ionio, v. 7, 12558.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–30", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_land_cover_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
