import numpy as np, json, matplotlib.patheffects, cv2
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('lakes.npz'); GJ = json.load(open('lakes.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice; LK_ = GR['lake'] > 0; SEA = ~LANDICE & ~LK_
QAx = np.load('basins.npz')['qa']
def hexrgb(c): return np.array([int(c[i:i+2], 16) for i in (1, 3, 5)], float)/255
WC = ['#6b4f2a', '#4aa36f', '#9ccf6a', '#e3b04b', '#1f7a6b', '#e7a6c8']
OC_ = ['#1f4e9e', '#4fb0e8', '#c2392b', '#e3a33a', '#7c63b8', '#2ba39a', '#888888']
FB_ = [0, 0.02, 0.05, 0.1, 0.2, 0.4, 1.01]; FC_ = ['#f7fcf0', '#d8f0c8', '#a8dcb5', '#66c2a4', '#2a9d77', '#00663f']
PB_ = [0, 5, 20, 50, 100, 5000]; PCc_ = ['#f6eddc', '#d8b98a', '#a77e4b', '#6b4a24', '#3a2410']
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
fig.text(0.072, 0.970, "Water Resources Mission Area", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–28", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. LAKES BY ORIGIN AND THE WETLANDS OF EURTH", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
WT_ = GR['wetland']; LO_ = GR['origin']
img = np.zeros((H, W, 4)); img[LANDN] = (0.95, 0.94, 0.91, 1)
for k in range(1, 7): img[WT_ == k, :3] = hexrgb(WC[k - 1])
for k in range(1, 8): img[LO_ == k] = np.r_[hexrgb(OC_[k - 1]), 1]
img[ice] = (1, 1, 1, 1)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[SEA] = (0.88, 0.93, 0.97, 1.0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, (LANDICE | LK_).astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
rim = np.zeros((H, W, 4)); rim[(QAx > 300) & LANDICE & ~LK_] = (0.35, 0.55, 0.85, 0.7)
ax.imshow(rim, extent=(0, W, H, 0), interpolation='nearest', zorder=2)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LK_.astype(float), levels=[0.5], colors='#0b2a55', linewidths=0.6, zorder=4)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# lake names
PL_ = []
LS = sorted([l for l in GJ['lakes'] if l.get('name')], key=lambda l: -l['area'])
for l in LS[:22]:
    wl_ = len(l['name'])*11
    if any(abs(l['x'] - a) < (wl_ + c)/2 and abs(l['y'] - b) < 24 for a, b, c in PL_): continue
    PL_.append((l['x'], l['y'], wl_))
    ax.text(l['x'], l['y'] - 16 - np.sqrt(l['area'])/10.0*0.4, l['name'] + ('*' if l.get('provisional') else ''), fontsize=6.6, fontstyle='italic', color='#0b2a55', ha='center', va='center',
            path_effects=[matplotlib.patheffects.withStroke(linewidth=1.8, foreground='white')], zorder=9)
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
EX.text(0, 94, "Lakes, by origin", fontsize=9.5, fontstyle='italic', va='top'); y = 89.5
for i, nm in enumerate(GJ['origins'][:6]):
    cx, cy = i % 2, i//2
    EX.add_patch(Rectangle((1 + cx*50, y - cy*3.4 - 1.1), 6, 2.2, facecolor=OC_[i], edgecolor='#333', lw=0.4)); EX.text(9 + cx*50, y - cy*3.4, nm, fontsize=7.6, va='center')
y -= 3*3.4 + 2.5
EX.text(0, y, "Wetlands", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.5
for i, nm in enumerate(GJ['wetlands']):
    EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor=WC[i], edgecolor='#333', lw=0.4))
    EX.text(11, y, nm, fontsize=7.8, va='center'); EX.text(100, y, f"{GJ['wet_km2'][i]/1e6:.2f} million km²", fontsize=7.0, va='center', ha='right', color='#444'); y -= 3.2
y -= 1.0
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.4
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.6 if t2 else 3.2
item(lambda y: EX.plot([1, 8], [y, y], color='#5a8cd9', lw=0.8), "River", "Mean discharge over 300 m³/s (SIM 2026–27)")
item(lambda y: EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor='white', edgecolor='#333', lw=0.4)), "Glacier or ice sheet")
y -= 0.6
EX.text(0, y, ("Lake names of the political map; names marked * are provisional,\n"
               "after the city near the lake or the nation round it. Origins after\n"
               "Hutchinson (1957) from the geology of the IGS maps."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[LANDN] = (0.92, 0.92, 0.90); im[SEA] = (0.90, 0.94, 0.97); im[ice] = (1, 1, 1)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
FR_ = GR['frac']; PCm = GR['peat_c'].astype(np.float32)
_a = np.cos(np.radians(90 - (np.arange(H) + 0.5)/H*180))[:, None]*np.ones((1, W), np.float32)
_c = 44; _num = cv2.resize(PCm*_a, (W//_c, H//_c), interpolation=cv2.INTER_AREA); _den = cv2.resize(LANDN*_a, (W//_c, H//_c), interpolation=cv2.INTER_AREA)
PCc = cv2.resize(_num/np.maximum(_den, 1e-6), (W, H), interpolation=cv2.INTER_LINEAR)   # review R13: smooth, not the cells' squares
imD = classimg(np.full((H, W), -1), ['#ffffff'])
SM = [(0.035, 'B_', classimg(np.where((FR_ >= 0) & (LANDN | LK_), np.digitize(FR_, FB_[1:-1]), -1), FC_), "B. SHARE OF THE LAND UNDER LAKES AND WETLANDS", "in cells of four degrees", FB_, FC_, '%'),
      (0.2785, 'C_', classimg(np.where(LANDN & (PCc > 0.5), np.digitize(PCc, PB_[1:-1]), -1), PCc_), "C. CARBON IN THE PEATLANDS", f"peat carbon in the upper metre (SIM 2026–23) per hectare of land, four-degree cells; {GJ['peat_pg']:.0f} Pg in all", PB_, PCc_, 't/ha'),
      (0.522, 'D_', imD, "D. THE LAKES BY ORIGIN AND SIZE", "every lake of more than 150 km², as a circle of its area", None, None, '')]
for x_, key, img_, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img_, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    if key == 'D_':
        ls_ = sorted(GJ['lakes'], key=lambda l: -l['area'])
        sa.scatter([l['x'] for l in ls_], [l['y'] for l in ls_], s=[max(2.0, l['area']/1200) for l in ls_], c=[OC_[GJ['origins'].index(l['origin'])] for l in ls_],
                   edgecolors='#222', linewidths=0.3, alpha=0.9, zorder=5)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.0155, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=6.6, color='#555', va='bottom')
    if bnd is None:
        kb = fig.add_axes([x_, SMY - 0.034, SMW, 0.014]); kb.set_xlim(0, 3); kb.set_ylim(0, 2); kb.axis('off')
        for i, (t, c) in enumerate(zip(GJ['origins'][:6], OC_)):
            cx, cy = i % 3, 1 - i//3
            kb.scatter([cx + 0.08], [cy + 0.5], s=14, c=c, edgecolors='#222', linewidths=0.3); kb.text(cx + 0.2, cy + 0.5, t, fontsize=5.6, va='center')
        continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, (f"{100*bnd[i]:g}" if unit == '%' else f"{bnd[i]:,g}".replace(',', ' ')), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: lakes ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THE LARGEST LAKES", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Lake', 'left'), (22, 'Origin', 'left'), (40, 'Nations', 'left'), (70, 'Area, km²', 'right'), (80, 'Max. depth, m', 'right'), (90, 'Volume, km³', 'right'), (100, 'Outflow', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.2, fontweight='bold', va='center', ha=ha)
for r, l in enumerate(LS[:12]):
    yy = 75 - r*5.6
    TB.text(0, yy, l['name'] + ('*' if l.get('provisional') else ''), fontsize=7.2, va='center', fontweight='bold' if l['canon'] else 'normal')
    TB.text(22, yy, l['origin'], fontsize=7.0, va='center')
    TB.text(40, yy, ', '.join(l['nations'][:3]) if l['nations'] else 'unclaimed land', fontsize=6.9, va='center', color='#333')
    TB.text(70, yy, f"{round(l['area'], -2):,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
    TB.text(80, yy, f"{round(l['zmax'], -1 if l['zmax'] > 100 else 0):,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(90, yy, f"{round(l['vol'], -1 if l['vol'] > 100 else 0):,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
    TB.text(100, yy, ('closed, saline' if l['saline'] else 'closed') if l['endorheic'] else 'open', fontsize=7.0, va='center', ha='right')
yb = 75 - 11*5.6 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, f"{GJ['total']['nlakes']} lakes of more than 150 km², {GJ['total']['lakes_km2']/1e6:.2f} million km² and about " + f"{round(GJ['total']['vol'], -3):,.0f}".replace(',', ' ') + " km³ of water. Depths from depth–area relations by origin.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. LAKES AND WETLANDS BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (36, 'Wetland', 'right'), (48, 'Lakes', 'right'), (58, 'Share', 'right'), (61, 'Main wetland type', 'left')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
NTt = sorted(GJ['nations'], key=lambda n: -(n['wet'] + n['lakes']))[:14]
for r, n in enumerate(NTt):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    T2.text(36, yy, f"{n['wet']/1e3:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight='bold')
    T2.text(48, yy, f"{n['lakes']/1e3:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
    T2.text(58, yy, f"{100*n['share']:.0f}%", fontsize=7.2, va='center', ha='right')
    T2.text(61, yy, (n['dom'] or '').split(' (')[0].replace(', salt pan and playa', ' and playa'), fontsize=6.9, va='center')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Thousand km² of wetland and of lakes; share of the national land\nunder either.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "LAKES AND WETLANDS OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Lakes by Origin and Depth, Peatlands, Marshes,\nDeltas and Mangroves", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Bernhard Lehner-Rossi, Petra Döll-Marini, Mathis Messager-Ueda,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences and the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Lakes are the inland waters of the IGS base map; their origin from the plate\n"
         "boundaries, rifts, volcanoes and the ice of the last glacial maximum (SIM 2026–1,\n"
         "–2, –9, –22); depth after the depth–area relations of HydroLAKES. Wetlands after\n"
         "the classes of the Global Lakes and Wetlands Database, from the soils, surficial\n"
         "deposits, biomes and rivers of SIM 2026–23, –21, –27 and IOAA Plate 6.\n"
         "Wetlands " + f"{sum(GJ['wet_km2'])/1e6:.1f}" + " million km²; lakes " + f"{GJ['total']['lakes_km2']/1e6:.2f}" + " million km².")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Hutchinson-Ricci, G.E., 1957, A treatise on limnology, v. 1—Geography, physics and chemistry:\n   New York, Wiley, 1 015 p. (edition of Ionio).",
"Lehner-Rossi, B., and Döll, P., 2004, Development and validation of a global database of lakes,\n   reservoirs and wetlands: Journal of Hydrology of Ionio, v. 296, p. 1–22.",
"Messager-Ueda, M.L., Lehner, B., Grill, G., Nedeva, I., and Schmitt, O., 2016, Estimating the volume\n   and age of water stored in global lakes: Nature Communications of Ionio, v. 7, 13603.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–28", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_lakes_wetlands_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
