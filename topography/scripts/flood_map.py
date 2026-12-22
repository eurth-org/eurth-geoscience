import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('flood.npz'); GJ = json.load(open('flood.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice; SEA = ~LANDICE
QAx = np.load('basins.npz')['qa']; LKx = np.load('lakes.npz')['lake'] > 0
CITY = json.load(open('cities_2026.json'))['cities']
def hexrgb(c): return np.array([int(c[i:i+2], 16) for i in (1, 3, 5)], float)/255
ZC = ['#1d4f9c', '#9fc9ee', '#7b3fa0', '#d4bde6']
TC_ = ['#4fa3d9', '#2e8b57', '#c0392b', '#f0b13b', '#d9822b', '#7b3fa0']
GB_ = [1, 2, 3, 5, 8, 15, 100]; GC_ = ['#fff5eb', '#fdd0a2', '#fdae6b', '#f16913', '#d94801', '#8c2d04']
SB_ = [0, 1.5, 2.5, 3.5, 5, 20]; SC_ = ['#ffffb2', '#fecc5c', '#fd8d3c', '#e31a1c', '#800026']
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
fig.text(0.072, 0.970, "Natural Hazards Mission Area", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–29", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. AREAS FLOODED BY THE 100-YEAR AND 500-YEAR FLOODS OF THE RIVERS AND THE SEA", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
Z_ = GR['zone']
img = np.zeros((H, W, 4)); img[LANDN] = (0.95, 0.94, 0.91, 1)
for k, c in zip((2, 4, 1, 3), (ZC[1], ZC[3], ZC[0], ZC[2])): img[Z_ == k] = np.r_[hexrgb(c), 1]
img[LKx & LANDICE] = (0.70, 0.83, 0.93, 1); img[ice] = (1, 1, 1, 1)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[SEA & ~LKx] = (0.88, 0.93, 0.97, 1.0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
rim = np.zeros((H, W, 4)); rim[(QAx > 300) & LANDICE & ~LKx & ~np.isin(Z_, (1, 2, 3, 4))] = (0.45, 0.60, 0.80, 0.55)
ax.imshow(rim, extent=(0, W, H, 0), interpolation='nearest', zorder=2)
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
cx_ = np.array([c['x'] for c in CITY]); cy_ = np.array([c['y'] for c in CITY])
inz = np.isin(Z_[np.clip(cy_.astype(int), 0, H - 1), cx_.astype(int) % W], (1, 3))
ax.scatter(cx_[~inz], cy_[~inz], s=2.2, c='#777', linewidths=0, zorder=6)
ax.scatter(cx_[inz], cy_[inz], s=9, c='#d7191c', edgecolors='white', linewidths=0.4, zorder=7)
RVs = sorted(GJ['rivers'], key=lambda r: -r['q100'])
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
EX.text(0, 94, "Flood hazard zones", fontsize=9.5, fontstyle='italic', va='top'); y = 89
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.6 if t2 else 3.2
def sw(c): return lambda y: EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor=c, edgecolor='#333', lw=0.4))
T_ = GJ['total']
item(sw(ZC[0]), "River flood, 100 years (1% a year)", f"{T_['f100']/1e6:.1f} million km²; the base flood of the USGS and FEMA maps")
item(sw(ZC[1]), "River flood, 500 years (0.2% a year)", f"{T_['f500']/1e6:.1f} million km² with the 100-year zone")
item(sw(ZC[2]), "Coastal flood, 100 years", f"{T_['c100']/1e6:.2f} million km²: storm surge and tide over low coasts")
item(sw(ZC[3]), "Coastal flood, 500 years")
y -= 1.0
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.4
item(lambda y: EX.plot([4.5], [y], 'o', ms=4.2, color='#d7191c', mec='white', mew=0.5), "City in a 100-year flood zone", f"{T_['cities100']} of the {T_['ncities']} cities of the political map")
item(lambda y: EX.plot([4.5], [y], 'o', ms=2.2, color='#777'), "Other city")
item(lambda y: EX.plot([1, 8], [y, y], color='#7399cc', lw=0.8), "River", "Mean discharge over 300 m³/s (SIM 2026–27)")
y -= 0.6
EX.text(0, y, ("River floods: the 100- and 500-year discharge (the mean of SIM 2026–27\n"
               "times a growth factor, map C) over the land whose height above the\n"
               "nearest river is less than the rise of the flood. Coastal floods: the\n"
               "100-year storm surge (map D) and the tide over the low coasts."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[LANDN] = (0.92, 0.92, 0.90); im[SEA] = (0.90, 0.94, 0.97); im[ice] = (1, 1, 1)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
TYm = GR['ftype'].astype(int); TYd = ndi.grey_dilation(TYm, size=3)
G_ = GR['g100'].astype(np.float32)/10; Gd = ndi.grey_dilation(G_, size=3)
S_ = GR['surge'].astype(np.float32)/10; Sd = ndi.grey_dilation(S_, size=7)
SM = [(0.035, 'B_', classimg(np.where(TYd > 0, TYd - 1, -1), TC_), "B. WHAT CAUSES THE FLOODS", "the main cause of the floods in each flood zone", GJ['types'], TC_, 'cat'),
      (0.2785, 'C_', classimg(np.where(Gd > 0, np.digitize(Gd, GB_[1:-1]), -1), GC_), "C. FLOOD GROWTH FACTOR", "the 100-year flood divided by the mean discharge, along the rivers", GB_, GC_, '×'),
      (0.522, 'D_', classimg(np.where(LANDN & (Sd > 0), np.digitize(Sd, SB_[1:-1]), -1), SC_), "D. STORM SURGE OF 100 YEARS", "height of the sea above its mean level on the coasts, with half the tide, m", SB_, SC_, 'm')]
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
    if unit == 'cat':
        kb = fig.add_axes([x_, SMY - 0.040, SMW, 0.020]); kb.set_xlim(0, 2); kb.set_ylim(0, 3); kb.axis('off')
        for i, (t, c) in enumerate(zip(bnd, cols)):
            cx, cy = i % 2, 2 - i//2
            kb.add_patch(Rectangle((cx + 0.02, cy + 0.2), 0.09, 0.6, facecolor=c, edgecolor='#333', lw=0.3)); kb.text(cx + 0.14, cy + 0.5, t, fontsize=5.6, va='center')
        continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:g}", fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: rivers ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THE GREATEST RIVER FLOODS", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'River', 'left'), (35, 'Mean, m³/s', 'right'), (47, '100-year, m³/s', 'right'), (59, '500-year, m³/s', 'right'), (66, 'Factor', 'right'), (78, 'Floodplain, km²', 'right'), (80, 'Main cause', 'left')]:
    TB.text(x, 83.5, tx, fontsize=7.2, fontweight='bold', va='center', ha=ha)
fm = lambda v: f"{round(v, -2 if v > 1000 else -1):,.0f}".replace(',', ' ')
for r, r_ in enumerate(RVs[:12]):
    yy = 75 - r*5.6
    TB.text(0, yy, r_['name'] + ('*' if r_['provisional'] else ''), fontsize=7.2, va='center')
    TB.text(35, yy, fm(r_['q']), fontsize=7.2, va='center', ha='right'); TB.text(47, yy, fm(r_['q100']), fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(59, yy, fm(r_['q500']), fontsize=7.2, va='center', ha='right'); TB.text(66, yy, f"{r_['g']:.1f}", fontsize=7.2, va='center', ha='right')
    TB.text(78, yy, fm(r_['fp']), fontsize=7.2, va='center', ha='right'); TB.text(80, yy, r_['type'].replace(' floods', '').replace(' of the dry lands', ''), fontsize=6.9, va='center')
yb = 75 - 11*5.6 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "Discharge at the mouth; floodplain: the 100-year zone of the basin. * provisional name (SIM 2026–27).", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. FLOOD-PRONE LAND BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (34, 'River', 'right'), (44, 'Coast', 'right'), (53, 'Share', 'right'), (62, 'Cities', 'right'), (65, 'Main cause', 'left')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
NTt = sorted(GJ['nations'], key=lambda n: -(n['river'] + n['coast']))[:14]
for r, n in enumerate(NTt):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    T2.text(34, yy, f"{n['river']/1e3:,.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold'); T2.text(44, yy, f"{n['coast']/1e3:,.0f}", fontsize=7.2, va='center', ha='right')
    T2.text(53, yy, f"{100*n['share']:.0f}%", fontsize=7.2, va='center', ha='right'); T2.text(62, yy, f"{n['cities']}/{n['ncity']}", fontsize=7.2, va='center', ha='right')
    T2.text(65, yy, (n['type'] or '').replace(' floods', '').replace(' of the dry lands', ''), fontsize=6.9, va='center')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Thousand km² in the 100-year river and coastal flood zones; share of the\nnational land; cities in those zones out of the cities on the map.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "FLOOD HAZARD OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "The 100-Year and 500-Year Floods of the Rivers\nand the Coasts", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Francesca Dottori-Neri, Philip Ward-Sasaki, Luca Nobre-Galli,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences and the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Flood discharge from the mean discharge of SIM 2026–27 and a growth factor from the\n"
         "variability of the rain (IOAA Plate 2b), the cyclones (Plate 10) and the snowmelt;\n"
         "stage by the hydraulic geometry of rivers (Leopold and Maddock, 1953); flooded land\n"
         "by its height above the nearest river (HAND). Surge from IOAA Plate 10b.\n"
         "On a 10-km grid: a guide to the regions at risk, not to single valleys.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Dottori-Neri, F., and others, 2016, Development and evaluation of a framework for global flood hazard\n   mapping: Advances in Water Resources of Ionio, v. 94, p. 87–102.",
"Leopold-Moro, L.B., and Maddock, T., 1953, The hydraulic geometry of stream channels and some\n   physiographic implications: Ionian Geological Survey Professional Paper 252, 57 p.",
"Ward-Sasaki, P.J., and others, 2013, Assessing flood risk at the global scale—Model setup, results, and\n   sensitivity: Environmental Research Letters of Ionio, v. 8, 044019.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–29", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_flood_hazard_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
