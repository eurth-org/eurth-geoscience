import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('basins.npz'); GJ = json.load(open('basins.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice; SEA = ~LANDICE
def hexrgb(c): return np.array([int(c[i:i+2], 16) for i in (1, 3, 5)], float)/255
BPAL = ['#f4cccc', '#fce5cd', '#fff2cc', '#d9ead3', '#d0e0e3', '#cfe2f3', '#d9d2e9', '#ead1dc', '#e6b8af', '#f9cb9c', '#ffe599', '#b6d7a8',
        '#a2c4c9', '#9fc5e8', '#b4a7d6', '#d5a6bd', '#f6b26b', '#c9daf8', '#d9ead3', '#fff2cc']
RUB_ = [0, 10, 50, 150, 300, 600, 1000, 5000]; RUC_ = ['#fff7e6', '#fde3b5', '#e8f1c4', '#bfe0c9', '#86c6d3', '#4b9ac4', '#1f5c9c']
REC_ = ['#2f5aa8', '#7fb3e6', '#a8d08d', '#3f9a5a', '#e07b39', '#c9a227', '#e9e0cf']
DRC_ = ['#8dd3c7', '#ffffb3', '#bebada', '#fb8072', '#80b1d3', '#fdb462', '#d9d9d9']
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
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–27", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. MAJOR RIVER BASINS AND THE MEAN DISCHARGE OF THE RIVERS", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
B_ = GR['basin']; QA_ = GR['qa'].astype(np.float32)
img = np.zeros((H, W, 4)); img[LANDN] = (0.93, 0.92, 0.89, 1)
for k in range(1, B_.max() + 1):
    img[(B_ == k) & LANDN, :3] = hexrgb(BPAL[(k - 1) % len(BPAL)])
img[ice] = (1, 1, 1, 1)
endo = (GR['drain'] == len(GJ['ocean_drainage'])) & LANDN
yy_, xx_ = np.mgrid[0:H, 0:W]; dots = endo & ((xx_ % 6 == 0) & (yy_ % 6 == 0))
img[ndi.binary_dilation(dots)] = (0.55, 0.45, 0.35, 1)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[SEA] = (0.88, 0.93, 0.97, 1.0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
bd = ((B_ != np.roll(B_, 1, 0)) | (B_ != np.roll(B_, 1, 1))) & LANDN & ((B_ > 0) | (np.roll(B_, 1, 0) > 0) | (np.roll(B_, 1, 1) > 0))
bim = np.zeros((H, W, 4)); bim[bd] = (0.35, 0.30, 0.30, 0.9); ax.imshow(bim, extent=(0, W, H, 0), interpolation='nearest', zorder=3)
rim = np.zeros((H, W, 4)); col = (0.12, 0.36, 0.72, 1)
s1 = (QA_ > 100) & LANDICE; s2 = ndi.binary_dilation((QA_ > 1500) & LANDICE); s3 = ndi.binary_dilation((QA_ > 6000) & LANDICE, iterations=2)
rim[s1 | s2 | s3] = col; ax.imshow(rim, extent=(0, W, H, 0), interpolation='nearest', zorder=4)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# river names
PL_ = []
TOPQ = sorted(GJ['rivers'], key=lambda r: -r['q'])
for r_ in GJ['rivers']:
    bm = B_ == r_['n']; ys_, xs_ = np.nonzero(bm[::4, ::4])
    if len(ys_) == 0: continue
    cy, cx = np.median(ys_)*4, np.median(xs_)*4
    ax.text(cx, cy, str(r_['n']), fontsize=7.0, fontweight='bold', color='#3a2a1a', ha='center', va='center', path_effects=[matplotlib.patheffects.withStroke(linewidth=2, foreground='white')], zorder=8)
for r_ in [r for r in GJ['rivers'] if not r['provisional']] + TOPQ[:16]:
    p_ = np.array(r_['path']); q_ = p_[len(p_)//3]
    if any(abs(q_[0] - a) < 160 and abs(q_[1] - b) < 30 for a, b in PL_): continue
    PL_.append(tuple(q_)); nm = r_['name'] + ('*' if r_['provisional'] else '')
    ax.text(q_[0], q_[1] - 14, nm, fontsize=6.8, fontstyle='italic', color='#0d3b7a', ha='center', va='center', path_effects=[matplotlib.patheffects.withStroke(linewidth=1.8, foreground='white')], zorder=9)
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
EX.text(0, 94, "Drainage basins and rivers", fontsize=9.5, fontstyle='italic', va='top'); y = 89
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.6 if t2 else 3.2
def sw(c, hatch=None): return lambda y: EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor=c, edgecolor='#333', lw=0.4, hatch=hatch))
item(lambda y: [EX.add_patch(Rectangle((1 + i*1.75, y - 1.1), 1.75, 2.2, facecolor=c, edgecolor='#333', lw=0.3)) for i, c in enumerate(BPAL[:4])], "Major river basin", "The forty largest, numbered by area as in table 1")
item(sw('#edebe3'), "Smaller coastal basins")
item(sw('#edebe3', '..'), "Endorheic drainage", "Basins draining to inland seas and lakes, not to the ocean")
item(lambda y: EX.plot([1, 8], [y, y], color='#594d4d', lw=0.8), "Drainage divide of a major basin")
y -= 1.0
EX.text(0, y, "Mean discharge of the rivers", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
item(lambda y: EX.plot([1, 8], [y, y], color='#1f5cb8', lw=0.6), "100 – 1 500 m³/s")
item(lambda y: EX.plot([1, 8], [y, y], color='#1f5cb8', lw=1.4), "1 500 – 6 000 m³/s")
item(lambda y: EX.plot([1, 8], [y, y], color='#1f5cb8', lw=2.6), "More than 6 000 m³/s")
y -= 0.8
EX.text(0, y, ("Rivers cut into the land elevation of the IGS base map along the\n"
               "rivers of the political map, drained by the priority-flood method;\n"
               "discharge is the runoff of IOAA Plate 2c gathered down the network.\n"
               "Names marked * are provisional: the rivers of the political map are\n"
               "named; the others take the name of the city at their mouth."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[LANDN] = (0.90, 0.90, 0.88); im[SEA] = (0.90, 0.94, 0.97); im[ice] = (1, 1, 1)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
RU_ = GR['runoff'].astype(np.float32)
SM = [(0.035, 'B_', classimg(np.where(LANDN, np.digitize(RU_, RUB_[1:-1]), -1), RUC_), "B. MEAN ANNUAL RUNOFF", "water that reaches the rivers, from IOAA Plate 2c, mm a year", RUB_, RUC_, 'mm'),
      (0.2785, 'C_', classimg(np.where(GR['regime'] > 0, GR['regime'].astype(int) - 1, -1), REC_), "C. RIVER REGIMES", "season of high water of the runoff made at each place, after Pardé", GJ['total']['regimes'], REC_, 'cat'),
      (0.522, 'D_', classimg(np.where(GR['drain'] > 0, GR['drain'].astype(int) - 1, -1), DRC_), "D. OCEAN DRAINAGE", "the ocean, or inland sea, that receives the water of each place", [o['name'].replace(' (inland drainage)', '') for o in GJ['ocean_drainage']], DRC_, 'cat')]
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
        kb = fig.add_axes([x_, SMY - 0.040, SMW, 0.020]); kb.set_xlim(0, 3); kb.set_ylim(0, 3); kb.axis('off')
        for i, (t, c) in enumerate(zip(bnd, cols)):
            cx, cy = i % 3, 2 - i//3
            kb.add_patch(Rectangle((cx + 0.02, cy + 0.2), 0.13, 0.6, facecolor=c, edgecolor='#333', lw=0.3)); kb.text(cx + 0.19, cy + 0.5, t, fontsize=5.6, va='center')
        continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:,g}".replace(',', ' '), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: rivers ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THE LARGEST RIVERS BY DISCHARGE", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (4, 'River', 'left'), (27, 'Mouth', 'left'), (60, 'Basin, Mkm²', 'right'), (71, 'Length, km', 'right'), (83, 'Discharge, m³/s', 'right'), (85, 'Regime', 'left')]:
    TB.text(x, 83.5, tx, fontsize=7.2, fontweight='bold', va='center', ha=ha)
for r, r_ in enumerate(TOPQ[:12]):
    yy = 75 - r*5.6
    TB.text(0, yy, str(r_['n']), fontsize=7.2, va='center', fontweight='bold'); TB.text(4, yy, r_['name'] + ('*' if r_['provisional'] else ''), fontsize=7.2, va='center')
    TB.text(27, yy, (r_['sea'] or '') + (' (endorheic)' if r_['endorheic'] else ''), fontsize=6.9, va='center', color='#333')
    TB.text(60, yy, f"{r_['area']/1e6:.2f}", fontsize=7.2, va='center', ha='right')
    TB.text(71, yy, f"{round(r_['length'], -1):,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
    TB.text(83, yy, f"{round(r_['q'], -1):,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(85, yy, r_['regime'].replace(' (snowmelt)', ''), fontsize=6.9, va='center')
yb = 75 - 11*5.6 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "No.: basin number on the map (by area). Length of the main stem, along the largest tributary. * provisional name.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: oceans ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. RIVER WATER TO EACH OCEAN", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Receiving ocean', 'left'), (60, 'Million km²', 'right'), (80, 'km³ a year', 'right'), (100, 'Share', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
OD_ = GJ['ocean_drainage']; T_ = GJ['total']; tk = sum(o['km3'] for o in OD_)
for r, o in enumerate(OD_ + [dict(name='All land', area=sum(o['area'] for o in OD_), km3=tk)]):
    yy = 73 - r*7.0; bold = 'bold' if r == len(OD_) else 'normal'
    if r == len(OD_): T2.plot([0, 100], [yy + 3.5, yy + 3.5], color=INK, lw=0.5)
    T2.text(0, yy, o['name'], fontsize=7.2, va='center', fontweight=bold)
    T2.text(60, yy, f"{o['area']/1e6:.1f}", fontsize=7.2, va='center', ha='right', fontweight=bold)
    T2.text(80, yy, f"{o['km3']:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight=bold)
    T2.text(100, yy, f"{100*o['km3']/tk:.0f}%", fontsize=7.2, va='center', ha='right', fontweight=bold)
yb = 73 - len(OD_)*7.0 - 3.5; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Land draining to each ocean with its seas, and the water the\nrivers bring it; ice sheets left out.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "RIVER BASINS OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Major Drainage Basins, Mean Discharge\nand River Regimes", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Bruno Pardé-Lucchesi, Mia Lehner-Ito, Sara Barnes-Fontana,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences and the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Flow routing by the priority-flood method (Barnes and others, 2014) with D8 flow\n"
         "directions on the land elevation of the IGS base map; runoff from IOAA Plate 2c.\n"
         "River water to the sea and the inland basins " + f"{tk:,.0f}".replace(',', ' ') + " km³ a year. Regimes from the monthly\n"
         "precipitation and temperature of the IOAA atlas with a degree-day snowpack.\n"
         "Basin numbers and the endorheic areas after the drainage model; names of the\n"
         "rivers of the political map kept as printed (Golden R., R. Fiaru).")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Barnes-Fontana, R., Lehman, C., and Mulla, D., 2014, Priority-flood—An optimal depression-filling\n   and watershed-labeling algorithm for digital elevation models: Computers & Geosciences of Ionio, v. 62.",
"Lehner-Ito, B., and Grill, G., 2013, Global river hydrography and network routing—Baseline data and new\n   approaches to study the world's large river systems: Hydrological Processes of Ionio, v. 27, p. 2171–2186.",
"Pardé-Lucchesi, M., 1933, Fleuves et rivières: Paris, Armand Colin, 224 p. (edition of Ionio).",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–27", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_river_basins_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
