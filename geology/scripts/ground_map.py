import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('ground.npz'); GJ = json.load(open('ground.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice
SB = [0, 0.05, 0.15, 0.3, 0.5, 9]; SC = ['#f4f1e8', '#fee391', '#fdae61', '#e8552f', '#9e1a1a']; SLAB = ['Very low', 'Low', 'Moderate', 'High', 'Very high']
EB = [0, 0.001, 0.003, 0.01, 0.03, 0.1, 9]; EC = ['#ffffff', '#fde3c8', '#f9c08e', '#f08a5d', '#d3473c', '#8c1d2e']
UB = [0, 1, 3, 10, 30, 100, 1e9]; UC = ['#ffffff', '#efe3f0', '#d4b9da', '#c994c7', '#df65b0', '#ae0d4f']
QB = [0, 0.001, 0.003, 0.01, 0.03, 0.1, 9]; QC = ['#ffffff', '#deebf7', '#9ecae1', '#6baed6', '#3182bd', '#08519c']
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
fig.text(0.072, 0.970, "Landslide Hazards Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–19", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. LANDSLIDE SUSCEPTIBILITY: SLOPE, ROCKS, RAINFALL AND ACTIVE FAULTS", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
CM_ = ListedColormap([(1, 1, 1, 0)] + SC[1:]) if 'ODPI' in globals() else ListedColormap(SC)
ax.imshow(GR['sus_class'], extent=(0, W, H, 0), cmap=CM_, norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5], 5), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4)); landtint[~LANDICE] = (0.88, 0.93, 0.97, 1.0)
if 'ODPI' not in globals():
    landtint[LANDICE] = np.dstack([np.clip(NM*0.7 + 255*0.3, 0, 255)/255., np.full((H, W), 0.30)])[LANDICE]; landtint[ice] = (0.97, 0.98, 1.0, 1.0)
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
# active faults (SIM 2026-17b), thin, for context
BC = '#8a96a3'
for f in json.load(open('faults.json'))['faults']:
    if f['slip'] < 1: continue
    q = np.array(f['pts']); ax.plot(q[:, 0], q[:, 1], color='#4d4d4d', lw=0.45, alpha=0.8, zorder=4)
# city numbers (table 1)
TOP = sorted(GJ['cities'], key=lambda c: -c['sub'])[:14]
CXY = {c['name']: c for c in json.load(open('cities_2026.json'))['cities']}
for k, c in enumerate(TOP, 1):
    q = CXY[c['city']]; ax.plot(q['x'], q['y'], 's', ms=3.4, mfc='white', mec='black', mew=0.6, zorder=8)
    ax.text(q['x'] + 8, q['y'] - 8, str(k), fontsize=7, fontweight='bold', color=INK, path_effects=halo, zorder=9)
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
EX.text(0, 94, "Landslide susceptibility (map A)", fontsize=9.5, fontstyle='italic', va='top'); y = 89
SDESC = ['Flat or gentle ground, strong rocks', 'Gentle slopes or dry climate', 'Hills, weak rocks or wet climate', 'Steep slopes in weak rocks, wet', 'Steep, weak, wet and near faults']
for i in reversed(range(5)):
    EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor=SC[i], edgecolor='#333', lw=0.4))
    EX.text(11, y, SLAB[i], fontsize=8.0, fontweight='bold', va='center'); EX.text(30, y, SDESC[i], fontsize=7.4, color='#444', va='center'); y -= 2.8
y -= 1.0
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
EX.plot([1, 8], [y, y], color='#4d4d4d', lw=0.8); EX.text(11, y, "Active fault, 1 mm a year or more (SIM 2026–17b)", fontsize=7.8, va='center'); y -= 2.8
EX.plot(4.5, y, 's', ms=4.5, mfc='white', mec='black', mew=0.6); EX.text(11, y, "City in table 1", fontsize=7.8, va='center'); y -= 4.2
def key(y, title, bnd, cols, labs):
    EX.text(0, y, title, fontsize=9.5, fontstyle='italic', va='top', linespacing=1.15); y -= 4.6 + 3.3*title.count('\n')
    for i in reversed(range(1, len(cols))):
        EX.add_patch(Rectangle((1, y - 1.0), 7, 2.0, facecolor=cols[i], edgecolor='#333', lw=0.4)); EX.text(11, y, labs[i - 1], fontsize=7.6, va='center'); y -= 2.5
    return y - 1.2
y = key(y, "Ground failure under the shaking of SIM 2026–17a\n(share of the ground; maps B and D)", EB, EC,
        ['0.1 to 0.3%', '0.3 to 1%', '1 to 3%', '3 to 10%', 'more than 10%'])
y -= 1.5
y = key(y, "Subsidence (map C), mm a year", UB, UC, ['1 to 3', '3 to 10', '10 to 30', '30 to 100', 'more than 100'])
EX.text(0, y, ("Susceptibility after the global model of Stanley and Kirschbaum (2017);\n"
               "earthquake landslides after Nowicki Jessee and others (2018), liquefaction\n"
               "after Zhu and others (2017), both as the share of the ground affected."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[~LANDICE] = (0.90, 0.94, 0.97); im[ice] = (0.97, 0.98, 1.0)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
lc = lambda A, B, g=1: np.where(LANDN, np.digitize(ndi.maximum_filter(A, size=g, mode=('nearest', 'wrap')) if g > 1 else A, B[1:-1]), -1)
SM = [(0.035, 'B_', classimg(lc(GR['eq_landslide'], EB), EC), "B. EARTHQUAKE-TRIGGERED LANDSLIDES", "share of the ground sliding under the PGA of SIM 2026–17a (2% in 50 years)", EB, EC, '%'),
      (0.2785, 'C_', classimg(lc(GR['subsidence'], UB, 7), UC), "C. LAND SUBSIDENCE", "groundwater, oil and gas withdrawal, delta compaction (areas enlarged)", UB, UC, 'mm/a'),
      (0.522, 'D_', classimg(lc(GR['liquefaction'], QB, 5), QC), "D. LIQUEFACTION", "share of the ground liquefying under the same shaking (areas enlarged)", QB, QC, '%')]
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
    for i in range(1, len(cols)):
        v = bnd[i]; kb.text(i, -0.35, (f"{100*v:g}" if unit == '%' else f"{v:g}"), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: cities ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. CITIES WITH THE FASTEST SUBSIDENCE", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (5, 'City', 'left'), (30, 'Nation', 'left'), (60, 'mm a year', 'right'), (64, 'Main cause', 'left'), (100, 'Liquefaction', 'right')]:
    TB.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, c in enumerate(TOP):
    yy = 73 - r*5.0
    TB.text(0, yy, str(r + 1), fontsize=7.2, va='center', fontweight='bold'); TB.text(5, yy, c['city'], fontsize=7.2, va='center')
    TB.text(30, yy, c['nation'].replace('-', ' '), fontsize=7.2, va='center'); TB.text(60, yy, f"{c['sub']:.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(64, yy, c['cause'].capitalize(), fontsize=7.2, va='center'); TB.text(100, yy, f"{100*c['liq']:.1f}%", fontsize=7.2, va='center', ha='right')
yb = 73 - 13*5.0 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.5, "Subsidence at the city's mark on the map; liquefaction: share of the ground under the shaking of SIM 2026–17a.", fontsize=6.4, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. NATIONS MOST EXPOSED TO LANDSLIDES", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (52, 'High+', 'right'), (68, 'Quake', 'right'), (84, 'Liquef.', 'right'), (100, 'Subsid.', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
NT = sorted(GJ['nations'], key=lambda n: -n['ls'])[:14]
for r, n in enumerate(NT):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    for x, k in ((52, 'ls'), (68, 'eql'), (84, 'liq'), (100, 'sub')):
        T2.text(x, yy, f"{100*n[k]:.0f}%", fontsize=7.2, va='center', ha='right', fontweight='bold' if k == 'ls' else 'normal')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Share of the national land: high or very high susceptibility; earthquake\nlandslides and liquefaction of 1% or more; subsidence of 10 mm a year or more.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "LANDSLIDES, SUBSIDENCE AND LIQUEFACTION", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Ground Failure on Eurth: Landslide Susceptibility,\nEarthquake Effects, and Sinking Land", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Chiara Kirschbaum-Rossi, Kenji Ferraro, Sara Hayashi,\nand Davide Stanley-Greco", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Slope from the local relief of the elevation model of the IOAA Climate Atlas;\n"
         "rocks of IGS SIM 2026–8; rainfall of IOAA Plate 2a; faults of SIM 2026–17b;\n"
         "shaking (PGA, 2% in 50 years, at the surface) and Vs30 of SIM 2026–17. Subsidence:\n"
         "groundwater pumping under towns on the porous aquifers of SIM 2026–16 (faster in\n"
         "dry climates and on young clays), the oil and gas fields of SIM 2026–14a, and the\n"
         "compaction of deltas; people as on SIM 2026–18.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Galloway-Gallo, D.L., Jones, D.R., and Ingebritsen, S.E., eds., 1999, Land subsidence in Ionio:\n   Ionian Geological Survey Circular 1182, 177 p.",
"Nowicki Jessee, M.A., and others, 2018, A global empirical model for near-real-time assessment\n   of seismically induced landslides: Journal of Geophysical Research of Ionio, v. 123, p. 1835–1859.",
"Stanley-Greco, T., and Kirschbaum-Rossi, D.B., 2017, A heuristic approach to global landslide\n   susceptibility mapping: Natural Hazards, v. 87, p. 145–164.",
"Zhu, J., Baise, L.G., and Thompson-Tommasi, E.M., 2017, An updated geospatial liquefaction\n   model for global application: Bulletin of the Seismological Society of Ionio, v. 107, p. 1365–1385.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–19", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_ground_failure_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
