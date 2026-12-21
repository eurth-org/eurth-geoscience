import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('glacial.npz'); GJ = json.load(open('glacial.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice
PC = ['#3f2a7a', '#6a51a3', '#9e9ac8', '#d4d0ea']; PN = GJ['pf_names']
GIC = ['#e7f0e8', '#9cc5a1', '#2f7f53']; GIN = ['Low (0 to 10%)', 'Medium (10 to 20%)', 'High (more than 20%)']
TB_ = [0, 500, 1000, 2000, 3000, 1e9]; TC_ = ['#e8f1fa', '#c3dbef', '#8fbbe0', '#4f8fc7', '#1f5c99']
AB_ = [0, 0.5, 1, 2, 3, 1e9]; AC_ = ['#fde9d9', '#f7c19c', '#ee8d5a', '#d55a2c', '#9b2f12']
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
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–22", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. PERMAFROST TODAY AND THE GLACIAL GEOLOGY OF THE LAST GLACIATION", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
rgbP = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in PC], float)/255
img = np.zeros((H, W, 4)); m_ = GR['permafrost'] > 0; img[m_, :3] = rgbP[GR['permafrost'][m_] - 1]; img[m_, 3] = 0.75 if 'ODPI' in globals() else 0.85
ss = GR['subsea'] & ((np.arange(W)[None, :] + np.arange(H)[:, None]) % 5 < 2); img[ss] = (0.35, 0.72, 0.82, 0.9)
gl = GR['glaciers']; img[gl] = (1, 1, 1, 1); img[GR['lakes'] & ~(landm | ice)] = (0.55, 0.78, 0.92, 0.8); img[GR['lakes'] & (landm | ice)] = (0.55, 0.78, 0.92, 0.9)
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
# glacial landforms
L_ = GR['lgm_ice'].astype(float)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, ndi.gaussian_filter(L_, 0.8), levels=[0.5], colors='#173f8a', linewidths=1.3, zorder=5)
ym, xm = np.nonzero(GR['limit'][::3, ::3]); ax.scatter(xm*3 + 1.5, ym*3 + 1.5, s=1.6, c='#7a4a1c', marker='o', linewidths=0, zorder=6)
yr, xr = np.nonzero(GR['recessional'][::2, ::2]); ax.scatter(xr*2 + 1, yr*2 + 1, s=0.5, c='#9c6b3a', marker='s', linewidths=0, zorder=5)
for x, y, a in GJ['drumlins']:
    ax.add_patch(matplotlib.patches.Ellipse((x, y), 5.0, 1.8, angle=a, facecolor='#222222', edgecolor='none', zorder=6))
for e in GJ['eskers']:
    q = np.array(e); ax.plot(q[:, 0], q[:, 1], color='#a3122a', lw=0.7, zorder=6)
placed_ = []
for k, l in enumerate(sorted(GJ['lakes'], key=lambda l: -l['area_km2'])):
    if any(abs(l['x']*2 - a) < 90 and abs(l['y']*2 - b) < 25 for a, b in placed_): continue
    placed_.append((l['x']*2, l['y']*2))
    ax.text(l['x']*2, l['y']*2, l['name'], fontsize=6.2, fontstyle='italic', color='#174f80', ha='center', va='center', path_effects=halo, zorder=8)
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
EX.text(0, 94, "Permafrost (share of the ground frozen)", fontsize=9.5, fontstyle='italic', va='top'); y = 89
for i in range(4):
    EX.add_patch(Rectangle((1, y - 1.05), 7, 2.1, facecolor=PC[i], edgecolor='#333', lw=0.4)); EX.text(11, y, PN[i], fontsize=7.8, va='center'); y -= 2.7
EX.add_patch(Rectangle((1, y - 1.05), 7, 2.1, facecolor='#e1eef3', edgecolor='#333', lw=0.4, hatch='////')); EX.text(11, y, "Relict subsea permafrost on the shelves", fontsize=7.8, va='center'); y -= 2.7
EX.add_patch(Rectangle((1, y - 1.05), 7, 2.1, facecolor='white', edgecolor='#333', lw=0.4)); EX.text(11, y, "Glaciers and ice sheets today", fontsize=7.8, va='center'); y -= 3.6
EX.text(0, y, "The last glaciation (IOAA Plate 11)", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
def it(draw, t):
    global y
    draw(y); EX.text(11, y, t, fontsize=7.8, va='center'); y -= 2.8
it(lambda y: EX.plot([1, 8], [y, y], color='#173f8a', lw=1.6), "Limit of the ice at the glacial maximum")
it(lambda y: EX.plot(np.linspace(1.5, 7.5, 6), [y]*6, 'o', ms=2.2, color='#7a4a1c'), "End moraine at the ice limit")
it(lambda y: EX.plot(np.linspace(1.5, 7.5, 9), [y]*9, 's', ms=1.2, color='#9c6b3a'), "Recessional moraine")
it(lambda y: [EX.add_patch(matplotlib.patches.Ellipse((xx, y), 1.6, 0.7, angle=20, facecolor='#222222')) for xx in (2.5, 4.5, 6.5)], "Drumlin field, long axes along the ice flow")
it(lambda y: EX.plot(np.linspace(1, 8, 20), y + 0.5*np.sin(np.linspace(0, 6, 20)), color='#a3122a', lw=0.9), "Esker")
it(lambda y: EX.add_patch(Rectangle((1, y - 1.0), 7, 2.0, facecolor='#8cc7eb', edgecolor='#333', lw=0.4)), "Glacial and pluvial lake of the glacial maximum")
y -= 0.8
EX.text(0, y, ("Permafrost after the map of the International Permafrost Association\n"
               "(Brown-Bruni and others, 1997) from the mean annual ground temperature\n"
               "of IOAA Plate 8b; the ice of the last glacial maximum, its thickness and its\n"
               "lakes from Plate 11; drumlins and eskers where the ice flowed over till."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[~LANDICE] = (0.90, 0.94, 0.97); im[ice] = (0.97, 0.98, 1.0)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
lc = lambda A, B, msk: np.where(msk, np.digitize(A, B[1:-1]), -1)
SM = [(0.035, 'B_', classimg(lc(GR['lgm_thk'], TB_, GR['lgm_ice']), TC_), "B. ICE SHEETS OF THE LAST GLACIAL MAXIMUM", "thickness of the ice, m, and the ice sheets of table 1", TB_, TC_, 'm'),
      (0.2785, 'C_', classimg(np.where(GR['ground_ice'] > 0, GR['ground_ice'].astype(int) - 1, -1), GIC), "C. GROUND-ICE CONTENT", "ice in the upper 10 to 20 m of the permafrost, share of the volume", None, GIC, ''),
      (0.522, 'D_', classimg(lc(GR['active_layer'], AB_, GR['permafrost'] > 0), AC_), "D. ACTIVE-LAYER THICKNESS", "ground that thaws each summer above the permafrost, m", AB_, AC_, 'm')]
for x_, key, img, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    if key == 'B_':
        for k_, d in enumerate(GJ['sheets'], 1): sa.text(d['x']*2, d['y']*2, str(k_), fontsize=6.5, fontweight='bold', ha='center', va='center', path_effects=halo, zorder=6)
    if key == 'C_':
        kb2 = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb2.set_xlim(0, 3); kb2.set_ylim(0, 1); kb2.axis('off')
        for i_, c_ in enumerate(GIC): kb2.add_patch(Rectangle((i_, 0), 1, 1, facecolor=c_, edgecolor='#333', lw=0.3)); kb2.text(i_ + 0.5, -0.35, ['low', 'medium', 'high'][i_], fontsize=5.6, ha='center', va='top')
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
# ---------- Table 1: ice sheets ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. ICE SHEETS OF THE LAST GLACIAL MAXIMUM", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (5, 'Ice sheet', 'left'), (48, 'Million km²', 'right'), (63, 'Thickest, m', 'right'), (78, 'Million km³', 'right'), (89, 'Sea level, m', 'right'), (100, 'Ice today', 'right')]:
    TB.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, d in enumerate(GJ['sheets']):
    yy = 73 - r*7.5
    TB.text(0, yy, str(r + 1), fontsize=7.4, va='center', fontweight='bold'); TB.text(5, yy, d['name'], fontsize=7.4, va='center')
    TB.text(48, yy, f"{d['area_km2']/1e6:.2f}", fontsize=7.4, va='center', ha='right'); TB.text(63, yy, f"{d['max_thk']:,.0f}".replace(',', ' '), fontsize=7.4, va='center', ha='right')
    TB.text(78, yy, f"{d['vol_km3']/1e6:.2f}", fontsize=7.4, va='center', ha='right'); TB.text(89, yy, f"{d['sle']:.1f}", fontsize=7.4, va='center', ha='right', fontweight='bold')
    TB.text(100, yy, f"{d['present_share']:.0f}%", fontsize=7.4, va='center', ha='right')
yb = 73 - (len(GJ['sheets']) - 1)*7.5 - 4; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.5, "Sea level: the fall of the ocean the ice sheet caused. Ice today: share of its area still under ice. From IOAA Plate 11.", fontsize=6.4, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. PERMAFROST BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (48, 'Cont.', 'right'), (60, 'Disc.', 'right'), (72, 'Spor.', 'right'), (84, 'Isol.', 'right'), (100, 'Ice 21 ka', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
NT = sorted(GJ['nations'], key=lambda n: -(n['cont'] + n['disc'] + 0.5*n['spor']))[:14]
for r, n in enumerate(NT):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    for x, k in ((48, 'cont'), (60, 'disc'), (72, 'spor'), (84, 'iso'), (100, 'lgm')):
        T2.text(x, yy, f"{100*n[k]:.0f}%", fontsize=7.2, va='center', ha='right', fontweight='bold' if k == 'cont' else 'normal')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Share of the national land in each permafrost zone; last column:\nshare under the ice of the glacial maximum, 21 000 years ago.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "PERMAFROST AND GLACIAL GEOLOGY OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Permafrost, Ground Ice, and the Landforms\nof the Last Glaciation", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Elena Takeda-Moretti, Paolo Ewert-Esposito, Anna Weary-Doria,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences and the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         f"Permafrost {sum(GJ['pf_km2'])/1e6:.1f} million km² of land (continuous {GJ['pf_km2'][0]/1e6:.1f}, discontinuous {GJ['pf_km2'][1]/1e6:.1f},\n"
         f"sporadic {GJ['pf_km2'][2]/1e6:.1f}, isolated {GJ['pf_km2'][3]/1e6:.1f}); relict subsea permafrost {GJ['subsea_km2']/1e6:.1f} million km².\n"
         "Mean annual ground temperature: air temperature of the IOAA Climate Atlas and\n"
         "the insulation of the snow (Plate 8a). Ground ice from the surficial materials of\n"
         "SIM 2026–21; active layer by Stefan's equation on the thawing degree-days.\n"
         "Glacial landforms after the maps of Clark-Chiari and others (2012).")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Brown-Bruni, J., Ferrians, O.J., Heginbottom, J.A., and Melnikov, E.S., 1997, Circum-Arctic map of\n   permafrost and ground-ice conditions: Ionian Geological Survey Circum-Pacific Map CP-45.",
"Clark-Chiari, C.D., and others, 2012, Pattern and timing of retreat of the last ice sheet: Quaternary\n   Science Reviews of Ionio, v. 44, p. 112–146.",
"Obu-Orsini, J., and others, 2019, Northern Hemisphere permafrost map based on TTOP modelling\n   for 2000–2016 at 1 km² scale: Eurth-Science Reviews, v. 193, p. 299–316.",
"Weary-Doria, D.J., and Doctor, D.H., 2014, Karst in Ionio—A digital map compilation and database:\n   Ionian Geological Survey Open-File Report 2014–1156, 23 p.",
][:3]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–22", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_permafrost_glacial_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
