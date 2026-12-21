import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.collections import LineCollection
from scipy import ndimage as ndi
D = json.load(open('volc.json'))
FJ = json.load(open('faults.json')); SITE = np.load('site.npz')
FAULTS = FJ['faults']; AGES = FJ['ages']
LANDICE = (landm | ice); LANDN = landm & ~ice
AGECOL = ['#d7191c', '#f08a24', '#2f9e44', '#2b6cc4', '#2a2a2a']
def lw_of(s): return 1.7 if s >= 5 else 1.15 if s >= 1 else 0.75 if s >= 0.2 else 0.45
VSB = [0, 180, 240, 300, 360, 490, 620, 760, 1500, 1e9]
VSC = ['#6a1b9a', '#3f51b5', '#2e86c1', '#4fb3bf', '#8fce8a', '#e3e37a', '#f2b45a', '#d9733f', '#9c3b2c']
FB = [0, 0.85, 0.95, 1.05, 1.2, 1.4, 1.7, 2.1, 9]
FC = ['#3b6fb6', '#9cc3e4', '#f2f2f2', '#fde0a1', '#f9b25a', '#ec7a2c', '#cf3e1f', '#8f1717']
PCOLS = ['#ffffff', '#dceef6', '#b3dae9', '#8cc7c4', '#b9de95', '#eef08c', '#f9d35e', '#f7a643', '#ec6d2b', '#d23a22', '#a01c1c', '#62101a']
PB = [0, 0.02, 0.04, 0.08, 0.12, 0.16, 0.24, 0.32, 0.40, 0.60, 0.80, 1.00, 10]
FW, FH = 24, 17
TOP = sorted([f for f in FAULTS if f['name']], key=lambda f: -f['slip']*min(f['L'], 600))[:14]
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
fig.text(0.072, 0.970, "Earthquake Hazards Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–17", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 2 of 2 (17b)", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. QUATERNARY FAULTS AND FOLDS: KIND, SLIP RATE AND MOST RECENT MOVEMENT", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
rel = np.ones((H, W, 3)); g_ = (NM.mean(2)/255.)
if 'ODPI' not in globals():
    rel[LANDICE] = (np.clip(NM*0.55 + 255*0.45, 0, 255)/255.)[LANDICE]*0.5 + (np.dstack([g_]*3)*0.6 + 0.4)[LANDICE]*0.5
    rel[~LANDICE] = (0.90, 0.94, 0.97)
ax.imshow(rel, extent=(0, W, H, 0), interpolation='bilinear', zorder=0)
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
# plate boundaries (thin, for context)
BC = '#8a96a3'
for s in out:
    if s['L'] < 40: continue
    p = s['p']; ax.plot(p[:, 0], p[:, 1], color=BC, lw=0.6, alpha=0.8, zorder=3)
# faults
def draw_fault(f, ax, scale=1.0):
    p = np.array(f['pts']); col = AGECOL[f['age']]; lw = lw_of(f['slip'])*scale
    for sh in (-W, 0, W):
        q = p + [sh, 0]
        if q[:, 0].max() < 0 or q[:, 0].min() > W: continue
        ax.plot(q[:, 0], q[:, 1], color=col, lw=lw, solid_capstyle='round', zorder=5)
        if f['kind'] in ('reverse', 'normal') and len(q) >= 3:
            d = np.r_[0, np.cumsum(np.hypot(np.diff(q[:, 0]), np.diff(q[:, 1])))]
            for s0 in np.arange(5, d[-1] - 2, 11.0):
                c0 = np.array([np.interp(s0, d, q[:, 0]), np.interp(s0, d, q[:, 1])])
                c1 = np.array([np.interp(s0 + 1, d, q[:, 0]), np.interp(s0 + 1, d, q[:, 1])])
                t = c1 - c0; t = t/max(np.hypot(*t), 1e-6); nrm = np.array([-t[1], t[0]])*f['side']
                if f['kind'] == 'reverse':
                    sz = 1.6 + 1.2*lw
                    ax.add_patch(Polygon([c0 - t*sz/2, c0 + t*sz/2, c0 + nrm*sz*0.85], closed=True, color=col, lw=0, zorder=5))
                else:
                    e = c0 + nrm*(1.4 + 1.0*lw)
                    ax.plot([c0[0], e[0]], [c0[1], e[1]], color=col, lw=max(lw*0.7, 0.35), zorder=5)
                    ax.plot(e[0], e[1], 'o', ms=0.8 + 0.6*lw, color=col, mew=0, zorder=5)
for f in sorted(FAULTS, key=lambda f: -f['age']): draw_fault(f, ax)
# fault numbers (table 1)
for k, f in enumerate(TOP, 1):
    m = np.array(f['pts'])[len(f['pts'])//2]
    ax.text(m[0] + 8, m[1] - 8, str(k), fontsize=7, fontweight='bold', color=INK, path_effects=halo, zorder=9)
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
EX.text(0, 94, "Quaternary faults and folds (map A)", fontsize=9.5, fontstyle='italic', va='top')
y = 89.5; EX.text(0, y, "Most recent movement (colour)", fontsize=8.0, fontweight='bold', va='center'); y -= 3.0
for c, a in zip(AGECOL, AGES):
    EX.plot([1, 8], [y, y], color=c, lw=2.2, solid_capstyle='round'); EX.text(11, y, a, fontsize=7.8, va='center'); y -= 2.7
y -= 0.8; EX.text(0, y, "Slip rate (line width)", fontsize=8.0, fontweight='bold', va='center'); y -= 3.0
for s_, lab in ((6, 'more than 5 mm a year'), (2, '1 to 5 mm a year'), (0.5, '0.2 to 1 mm a year'), (0.1, 'less than 0.2 mm a year')):
    EX.plot([1, 8], [y, y], color='#2a2a2a', lw=lw_of(s_)*1.6, solid_capstyle='round'); EX.text(11, y, lab, fontsize=7.8, va='center'); y -= 2.7
y -= 0.8; EX.text(0, y, "Kind of fault", fontsize=8.0, fontweight='bold', va='center'); y -= 3.0
def kind_item(k, lab):
    global y
    EX.plot([1, 8], [y, y], color='#2a2a2a', lw=1.1)
    for xx in (2.8, 6.2):
        if k == 'reverse': EX.add_patch(Polygon([(xx - 0.8, y), (xx + 0.8, y), (xx, y + 1.5)], color='#2a2a2a', lw=0))
        if k == 'normal': EX.plot([xx, xx], [y, y + 1.4], color='#2a2a2a', lw=0.9); EX.plot(xx, y + 1.4, 'o', ms=2.2, color='#2a2a2a')
    EX.text(11, y, lab, fontsize=7.8, va='center'); y -= 2.7
kind_item('strike-slip', 'Strike-slip fault')
kind_item('reverse', 'Reverse or thrust fault, teeth on the upper block')
kind_item('normal', 'Normal fault, ball on the downthrown block')
EX.plot([1, 8], [y, y], color=BC, lw=0.8); EX.text(11, y, "Plate boundary (SIM 2026–1), offshore included", fontsize=7.8, va='center'); y -= 2.7
EX.text(4, y, "7", fontsize=7.5, fontweight='bold', ha='center', va='center', path_effects=halo); EX.text(11, y, "Fault in table 1", fontsize=7.8, va='center'); y -= 4.2
EX.text(0, y, "Site class from Vs30 (map B)", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
EX.text(11, y, "Vs30, m/s", fontsize=7.6, fontweight='bold', va='center'); EX.text(34, y, "NEHRP class", fontsize=7.6, fontweight='bold', va='center'); y -= 3.0
CLN = ['E  Soft clay soil', 'D  Stiff soil', 'D  Stiff soil', 'D  Stiff soil', 'C  Very dense soil, soft rock', 'C  Very dense soil, soft rock',
       'C  Very dense soil, soft rock', 'B  Rock', 'A  Hard rock']
def rlab(i): return f"less than {VSB[1]}" if i == 0 else f"more than {VSB[i]:.0f}" if i == len(VSC) - 1 else f"{VSB[i]:.0f} – {VSB[i+1]:.0f}"
for i in reversed(range(len(VSC))):
    EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor=VSC[i], edgecolor='#333', lw=0.4))
    EX.text(11, y, rlab(i), fontsize=7.8, fontweight='bold', va='center'); EX.text(34, y, CLN[i], fontsize=7.4, color='#444', va='center'); y -= 2.6
y -= 1.0
EX.text(0, y, ("Vs30 is the mean shear-wave velocity of the top 30 m. Soft ground\n"
               "amplifies shaking: map C gives the factor of the building codes on\n"
               "the PGA of sheet 1 (2% in 50 years, firm rock), map D the result."),
        fontsize=7.2, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
vs = SITE['vs30']; fp = SITE['fpga']; su = SITE['surf']
VCL = np.where(vs > 0, np.digitize(vs, VSB[1:-1]), -1)
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[~LANDICE] = (0.90, 0.94, 0.97); im[ice] = (0.97, 0.98, 1.0)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
SM = [(0.035, 'B_', classimg(VCL, VSC), "B. SITE CLASS FROM Vs30", "time-averaged shear-wave velocity of the top 30 m", VSB, VSC, 'Vs30 (m/s)'),
      (0.2785, 'C_', classimg(np.where(fp > 0, np.digitize(fp, FB[1:-1]), -1), FC), "C. SITE AMPLIFICATION OF PGA", "factor F_PGA on the PGA of sheet 1, 2% in 50 years", FB, FC, 'F_PGA'),
      (0.522, 'D_', classimg(np.where(su > 0, np.digitize(su, PB[1:-1]), -1), PCOLS), "D. PGA AT THE SURFACE, 2% IN 50 YEARS", "sheet 1, map A, times the factor of map C (land)", PB, PCOLS, 'PGA (g)')]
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
        v = bnd[i]; kb.text(i, -0.35, (f"{v:g}" if v < 100 else f"{v:.0f}"), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: faults ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. MAJOR ACTIVE FAULTS ON LAND", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [78, 78], color=INK, lw=0.5)
AGS = ['Historical', 'Latest Quat.', 'Late Quat.', 'Mid-late Quat.', 'Quaternary']
HD = [(0, 'No.', 'left'), (5, 'Fault', 'left'), (31, 'Nation', 'left'), (49, 'Kind', 'left'), (68, 'Length, km', 'right'),
      (78.5, 'Slip, mm/a', 'right'), (86, 'Mw', 'right'), (100, 'Last movement', 'right')]
for x, tx, ha in HD: TB.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, f in enumerate(TOP):
    yy = 73 - r*5.0
    TB.text(0, yy, str(r + 1), fontsize=7.2, va='center', fontweight='bold'); TB.text(5, yy, f['name'], fontsize=7.2, va='center')
    TB.text(31, yy, f['nation'].replace('-', ' ') or '—', fontsize=7.2, va='center'); TB.text(49, yy, f['kind'].capitalize(), fontsize=7.2, va='center')
    TB.text(68, yy, f"{f['L']:,}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
    TB.text(78.5, yy, f"{f['slip']:.1f}", fontsize=7.2, va='center', ha='right', fontweight='bold'); TB.text(86, yy, f"{f['M']:.1f}", fontsize=7.2, va='center', ha='right')
    TB.text(100, yy, AGS[f['age']], fontsize=7.2, va='center', ha='right', color=AGECOL[f['age']] if f['age'] < 2 else INK)
yb = 73 - (len(TOP) - 1)*5.0 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.5, f"{len(FAULTS)} faults and fault segments on land, {sum(f['L'] for f in FAULTS):,.0f} km in all. Mw: largest earthquake from the length (Wada and Copper, 1994).".replace(',', ' '),
        fontsize=6.4, color='#444', va='top')
# ---------- Table 2: capitals ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. SHAKING AT THE SURFACE IN CAPITALS", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Capital', 'left'), (30, 'Nation', 'left'), (62, 'Vs30', 'right'), (69, 'Cl.', 'center'), (79, 'Rock', 'right'), (88.5, 'F', 'right'), (100, 'Surface', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
CT = sorted(FJ['capitals'], key=lambda c: -c['surf'])[:14]
for r, c in enumerate(CT):
    yy = 73 - r*5.0
    T2.text(0, yy, c['capital'], fontsize=7.2, va='center'); T2.text(30, yy, c['nation'], fontsize=7.2, va='center')
    T2.text(62, yy, f"{c['vs30']:.0f}", fontsize=7.2, va='center', ha='right'); T2.text(69, yy, c['cls'], fontsize=7.2, va='center', ha='center', fontweight='bold')
    T2.text(79, yy, f"{c['rock']:.2f}", fontsize=7.2, va='center', ha='right'); T2.text(88.5, yy, f"{c['f']:.2f}", fontsize=7.2, va='center', ha='right')
    T2.text(100, yy, f"{c['surf']:.2f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
yb = 73 - (len(CT) - 1)*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "PGA in g, 2% in 50 years: firm rock (sheet 1) and at the surface.", fontsize=6.4, color='#444', va='top')
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "FAULTS AND SITE CONDITIONS OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Quaternary Faults and Folds, Vs30 Site Classes,\nand Site Amplification", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Marco Petrelli, Sara Hayashi, Kenji Ferraro,\nand Elena Takeda-Moretti", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
sh = FJ['shares']
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Faults after the method of the Quaternary Fault and Fold Database (Machetti\n"
         "and others, 2003): onshore traces that take up the plate motion of IGS SIM\n"
         "2026–1 (main traces and splays of transforms, imbricate thrusts of collision\n"
         "belts, border faults of rifts, forearc and arc-parallel faults over subduction\n"
         "zones) and slow intraplate faults on old orogenic belts. Vs30 from the units of\n"
         "SIM 2026–8 with relief, lowlands, valleys and deltas (Wald-Valli and Allen-\n"
         "Alberti, 2007; Tommasi and others, 2014); site factors of ISCE/SEI 7-16.\n"
         f"Land by class: A {100*sh['A']:.0f}%, B {100*sh['B']:.0f}%, C {100*sh['C']:.0f}%, D {100*sh['D']:.0f}%, E {100*sh['E']:.0f}% (ice sheets left out).")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Borcherdt-Bortoletti, R.D., 1994, Estimates of site-dependent response spectra for design:\n   Earthquake Spectra of Ionio, v. 10, p. 617–653.",
"Ionian Society of Civil Engineers, 2017, Minimum design loads and associated criteria for\n   buildings and other structures (ISCE/SEI 7-16): Ionian Society of Civil Engineers.",
"Machetti, M.N., and others, 2003, Database and map of Quaternary faults and folds in Ionio:\n   Ionian Geological Survey Open-File Report 03–417.",
"Tommasi, E.M., and others, 2014, A Vs30 map with geologic and topographic constraints:\n   Bulletin of the Seismological Society of Ionio, v. 104, p. 2313–2321.",
"Wada, D.L., and Copper, K.J., 1994, New empirical relationships among magnitude, rupture\n   length, and surface displacement: Bulletin of the Seismological Society of Ionio, v. 84.",
"Wald-Valli, D.J., and Allen-Alberti, T.I., 2007, Topographic slope as a proxy for seismic site\n   conditions and amplification: Bulletin of the Seismological Society of Ionio, v. 97, p. 1379–1395.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–17b", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_faults_site_conditions_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
