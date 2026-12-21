import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
D = json.load(open('volc.json'))
G = np.load('shaking.npz'); SJ = json.load(open('shaking.json'))
LANDICE = (landm | ice)
def up(A):
    """0.5 degree grid -> map grid, interpolated in log space, wrapping east-west"""
    a = np.log(np.maximum(A, 1e-4))
    a = np.concatenate([a[:, -2:], a, a[:, :2]], 1)
    z = ndi.zoom(a, (H/A.shape[0], W/A.shape[1]), order=3, mode='nearest')
    off = int(round(2*W/A.shape[1]))
    return np.exp(z[:H, off:off + W])
Q = up(G['pga2475'])
COLS = ['#ffffff', '#dceef6', '#b3dae9', '#8cc7c4', '#b9de95', '#eef08c', '#f9d35e', '#f7a643', '#ec6d2b', '#d23a22', '#a01c1c', '#62101a']
PB = [0, 0.02, 0.04, 0.08, 0.12, 0.16, 0.24, 0.32, 0.40, 0.60, 0.80, 1.00, 10]   # PGA, g
SB = [0, 0.04, 0.08, 0.16, 0.24, 0.32, 0.48, 0.64, 0.80, 1.20, 1.60, 2.00, 10]   # spectral acceleration, g
CMAP = ListedColormap(COLS); NORM = BoundaryNorm(PB, CMAP.N); SNORM = BoundaryNorm(SB, CMAP.N)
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
fig.text(0.072, 0.970, "Earthquake Hazards Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–17", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 2 (17a)", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. PEAK GROUND ACCELERATION WITH A 2% PROBABILITY OF EXCEEDANCE IN 50 YEARS (RETURN PERIOD ABOUT 2,475 YEARS)",
         fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
CM_ = ListedColormap([(1, 1, 1, 0)] + COLS[1:]) if 'ODPI' in globals() else CMAP
ax.imshow(Q, extent=(0, W, H, 0), cmap=CM_, norm=NORM, interpolation='bilinear', zorder=0)
landtint = np.zeros((H, W, 4)); landtint[~LANDICE] = (0.86, 0.92, 0.97, 0.45)
if 'ODPI' not in globals(): landtint[LANDICE] = np.dstack([np.clip(NM*0.86 + 255*0.14, 0, 255)/255., np.full((H, W), 0.32)])[LANDICE]
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
QS = ndi.zoom(Q, 0.25, order=1); yy_, xx_ = np.mgrid[0:QS.shape[0], 0:QS.shape[1]]
ax.contour((xx_ + 0.5)*4, (yy_ + 0.5)*4, QS, levels=[0.1, 0.4, 0.8], colors='#2b2b2b', linewidths=[0.3, 0.4, 0.5], alpha=0.55, zorder=3)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.45, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.45, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# plate boundaries (thin, for context)
def runs(cls_, minlen=22):
    c = list(cls_); changed = True
    while changed:
        changed = False; i = 0; R = []
        while i < len(c):
            j = i
            while j < len(c) and c[j] == c[i]: j += 1
            R.append([i, j, c[i]]); i = j
        for k, (i, j, v) in enumerate(R):
            if j - i < minlen and len(R) > 1:
                nb_ = R[k-1][2] if k > 0 else R[k+1][2]
                if 0 < k < len(R) - 1 and (R[k+1][1] - R[k+1][0]) > (R[k-1][1] - R[k-1][0]): nb_ = R[k+1][2]
                for q in range(i, j): c[q] = nb_
                changed = True; break
    R = []; i = 0
    while i < len(c):
        j = i
        while j < len(c) and c[j] == c[i]: j += 1
        R.append((i, j, c[i])); i = j
    return R
BC = '#111111'
for s in out:
    if s['L'] < 40: continue
    p, t, n = s['p'], s['t'], s['n']
    for i, j, c in runs(s['cls']):
        seg = p[i:min(j + 1, len(p))]
        if len(seg) < 2: continue
        ca = s['ca'][i:j].mean(); cb = s['cb'][i:j].mean()
        if c == 'D': ax.plot(seg[:, 0], seg[:, 1], color=BC, lw=1.1, ls=(0, (1.2, 1.2)), alpha=0.8, zorder=4); continue
        ax.plot(seg[:, 0], seg[:, 1], color=BC, lw=0.8, alpha=0.85, zorder=4)
        if c == 'C':
            over = 1 if cb >= ca else -1; sides = [over] if not (ca > 0.42 and cb > 0.42) else [1, -1]
            for q, m in enumerate(range(i + 12, j, 24)):
                if m >= len(p): break
                sg = sides[q % len(sides)]; c0 = p[m]; tt = t[m]; nn = n[m]*sg; sz = 12
                ax.add_patch(Polygon([c0 - tt*sz/2, c0 + tt*sz/2, c0 + nn*sz*0.9], closed=True, color=BC, lw=0, alpha=0.85, zorder=4))
for r_ in D['IRIFT']:
    pp = np.array(r_['pts']); ax.plot(pp[:, 0], pp[:, 1], color=BC, lw=0.9, ls=(0, (1.2, 1.2)), alpha=0.8, zorder=4)
# capitals
CAPS = sorted(SJ['capitals'], key=lambda c: -c['pga2475'])[:14]
for k, c in enumerate(CAPS, 1):
    ax.add_patch(Rectangle((c['x'] - 6, c['y'] - 6), 12, 12, facecolor='white', edgecolor=BC, lw=0.9, zorder=8))
    ax.text(c['x'] + 10, c['y'] - 10, str(k), fontsize=7, fontweight='bold', color=BC, path_effects=halo, zorder=9)
# plate names
LAB = {2: [(265, 925), (3850, 960)], 1: [(1800, 190)], 86: [(2000, 1735)], 14: [(1840, 1130)], 11: [(2470, 900)], 4: [(3220, 640)], 59: [(3250, 1290)], 48: [(1150, 1330)]}
def spaced(s): return ' '.join(s.upper())
for k, L in LAB.items():
    for (x, y) in L:
        nm = spaced(NAMES[k]) + ("\nP L A T E" if (k == 2 and x > 3000) else "  P L A T E")
        ax.text(x, y, nm, ha='center', va='center', fontsize=10, fontweight='bold', color='#222', alpha=0.75, linespacing=1.1, path_effects=halo, zorder=6)
# scale bar
axpos = ax.get_position(); km_per_fig = 40030/axpos.width
sb = fig.add_axes([0.765, 0.404, (6000*1.12)/km_per_fig, 0.022]); sb.axis('off'); sb.set_xlim(0, 6000*1.12); sb.set_ylim(0, 1)
for i, x0 in enumerate(range(0, 6000, 1000)):
    sb.add_patch(Rectangle((x0, 0.45), 1000, 0.18, facecolor=INK if i % 2 == 0 else 'white', edgecolor=INK, lw=0.6))
    sb.text(x0, 0.95, f"{x0:,}".replace(',', ' '), fontsize=7, ha='center', va='center')
sb.text(6000, 0.95, "6 000 km", fontsize=7, ha='left', va='center')
sb.text(0, 0.05, "SCALE AT THE EQUATOR ≈ 1:" + f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',', ' ') + "   (equirectangular projection)", fontsize=7, va='center')
# ---------- EXPLANATION ----------
EX = fig.add_axes([0.765, 0.45, 0.22, 0.47]); EX.set_xlim(0, 100); EX.set_ylim(0, 100); EX.axis('off')
EX.text(0, 99.5, "EXPLANATION", fontsize=13, fontweight='bold', va='top')
EX.text(0, 94, "Ground motion on firm rock (Vs30 = 760 m/s),\nin g (1 g = 9.81 m/s²)", fontsize=9.5, fontstyle='italic', va='top', linespacing=1.2)
EX.text(11, 86.5, "PGA\n(maps A, B)", fontsize=7.6, fontweight='bold', va='center', linespacing=1.1)
EX.text(35, 86.5, "SA 0.2 s, 1.0 s\n(maps C, D)", fontsize=7.6, fontweight='bold', va='center', linespacing=1.1)
EX.text(63, 86.5, "Perceived shaking\n(PGA)", fontsize=7.6, fontweight='bold', va='center', linespacing=1.1)
def rng_(b, i): return f"more than {b[i]:.2f}" if i == len(b) - 2 else f"{b[i]:.2f} – {b[i+1]:.2f}"
FEEL = ['Not felt to weak', 'Light', 'Light to moderate', 'Moderate', 'Strong', 'Strong', 'Very strong', 'Very strong', 'Severe', 'Severe', 'Violent', 'Extreme']
y = 81
for i in reversed(range(len(COLS))):
    EX.add_patch(Rectangle((1, y - 1.25), 7, 2.5, facecolor=COLS[i], edgecolor='#333', lw=0.4))
    EX.text(11, y, rng_(PB, i), fontsize=8.0, fontweight='bold', va='center'); EX.text(35, y, rng_(SB, i), fontsize=8.0, va='center')
    EX.text(63, y, FEEL[i], fontsize=7.4, color='#444', va='center'); y -= 2.85
y -= 1.5
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
def item(draw, t1):
    global y
    draw(y); EX.text(11, y, t1, fontsize=8.2, va='center'); y -= 3.4
item(lambda y: EX.add_patch(Rectangle((2.8, y - 1.0), 3.4, 2.0, facecolor='white', edgecolor=BC, lw=0.8)), "National capital (table 1)")
item(lambda y: EX.plot([1, 8], [y, y], color='#2b2b2b', lw=0.5, alpha=0.7), "PGA isoline, map A (0.1, 0.4, 0.8 g)")
def _sub(y):
    EX.plot([1, 8], [y, y], color=BC, lw=0.8)
    for xx in (2.8, 6.2): EX.add_patch(Polygon([(xx - 0.8, y), (xx + 0.8, y), (xx, y + 1.6)], color=BC, lw=0))
item(_sub, "Subduction zone or collision")
item(lambda y: EX.plot([1, 8], [y, y], color=BC, lw=0.8), "Transform boundary")
item(lambda y: EX.plot([1, 8], [y, y], color=BC, lw=1.1, ls=(0, (1.2, 1.2))), "Spreading ridge or rift")
y -= 1.2
EX.text(0, y, "How to read the maps", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.2
EX.text(0, y, ("Each map gives the shaking that has the stated chance of\n"
               "being exceeded at a place in 50 years: 2% (once in about\n"
               "2,475 years, the 'maximum considered earthquake' of the\n"
               "building codes) or 10% (once in about 475 years).\n"
               "PGA is the peak acceleration of the ground; SA is the\n"
               "response of a building with that natural period: 0.2 s\n"
               "for low stiff buildings (one to three storeys), 1.0 s for\n"
               "taller ones (about ten storeys). Design values are two\n"
               "thirds of maps C and D. Soft soils amplify the shaking\n"
               "(sheet 2, 17b); values here are for firm rock."), fontsize=7.3, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.225; SMH = SMW*FW/FH/2; SMY = 0.212
SM = [(0.035, 'B_', up(G['pga475']), NORM, "B. PGA, 10% PROBABILITY OF EXCEEDANCE IN 50 YEARS", "return period about 475 years"),
      (0.275, 'C_', up(G['sa02_2475']), SNORM, "C. SPECTRAL ACCELERATION AT 0.2 s, 2% IN 50 YEARS", "short-period motion: low, stiff buildings"),
      (0.515, 'D_', up(G['sa10_2475']), SNORM, "D. SPECTRAL ACCELERATION AT 1.0 s, 2% IN 50 YEARS", "long-period motion: tall buildings, bridges")]
for x_, key, A, nrm, ttl, sub in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(A, extent=(0, W, H, 0), cmap=CMAP, norm=nrm, interpolation='bilinear', zorder=0)
    sw = np.zeros((H, W, 4)); sw[~LANDICE] = (0.86, 0.92, 0.97, 0.35); sa.imshow(sw, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.2)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.2)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.022, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.009, sub, fontsize=7.2, color='#555', va='bottom')
PANEL = ''
# ---------- Table 1: capitals ----------
TB = fig.add_axes([0.035, 0.030, 0.38, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. NATIONAL CAPITALS WITH THE STRONGEST EXPECTED SHAKING", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [78, 78], color=INK, lw=0.5)
HD = [(0, 'No.', 'left'), (6, 'Capital', 'left'), (34, 'Nation', 'left'), (66, 'PGA 10%', 'right'), (77, 'PGA 2%', 'right'), (88.5, 'SA 0.2 s', 'right'), (100, 'SA 1.0 s', 'right')]
for x, tx, ha in HD: TB.text(x, 83, tx, fontsize=7.6, fontweight='bold', va='center', ha=ha)
rows = CAPS[:14]; rh = 74/7.4
for r, c in enumerate(rows):
    col, rr = divmod(r, 14)
    yy = 73 - rr*5.0
    TB.text(0, yy, str(r + 1), fontsize=7.4, va='center', fontweight='bold'); TB.text(6, yy, c['capital'], fontsize=7.4, va='center')
    TB.text(34, yy, c['nation'], fontsize=7.4, va='center')
    for x, k in ((66, 'pga475'), (77, 'pga2475'), (88.5, 'sa02_2475'), (100, 'sa10_2475')):
        TB.text(x, yy, f"{c[k]:.2f}", fontsize=7.4, va='center', ha='right', fontweight='bold' if k == 'pga2475' else 'normal')
yb = 73 - (len(rows) - 1)*5.0 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.5, "Values in g on firm rock; 10% and 2% probability of exceedance in 50 years.", fontsize=6.6, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.445, 0.030, 0.295, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. NATIONS MOST EXPOSED TO STRONG SHAKING", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (7, 'Nation', 'left'), (62, 'Land ≥ 0.4 g', 'right'), (81, 'Mean PGA', 'right'), (100, 'Highest', 'right')]:
    T2.text(x, 83, tx, fontsize=7.6, fontweight='bold', va='center', ha=ha)
NT = sorted([n for n in SJ['nations'] if n['name'] != 'Unattributed'], key=lambda n: (-n['share04'], -n['mean']))[:14]
for r, n_ in enumerate(NT):
    yy = 73 - r*5.0
    T2.text(0, yy, str(r + 1), fontsize=7.4, va='center', fontweight='bold'); T2.text(7, yy, n_['name'], fontsize=7.4, va='center')
    T2.text(62, yy, f"{100*n_['share04']:.0f}%", fontsize=7.4, va='center', ha='right', fontweight='bold')
    T2.text(81, yy, f"{n_['mean']:.2f}", fontsize=7.4, va='center', ha='right'); T2.text(100, yy, f"{n_['peak']:.2f}", fontsize=7.4, va='center', ha='right')
yb = 73 - (len(NT) - 1)*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Share of the national land and PGA (g), 2% in 50 years (map A).", fontsize=6.6, color='#444', va='top')
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "EXPECTED SHAKING ON EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Probabilistic Seismic Hazard: Peak Ground and\nSpectral Acceleration for Building Codes", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Kenji Ferraro, Giulia Matsumoto-Rinaldi, Marco Petrelli,\nand Yuki Shimizu-Conti", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
st = SJ.get('stats', {})
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Sources: the plate boundaries of IGS SIM 2026–1 and the source zones and\n"
         "maximum magnitudes of SIM 2026–4. Earthquake rates by moment balance\n"
         "(Kostrov-Ricci, 1974; Bird-Bassi and Kagan, 2004): rigidity × coupling ×\n"
         "seismogenic area × slip rate, as a truncated Gutenberg–Richter distribution\n"
         "(b = 1, M 5.0 to the zone maximum); intraplate and volcanic background.\n"
         "Ground motion: IGS-NGA shallow-crust model (Bozzorgnia and others, 2014)\n"
         "with subduction terms (Abrahamson-Amato and others, 2016); rupture length\n"
         "after Wada and Copper (1994). Hazard integrated on a 0.5° grid (Cornell-\n"
         "Conti, 1968; McGuire-Marino, 2004), epsilon truncated at 3σ; method of\n"
         "the Ionian National Seismic Hazard Model (Petrelli and others, 2020).")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Abrahamson-Amato, N., Gregor, N., and Addo, K., 2016, BC Hydro ground motion prediction\n   equations for subduction earthquakes: Earthquake Spectra of Ionio, v. 32, p. 23–44.",
"Bird-Bassi, P., and Kagan, Y.Y., 2004, Plate-tectonic analysis of shallow seismicity: Bulletin of\n   the Seismological Society of Ionio, v. 94, p. 2380–2399.",
"Bozzorgnia, Y., and others, 2014, IGS-NGA research program: Earthquake Spectra of Ionio,\n   v. 30, p. 973–987.",
"Cornell-Conti, C.A., 1968, Engineering seismic risk analysis: Bulletin of the Seismological\n   Society of Ionio, v. 58, p. 1583–1606.",
"Kostrov-Ricci, V.V., 1974, Seismic moment and energy of earthquakes, and seismic flow of rock:\n   Izvestiya, Physics of the Solid Eurth, v. 1, p. 23–44.",
"McGuire-Marino, R.K., 2004, Seismic hazard and risk analysis: Ionian Earthquake Engineering\n   Research Institute Monograph MNO-10, 221 p.",
"Petrelli, M.D., and others, 2020, The 2018 update of the Ionian National Seismic Hazard Model:\n   Earthquake Spectra of Ionio, v. 36, p. 5–41.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–17a", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_expected_shaking_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
