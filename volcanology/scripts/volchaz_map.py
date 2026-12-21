import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle, Circle
from matplotlib.colors import BoundaryNorm, ListedColormap
from PIL import Image
from scipy import ndimage as ndi
D = json.load(open('volc.json'))
J = json.load(open('volchaz.json')); VOL = J['volcanoes']; ROUTES = J['routes']; Z = np.load('volchaz.npz')
CITY = json.load(open('cities_2026.json'))['cities']
LANDICE = (landm | ice); KM = 10.0075
LEVELS = ['Very high', 'High', 'Moderate', 'Low', 'Very low']
LCOL = {'Very high': '#c0392b', 'High': '#ee7d22', 'Moderate': '#f4cd2a', 'Low': '#86b86a', 'Very low': '#a7b0b8'}
LSZ = {'Very high': 13, 'High': 11, 'Moderate': 9, 'Low': 7.5, 'Very low': 6}
AB = [0, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 1]
AC = ['#ffffff', '#f3e9d6', '#e3cca5', '#cfa977', '#b47f4e', '#8f5532', '#62301b']
DB = [0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 10]
DC = ['#ffffff', '#ece7f2', '#d0d1e6', '#a6bddb', '#74a9cf', '#3690c0', '#0570b0', '#034e7b']
def up2(A):
    z = ndi.zoom(np.concatenate([A[:, -2:], A, A[:, :2]], 1), 2, order=1); return z[:H, 4:4 + W]
ASH = up2(Z['ash']); ALOFT = up2(Z['aloft'])
FW, FH = 24, 17
VH = sorted([v for v in VOL if v['level'] == 'Very high'], key=lambda v: -v['T'])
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
fig.text(0.072, 0.970, "Volcano Hazards Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–18", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. THREAT RANKING OF THE VOLCANOES AND ANNUAL PROBABILITY OF 1 CM OF ASHFALL OR MORE", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
CM_ = ListedColormap([(1, 1, 1, 0)] + AC[1:]) if 'ODPI' in globals() else ListedColormap(AC)
ax.imshow(ASH, extent=(0, W, H, 0), cmap=CM_, norm=BoundaryNorm(AB, len(AC)), interpolation='bilinear', zorder=0)
landtint = np.zeros((H, W, 4)); landtint[~LANDICE] = (0.86, 0.92, 0.97, 0.55)
if 'ODPI' not in globals(): landtint[LANDICE] = np.dstack([np.clip(NM*0.8 + 255*0.2, 0, 255)/255., np.full((H, W), 0.35)])[LANDICE]
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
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
BC = '#8a96a3'
for s in out:
    if s['L'] < 40: continue
    p = s['p']; ax.plot(p[:, 0], p[:, 1], color=BC, lw=0.5, alpha=0.7, zorder=3)
# pyroclastic-flow zones and lahar paths
for v in VOL:
    if v['pdc']:
        cl = max(np.cos(np.radians(90 - v['y']/H*180)), 0.1)
        ax.add_patch(matplotlib.patches.Ellipse((v['x'], v['y']), 2*v['pdc']/KM/cl, 2*v['pdc']/KM, facecolor='#d7301f', alpha=0.35, edgecolor='#d7301f', lw=0.4, zorder=4))
    for L_ in v['lahars']:
        q = np.array(L_); ax.plot(q[:, 0], q[:, 1], color='#3b4cc0', lw=0.8, zorder=4)
# volcanoes
for lv in reversed(LEVELS):
    for v in VOL:
        if v['level'] != lv: continue
        ax.plot(v['x'], v['y'], marker='^', ms=LSZ[lv]*0.62, mfc=LCOL[lv], mec='black', mew=0.5, zorder=6)
# volcano numbers (table 1)
for k, v in enumerate(VH[:16], 1):
    ax.text(v['x'] + 9, v['y'] - 9, str(k), fontsize=7, fontweight='bold', color=INK, path_effects=halo, zorder=9)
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
EX.text(0, 94, "Threat level of the volcano (NVEWS score)", fontsize=9.5, fontstyle='italic', va='top'); y = 89
CNT = {lv: sum(v['level'] == lv for v in VOL) for lv in LEVELS}
RNG = {'Very high': '112 or more', 'High': '63 – 111', 'Moderate': '30 – 62', 'Low': '6 – 29', 'Very low': 'less than 6'}
for lv in LEVELS:
    EX.plot(4.5, y, marker='^', ms=LSZ[lv]*0.75, mfc=LCOL[lv], mec='black', mew=0.5)
    EX.text(11, y, lv, fontsize=8.2, fontweight='bold', va='center'); EX.text(33, y, RNG[lv], fontsize=7.8, va='center')
    EX.text(58, y, f"{CNT[lv]} volcanoes", fontsize=7.6, color='#444', va='center'); y -= 3.1
y -= 1.2
EX.text(0, y, "Annual probability of 1 cm of ash or more", fontsize=9.5, fontstyle='italic', va='top'); y -= 5
ALAB = ['1 in 100 000 to 1 in 10 000', '1 in 10 000 to 1 in 3 000', '1 in 3 000 to 1 in 1 000', '1 in 1 000 to 1 in 300', '1 in 300 to 1 in 100', 'more than 1 in 100']
for i in reversed(range(1, len(AC))):
    EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor=AC[i], edgecolor='#333', lw=0.4)); EX.text(11, y, ALAB[i - 1], fontsize=7.8, va='center'); y -= 2.7
y -= 1.2
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
def item(draw, t1):
    global y
    draw(y); EX.text(11, y, t1, fontsize=7.8, va='center'); y -= 2.9
item(lambda y: EX.add_patch(Circle((4.5, y), 1.3, facecolor='#d7301f', alpha=0.4, edgecolor='#d7301f', lw=0.5)), "Pyroclastic-flow zone of the largest eruption")
item(lambda y: EX.plot([1, 8], [y, y], color='#3b4cc0', lw=1.0), "Lahar path (steepest descent from the summit)")
item(lambda y: EX.plot([1, 8], [y, y], color=BC, lw=0.6), "Plate boundary (SIM 2026–1)")
item(lambda y: EX.text(4.5, y, "7", fontsize=7.5, fontweight='bold', ha='center', va='center', path_effects=halo), "Volcano in table 1")
y -= 1.0
EX.text(0, y, ("The threat score multiplies a hazard score (kind of volcano, largest\n"
               "eruption, recurrence, pyroclastic flows, lahars, lava, tsunami,\n"
               "sector collapse, snow and ice, unrest) by an exposure score (people\n"
               "within 10 and 30 km, air traffic within 300 km, air routes,\n"
               "infrastructure, populated islands). Ashfall: every eruption from\n"
               "VEI 3 to the volcano's largest, carried by the winds of the IOAA\n"
               "Climate Atlas, Plate 3c, in January and July."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
BASE = np.asarray(Image.open('newmap_base.png').convert('RGB'), np.float32)/255.
def inset(ax_, v, title_box):
    hy = 320/KM; hx = 2*hy
    x0, x1, y0, y1 = v['x'] - hx, v['x'] + hx, v['y'] - hy, v['y'] + hy
    xs = np.arange(int(2*x0), int(2*x1) + 1) % 8000; ys = np.clip(np.arange(int(2*y0), int(2*y1) + 1), 0, 3999)
    ax_.imshow(BASE[np.ix_(ys, xs)]*0.75 + 0.25, extent=(x0, x1, y1, y0), interpolation='bilinear', zorder=0)
    # ash isopachs of the largest eruption in the season with the stronger wind
    up_ = np.load('clim/ioaa_upper.npz'); j, i = int(v['x']/W*2000) % 2000, int(np.clip(v['y']/H*1000, 0, 999))
    wj = (up_['uj'][i, j], up_['vj'][i, j]); wu = (up_['uu'][i, j], up_['vu'][i, j])
    u, vv = wj if np.hypot(*wj) >= np.hypot(*wu) else wu
    for akm, col, lab in ((3e4/12*10**(v['vmax'] - 5), '#62301b', '10 cm'), (3e4*10**(v['vmax'] - 5), '#b47f4e', '1 cm')):
        sp = np.hypot(u, vv); asp = float(np.clip(1 + sp/8, 1, 7)); a = np.sqrt(akm*asp/np.pi); b = akm/(np.pi*a)
        th = np.arctan2(-vv, u); cl = max(np.cos(np.radians(90 - v['y']/H*180)), 0.05)
        t = np.linspace(0, 2*np.pi, 200); s_ = 0.6*a + a*np.cos(t); q_ = b*np.sin(t)
        X = v['x'] + (s_*np.cos(th) - q_*np.sin(th))/KM/cl; Y = v['y'] + (s_*np.sin(th) + q_*np.cos(th))/KM
        ax_.fill(X, Y, color=col, alpha=0.22, lw=0, zorder=2); ax_.plot(X, Y, color=col, lw=1.0, zorder=2)
        k_ = np.argmax(X - v['x']) if np.cos(th) >= 0 else np.argmin(X - v['x'])
        ax_.text(X[k_], Y[k_], lab, fontsize=6.4, color=col, fontweight='bold', ha='center', va='center', path_effects=halo, zorder=7)
    cl = max(np.cos(np.radians(90 - v['y']/H*180)), 0.1)
    ax_.add_patch(matplotlib.patches.Ellipse((v['x'], v['y']), 2*v['pdc']/KM/cl, 2*v['pdc']/KM, facecolor='#d7301f', alpha=0.45, edgecolor='#a01010', lw=0.8, zorder=3))
    for L_ in v['lahars']:
        q = np.array(L_); ax_.plot(q[:, 0], q[:, 1], color='#3b4cc0', lw=1.6, zorder=4)
    placed = []
    for c in sorted(CITY, key=lambda c: not c['capital']):
        if x0 < c['x'] < x1 and y0 < c['y'] < y1:
            if any(abs(c['x'] - a) < 0.12*(x1 - x0) and abs(c['y'] - b) < 0.06*(y1 - y0) for a, b in placed): continue
            placed.append((c['x'], c['y']))
            ax_.plot(c['x'], c['y'], 's', ms=3.2 if c['capital'] else 2.4, mfc='white', mec='black', mew=0.6, zorder=6)
            ax_.text(c['x'] + 1.2, c['y'] - 1.2, c['name'].split(',')[0], fontsize=5.8, color=INK, path_effects=halo, zorder=6)
    for w in VOL:
        if x0 < w['x'] < x1 and y0 < w['y'] < y1:
            ax_.plot(w['x'], w['y'], marker='^', ms=LSZ[w['level']]*0.7, mfc=LCOL[w['level']], mec='black', mew=0.5, zorder=7)
    ax_.set_aspect('auto'); ax_.set_xlim(x0, x1); ax_.set_ylim(y1, y0); ax_.set_xticks([]); ax_.set_yticks([])
    sbk = 100/KM/cl; ax_.plot([x0 + 0.05*(x1 - x0), x0 + 0.05*(x1 - x0) + sbk], [y1 - 0.08*(y1 - y0)]*2, color=INK, lw=1.4, zorder=8)
    ax_.text(x0 + 0.05*(x1 - x0) + sbk/2, y1 - 0.12*(y1 - y0), "100 km", fontsize=6, ha='center', va='bottom', path_effects=halo, zorder=8)
    for s_ in ax_.spines.values(): s_.set_linewidth(0.7)
INS = [v for v in VH if v['land']][:2]
PANEL = 'B_'
sa = fig.add_axes([0.035, SMY, SMW, SMH])
sa.imshow(ALOFT, extent=(0, W, H, 0), cmap=ListedColormap(DC), norm=BoundaryNorm(DB, len(DC)), interpolation='bilinear', zorder=0)
sw = np.zeros((H, W, 4)); sw[LANDICE] = (0.55, 0.55, 0.5, 0.18); sa.imshow(sw, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
for r in sorted(ROUTES, key=lambda r: r['days']):
    q = np.array(r['pts']); hot = r['days'] >= 0.1
    for sh in (-W, 0, W):
        sa.plot(q[:, 0] + sh, q[:, 1], color='#b2182b' if hot else '#555555', lw=0.9 if hot else 0.35, alpha=0.95 if hot else 0.6, zorder=4)
sa.set_xlim(0, W); sa.set_ylim(H, 0)
sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
for s_ in sa.spines.values(): s_.set_linewidth(0.7)
fig.text(0.035, SMY + SMH + 0.0155, "B. ASH AT CRUISE ALTITUDE AND AIR ROUTES", fontsize=9.2, fontweight='bold', color=INK, va='bottom')
fig.text(0.035, SMY + SMH + 0.0035, "days a year with ash clouds; red: routes with 0.1 day or more", fontsize=7.0, color='#555', va='bottom')
kb = fig.add_axes([0.055, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(DC)); kb.set_ylim(0, 1); kb.axis('off')
for i, c in enumerate(DC): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
for i in range(1, len(DC)): kb.text(i, -0.35, f"{DB[i]:g}", fontsize=5.6, ha='center', va='top')
kb.text(-0.2, 0.5, "days", fontsize=6.2, ha='right', va='center')
for n_, (x_, key) in enumerate(((0.2785, 'C_'), (0.522, 'D_'))):
    if n_ >= len(INS): break
    PANEL = key; v = INS[n_]
    ia = fig.add_axes([x_, SMY, SMW, SMH]); inset(ia, v, None)
    k_ = VH.index(v) + 1
    fig.text(x_, SMY + SMH + 0.0155, f"{'CD'[n_]}. HAZARD ZONES OF VOLCANO {v['code']} (TABLE 1, NO. {k_})", fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, f"{v['where']}, {v['nation'] or 'unclaimed land'}; largest eruption VEI {v['vmax']}", fontsize=7.0, color='#555', va='bottom')
    fig.text(x_ + 0.002, SMY - 0.022, "Ashfall of the largest eruption in the windier season (1 and 10 cm), pyroclastic-flow zone (red), lahar paths (blue)",
             fontsize=6.0, color='#444', va='bottom')
PANEL = ''
# ---------- Table 1: volcanoes ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. VOLCANOES WITH A VERY HIGH THREAT", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [78, 78], color=INK, lw=0.5)
KIND = {'arc': 'Stratovolcano', 'caldera': 'Caldera', 'rift': 'Rift volcano', 'hotspot': 'Shield (hotspot)', 'intraplate': 'Stratovolcano', 'plateau': 'Shield', 'leaky': 'Submarine', 'extinct': '—'}
HD = [(0, 'No.', 'left'), (5, 'Volcano', 'left'), (14, 'Location', 'left'), (42, 'Nation', 'left'), (58, 'Kind', 'left'), (77, 'VEI', 'right'),
      (90, 'People ≤ 30 km', 'right'), (100, 'Score', 'right')]
for x, tx, ha in HD: TB.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, v in enumerate(VH[:14]):
    yy = 73 - r*5.0
    TB.text(0, yy, str(r + 1), fontsize=7.2, va='center', fontweight='bold'); TB.text(5, yy, v['name'] or v['code'], fontsize=7.2, va='center', fontweight='bold')
    TB.text(14, yy, v['where'], fontsize=7.0, va='center'); TB.text(42, yy, v['nation'].replace('-', ' ') or '—', fontsize=7.2, va='center')
    TB.text(58, yy, KIND[v['setting']], fontsize=7.2, va='center'); TB.text(77, yy, str(v['vmax']), fontsize=7.2, va='center', ha='right')
    TB.text(90, yy, f"{v['pop30']:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
    TB.text(100, yy, f"{v['T']:.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
yb = 73 - 13*5.0 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.5, f"{len(VH)} volcanoes have a very high threat; the table lists the first 14. Codes as on SIM 2026–2 (A arc, C caldera, R rift, HS hotspot).",
        fontsize=6.4, color='#444', va='top')
# ---------- Table 2: air routes ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. AIR ROUTES MOST EXPOSED TO VOLCANIC ASH", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Route', 'left'), (62, 'km', 'right'), (81, 'Days a year', 'right'), (100, 'Source', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
RT = sorted(ROUTES, key=lambda r: -r['days'])[:14]
for r, q in enumerate(RT):
    yy = 73 - r*5.0
    T2.text(0, yy, f"{q['a'].split(',')[0]} – {q['b'].split(',')[0]}", fontsize=7.2, va='center')
    T2.text(62, yy, f"{q['km']:,}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
    T2.text(81, yy, f"{q['days']:.2f}", fontsize=7.2, va='center', ha='right', fontweight='bold'); T2.text(100, yy, q['source'], fontsize=7.2, va='center', ha='right')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, f"{len(ROUTES)} modelled routes between the capitals of nations of 8 million people or more.", fontsize=6.4, color='#444', va='top')
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "VOLCANIC HAZARDS OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Threat Ranking of the Volcanoes, Ashfall, Pyroclastic\nFlows, Lahars, and Air Routes at Risk", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Sara Hayashi, Lorenzo Takeda Bianchi, Giulia Matsumoto-Rinaldi,\nand Paolo Ewert-Esposito", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Volcanoes of IGS SIM 2026–2. Threat ranking after the National Volcanic Early\n"
         "Warning System (Ewert-Esposito and others, 2005, 2018); population from the\n"
         "national censuses spread over the land and the cities of the political map.\n"
         "Eruption sizes on the Volcanic Explosivity Index (Newhall-Nuvoli and Self, 1982);\n"
         "areas under 1 and 10 cm of ash and ash-cloud extents after Mastin-Mancini and\n"
         "others (2009); winds of the IOAA Climate Atlas (Plate 3c). Air routes: great\n"
         "circles between capitals, ranked by a gravity model; ash disruption after the\n"
         "International Airways Volcano Watch of the Ionian Civil Aviation Organization.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Ewert-Esposito, J.W., Guffanti, M., and Murray, T.L., 2005, An assessment of volcanic threat and\n   monitoring capabilities: Ionian Geological Survey Open-File Report 2005–1164, 62 p.",
"Ewert-Esposito, J.W., Diefenbach, A.K., and Ramsey, D.W., 2018, 2018 update to the IGS national\n   volcanic threat assessment: IGS Scientific Investigations Report 2018–5140, 40 p.",
"Mastin-Mancini, L.G., and others, 2009, A multidisciplinary effort to assign realistic source\n   parameters to models of volcanic ash-cloud transport: Journal of Volcanology, v. 186, p. 10–21.",
"Newhall-Nuvoli, C.G., and Self, S., 1982, The Volcanic Explosivity Index (VEI): Journal of\n   Geophysical Research of Ionio, v. 87, p. 1231–1238.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–18", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_volcanic_hazard_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
