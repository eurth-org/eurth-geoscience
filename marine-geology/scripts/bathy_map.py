import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('bathy.npz'); GJ = json.load(open('bathy.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice; SEA = ~LANDICE
DEP = GR['depth'].astype(np.float32)
BOUNDS = [0, 200, 500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 11000]
COLS = ['#d6f1fb', '#b6e3f6', '#94d2ef', '#73bfe6', '#55a9da', '#3f92cc', '#2f7bbb', '#2465a6', '#1b4f8d', '#143b72', '#0d2851']
CMAP = ListedColormap(COLS); NORM = BoundaryNorm(BOUNDS, CMAP.N)
_w = np.cos(np.radians(90 - (np.arange(H) + 0.5)/H*180))[:, None]*np.ones((1, W))
HIST = [100*_w[SEA & (DEP >= a_) & (DEP < b_)].sum()/_w[SEA].sum() for a_, b_ in zip(BOUNDS[:-1], BOUNDS[1:])]
GEC = ['#cfeefa', '#9fd3ea', '#7fb9d9', '#5b8fbf', '#c9c4e6', '#e8a07a', '#e7d27d', '#b5562f', '#2b2b6e']
GRB_ = [0, 0.25, 0.5, 1, 2, 5, 90]; GRC_ = ['#f7fbff', '#d0e1f2', '#94c4df', '#4a98c9', '#1764ab', '#08306b']
RSB_ = [-5000, -1000, -500, -200, 200, 500, 1000, 5000]; RSC_ = ['#2166ac', '#67a9cf', '#d1e5f0', '#f7f7f7', '#fddbc7', '#ef8a62', '#b2182b']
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
fig.text(0.072, 0.970, "Coastal and Marine Hazards and Resources Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–25", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. BATHYMETRY OF THE OCEANS, WITH THE NAMES OF THE UNDERSEA FEATURES", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
ax.imshow(np.ma.masked_where(~SEA, DEP), extent=(0, W, H, 0), cmap=CMAP, norm=NORM, interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals():
    landtint[LANDICE] = np.dstack([np.clip(NM*0.75 + 255*0.25, 0, 255)/255., np.full((H, W), 1.0)])[LANDICE]; landtint[ice] = (1, 1, 1, 1)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
Dc = np.where(SEA, DEP, -100)[::2, ::2]
ax.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, Dc, levels=[1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000], colors='#0c2a4a', linewidths=0.25, alpha=0.45, zorder=3)
ax.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, Dc, levels=[200], colors='#3a6e94', linewidths=0.5, alpha=0.8, zorder=3)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# undersea features
FE = GJ['features']
for f in FE:
    if f['kind'] == 'Fracture zone':
        q = np.array(f['pts']); ax.plot(q[:, 0], q[:, 1], color='#d9e8f2', lw=0.8, ls=(0, (3, 2)), zorder=4)
    if f['kind'] == 'Mid-ocean ridge':
        q = np.array(f['pts']); br = np.where(np.hypot(*np.diff(q, axis=0).T) > 200)[0] + 1
        for qq in np.split(q, br): ax.plot(qq[:, 0], qq[:, 1], color='#c0392b', lw=1.1, alpha=0.85, zorder=4)
    if f['kind'] == 'Seamount chain':
        q = np.array(f['pts']); ax.scatter(q[::2, 0], q[::2, 1], s=5, marker='^', c='#f2e6a0', edgecolors='#3b3b3b', linewidths=0.3, zorder=5)
hz = (GR['zone'] == 4) & SEA
ax.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, hz[::2, ::2].astype(float), levels=[0.5], colors='#07152b', linewidths=0.6, zorder=4)
dp = GJ['total']['deepest']; ax.plot(dp['x'], dp['y'], marker='*', ms=9, color='#ffd22e', mec='#222', mew=0.6, zorder=8)
# feature names
PLACED = []
for g in json.load(open('geo_names_2026.json'))['labels']:
    if g['kind'] == 'ocean':
        t = ' '.join(g['name'].upper()); g['x'] = min(max(g['x'], len(t)*11 + 20), W - len(t)*11 - 20); ax.text(g['x'], g['y'], t, fontsize=10.5, fontstyle='italic', color='#e6f3fb', ha='center', va='center', alpha=0.9, zorder=8)
        PLACED.append((g['x'], g['y'], len(t)*10.5*1.4, 32))
def place(x, y, t, fs, col, style='italic', weight='normal', rot=0):
    w_, h_ = len(t)*fs*1.55, fs*3.0
    x = min(max(x, w_/2 + 10), W - w_/2 - 10)
    for (a, b, c, d) in PLACED:
        if abs(x - a) < (w_ + c)/2 and abs(y - b) < (h_ + d)/2: return False
    PLACED.append((x, y, w_, h_))
    ax.text(x, y, t, fontsize=fs, fontstyle=style, fontweight=weight, color=col, ha='center', va='center', rotation=rot,
            path_effects=[matplotlib.patheffects.withStroke(linewidth=1.6, foreground='#eaf6fc')], zorder=9)
    return True
ORDER = ['Mid-ocean ridge', 'Trench', 'Deep', 'Abyssal plain', 'Plateau', 'Seamount chain', 'Fracture zone']
FS = {'Mid-ocean ridge': 7.4, 'Trench': 6.6, 'Deep': 6.6, 'Abyssal plain': 6.4, 'Plateau': 6.2, 'Seamount chain': 6.0, 'Fracture zone': 5.6}
CC = {'Mid-ocean ridge': '#7a1f12', 'Trench': '#0b1d3a', 'Deep': '#0b1d3a', 'Abyssal plain': '#123a63', 'Plateau': '#123a63', 'Seamount chain': '#3a2f00', 'Fracture zone': '#2b4a66'}
SHOWN = []
for k in ORDER:
    for f in sorted([f for f in FE if f['kind'] == k], key=lambda f: -(f.get('length', 0) + f.get('area', 0)/100 + f.get('depth', 0))):
        x, y = f['x'], f['y'] + (14 if k == 'Trench' else 0)
        if place(x, y, f['name'], FS[k], CC[k], weight='bold' if k in ('Mid-ocean ridge',) else 'normal'): SHOWN.append(f['name'])
place(dp['x'], dp['y'] - 22, f"{GJ['total']['deepest']['depth']:,.0f} m".replace(',', ' '), 6.4, '#0b1d3a', style='normal', weight='bold')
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
EX.text(0, 94, "Depth below sea level, in metres", fontsize=9.5, fontstyle='italic', va='top')
labs = ['0 – 200', '200 – 500', '500 – 1 000', '1 000 – 2 000', '2 000 – 3 000', '3 000 – 4 000', '4 000 – 5 000', '5 000 – 6 000', '6 000 – 7 000', '7 000 – 8 000', 'More than 8 000']
zone = ['Epipelagic', 'Mesopelagic', '', 'Bathypelagic', '', '', 'Abyssopelagic', '', 'Hadalpelagic', '', '']
y = 89
for c_, l_, z_, hh in zip(COLS, labs, zone, HIST):
    EX.add_patch(Rectangle((1, y - 1.2), 7, 2.4, facecolor=c_, edgecolor='#333', lw=0.4))
    EX.text(11, y, l_, fontsize=8.0, fontweight='bold', va='center'); EX.text(36, y, f"{hh:.1f}% of the ocean", fontsize=7.0, color='#444', va='center')
    if z_: EX.text(64, y, z_ + " zone", fontsize=7.0, color='#444', va='center', fontstyle='italic')
    y -= 2.95
y -= 1.2
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.4
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.4 if t2 else 3.1
item(lambda y: EX.plot([1, 8], [y, y], color='#0c2a4a', lw=0.4, alpha=0.6), "Depth contour", "Every 1 000 m; the 200 m contour, the edge of the shelf, in blue")
item(lambda y: EX.plot([1, 8], [y, y], color='#07152b', lw=0.8), "Edge of the hadal zone", "Trench floors deeper than 6 000 m")
item(lambda y: EX.plot([1, 8], [y, y], color='#c0392b', lw=1.3), "Axis of a mid-ocean ridge or rise")
item(lambda y: EX.plot([1, 8], [y, y], color='#9db4c8', lw=0.9, ls=(0, (3, 2))), "Fracture zone")
item(lambda y: EX.scatter([2.5, 4.5, 6.5], [y]*3, s=12, marker='^', c='#f2e6a0', edgecolors='#3b3b3b', linewidths=0.4), "Seamount chain", "Along the tracks of the hotspots")
item(lambda y: EX.plot([4.5], [y], marker='*', ms=9, color='#ffd22e', mec='#222', mew=0.6), "Deepest point of the oceans")
y -= 0.6
EX.text(0, y, ("Names of undersea features after the rules of the IHO-IOC GEBCO\n"
               "Sub-Committee on Undersea Feature Names: a specific term taken\n"
               "from a nearby geographic feature, then the generic term."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3))*0.93; m = cls >= 0; im[m] = rgb[cls[m]]
    im[LANDICE] = (0.86, 0.86, 0.84) if 'ODPI' not in globals() else (1, 1, 1); return im
lc = lambda A, B, msk: np.where(msk, np.digitize(A, B[1:-1]), -1)
RES = GR['res'].astype(np.float32)
SM = [(0.035, 'B_', classimg(GR['geo'].astype(int), GEC), "B. SEAFLOOR GEOMORPHIC PROVINCES", "after the global map of the seafloor of Harris and others (2014)", GJ['geo_names'], GEC, 'cat'),
      (0.2785, 'C_', classimg(lc(GR['grad']/100, GRB_, SEA), GRC_), "C. GRADIENT OF THE SEAFLOOR", "steepness of the floor, degrees: shelves and plains are flat, slopes and trenches steep", GRB_, GRC_, '°'),
      (0.522, 'D_', classimg(lc(RES, RSB_, SEA & (RES > -30000)), RSC_), "D. RESIDUAL DEPTH OF THE OCEAN FLOOR", "depth expected from its age less the depth, m: red is shallower (swells, plateaus)", RSB_, RSC_, 'm')]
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
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=6.6, color='#555', va='bottom')
    if unit == 'cat':
        kb = fig.add_axes([x_, SMY - 0.040, SMW, 0.020]); kb.set_xlim(0, 3); kb.set_ylim(0, 3); kb.axis('off')
        for i, (t, c) in enumerate(zip(bnd, cols)):
            cx, cy = i % 3, 2 - i//3
            kb.add_patch(Rectangle((cx + 0.02, cy + 0.2), 0.13, 0.6, facecolor=c, edgecolor='#333', lw=0.3)); kb.text(cx + 0.19, cy + 0.5, t, fontsize=5.6, va='center')
        continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:+g}" if unit == 'm' else f"{bnd[i]:g}", fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: trenches ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THE DEEPEST TRENCHES", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (4, 'Trench', 'left'), (34, 'Deepest point', 'left'), (70, 'Depth, m', 'right'), (86, 'Location', 'right'), (100, 'Length, km', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
TR = sorted([f for f in FE if f['kind'] == 'Trench'], key=lambda f: -f['depth'])[:12]
for r, f in enumerate(TR):
    yy = 75 - r*5.6; la = 90 - (f['deep'][1] + 0.5)/H*180; lo_ = (f['deep'][0] + 0.5)/W*360 - 180
    TB.text(0, yy, str(r + 1), fontsize=7.2, va='center', fontweight='bold'); TB.text(4, yy, f['name'], fontsize=7.2, va='center')
    TB.text(34, yy, f['deepname'], fontsize=7.2, va='center', fontstyle='italic')
    TB.text(70, yy, f"{f['depth']:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(86, yy, f"{abs(la):.0f}°{'N' if la >= 0 else 'S'} {abs(lo_):.0f}°{'E' if lo_ >= 0 else 'W'}", fontsize=7.2, va='center', ha='right')
    TB.text(100, yy, f"{round(f['length'], -1):,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
yb = 75 - (len(TR) - 1)*5.6 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "Trenches named after the nation on their landward side, or a nearby sea. The map's own DragonRyders Deep is kept as named by the cartographers.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: oceans ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. THE OCEANS OF EURTH", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Ocean', 'left'), (44, 'Million km²', 'right'), (60, 'Mean, m', 'right'), (78, 'Deepest, m', 'right'), (100, 'Million km³', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
OS = sorted(GJ['oceans'], key=lambda o: -o['area']); T_ = GJ['total']
for r, o in enumerate(OS + [dict(name='World ocean', area=T_['area'], mean=T_['mean'], max=T_['max'], vol=T_['vol'])]):
    yy = 73 - r*7.0; bold = 'bold' if r == len(OS) else 'normal'
    if r == len(OS): T2.plot([0, 100], [yy + 3.5, yy + 3.5], color=INK, lw=0.5)
    T2.text(0, yy, o['name'], fontsize=7.2, va='center', fontweight=bold)
    T2.text(44, yy, f"{o['area']/1e6:.1f}", fontsize=7.2, va='center', ha='right', fontweight=bold)
    T2.text(60, yy, f"{o['mean']:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight=bold)
    T2.text(78, yy, f"{o['max']:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight=bold)
    T2.text(100, yy, f"{o['vol']/1e6:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right', fontweight=bold)
yb = 73 - len(OS)*7.0 - 3.5; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Each ocean with its marginal seas, divided between the\nocean names of the map by the nearest name.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "BATHYMETRY OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Depths of the Oceans and the Names\nof the Undersea Features", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Giulia Weatherall-Sarti, Kenji Smith-Morandi, Elisa Becker-Ono,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Depths in the five zones of the IGS base map (0–200, 200–1 000, 1 000–4 000,\n"
         "4 000–6 000 m and deeper); inside each zone, the plate-cooling curve on the age\n"
         "of the ocean floor (SIM 2026–6), shelves, slopes and rises, trenches (SIM 2026–1),\n"
         "hotspot swells, seamounts and oceanic plateaus, after the methods of GEBCO.\n"
         "World ocean " + f"{GJ['total']['area']/1e6:.0f}" + " million km², mean depth " + f"{GJ['total']['mean']:,.0f}".replace(',', ' ') + " m, volume " + f"{GJ['total']['vol']/1e9:.2f}" + " billion km³.\n"
         "Names after IHO-IOC Bathymetric Publication B-6 (2019).")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"GEBCO Compilation Group, 2024, The GEBCO 2024 Grid—A continuous terrain model of the global\n   oceans and land: British Oceanographic Data Centre of Ionio, doi:10.5285/1c44ce99.",
"Harris-Marchetti, P.T., Macmillan-Brown, M., Rupp, J., and Baker, E.K., 2014, Geomorphology of the\n   oceans: Marine Geology of Ionio, v. 352, p. 4–24.",
"IHO-IOC, 2019, Standardization of undersea feature names (5th ed.): Bathymetric Publication B-6,\n   International Hydrographic Organization, 39 p.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–25", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_bathymetry_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
