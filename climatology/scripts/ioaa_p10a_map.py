"""IOAA Climate Atlas of Eurth, Plate 10a: tropical cyclone basins and tracks."""
import numpy as np, json, cv2
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, LinearSegmentedColormap
from matplotlib.patches import Rectangle
import matplotlib.patheffects as pe
from scipy import ndimage as ndi
from ioaa_layers import tag, mark, export
PANEL = ''
SMALLS = {}                                            # images of the small maps, for their overlays
plt.rcParams['font.family'] = 'Fira Sans'
INK = '#1a1a1a'; NAVY = '#0a3566'
halo = [pe.withStroke(linewidth=1.6, foreground='white')]
CY = np.load('ioaa_cyclone.npz'); DS = json.load(open('ioaa_cyclone.json'))['stats']
GEN = CY['gen']; TDEN = CY['tden']; MAXC = CY['maxc']; BAS = CY['basin']; BB = DS['basins']
from classes import C as KC
K8 = np.load('cls3.npy')                                                  # map of record, full resolution (8000 x 4000)
H, W = 1000, 2000
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
KCOL = np.array([c[2] for c in KC] + [(255, 255, 255)], np.uint8)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 10a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Tropical cyclones, sheet 1 of 2", fontsize=9.5, color='#555', va='center', ha='right')
mark('header', fig)
# ---------- maps ----------
def frame(ax):
    ax.set_xlim(0, W); ax.set_ylim(H, 0)
    for lon in range(-180, 181, 30): tag(PANEL+'grid', ax.axvline((lon+180)/360*W, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
    for lat in range(-90, 91, 30): tag(PANEL+'grid', ax.axhline((90-lat)/180*H, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
    ax.set_xticks([(l+180)/360*W for l in range(-180, 181, 60)])
    ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 60)], fontsize=7.5, color='#333')
    ax.set_yticks([(90-l)/180*H for l in range(-90, 91, 30)])
    ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=7.5, color='#333')
    ax.tick_params(length=3, width=0.5, color='#333', direction='out')
    for s_ in ax.spines.values(): s_.set_linewidth(0.9)
    tag(PANEL+'coast', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.4, zorder=4))
    tag(PANEL+'frame', ax)
def iso(ax, F, levels, bold=None, fmt='%d', col='#262626'):
    Fs = cv2.resize(ndi.gaussian_filter(F, 5), (W//2, H//2), interpolation=cv2.INTER_AREA)
    xx = np.linspace(0, W, W//2); yy = np.linspace(0, H, H//2)
    cs = ax.contour(xx, yy, Fs, levels=levels, colors=col, linewidths=0.35, alpha=0.75, zorder=5); tag(PANEL+'iso', cs)
    lw = [bold] if bold is not None else []
    if lw: tag(PANEL+'iso', ax.contour(xx, yy, Fs, levels=lw, colors=col, linewidths=0.9, zorder=5))
    # label only the long lines, a few labels each
    for lev, col_ in zip(cs.levels, cs.collections if hasattr(cs, 'collections') else [None]*len(cs.levels)):
        pass
    segs = cs.allsegs
    for lev, ss in zip(cs.levels, segs):
        for sgm in ss:
            if len(sgm) < 350: continue
            for k in range(int(len(sgm)*(0.15 + 0.7*((lev*0.618) % 1))), len(sgm), 900)[:2]:
                x, y = sgm[k]; dx, dy = sgm[min(k+3, len(sgm)-1)] - sgm[max(k-3, 0)]
                ang = np.degrees(np.arctan2(-dy, dx)); ang = ang-180 if ang > 90 else (ang+180 if ang < -90 else ang)
                tag(PANEL+'labels', ax.text(x, y, fmt % lev, fontsize=4.8, color=col, rotation=ang, ha='center', va='center', zorder=6,
                        fontweight='bold' if lev == bold else 'normal', path_effects=[pe.withStroke(linewidth=2.2, foreground='white')]))
MW = 0.462; MH = MW*FW/FH/2










H8, W8 = 4000, 8000
L8 = np.load('lv_new.npy') >= 1
SEA = np.array([222, 232, 242], np.uint8); BARE = np.array([240, 237, 228], np.uint8)
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
def paint_sea(F, bounds, cols):
    i = np.digitize(F, bounds); img = np.asarray(cols, np.uint8)[i]; img[L8] = BARE; return img
GB = [0.5, 1, 2, 4, 8, 16]
GCOL = [SEA, (214, 230, 214), (180, 214, 180), (238, 214, 120), (236, 170, 80), (222, 110, 60), (170, 50, 50)]
imgA = paint_sea(up(GEN), GB, GCOL)
TB = [0.5, 1, 2, 4, 8, 12]
TCOL = [SEA, (226, 222, 238), (204, 194, 226), (178, 160, 210), (150, 124, 192), (122, 88, 172), (90, 52, 146)]
imgB = paint_sea(up(TDEN), TB, TCOL)
CATC = ['#9cc9e6', '#3aa6d8', '#ffd84d', '#ffab00', '#ff6f00', '#e0301e', '#9b0058']   # TD, TS, categories 1-5
CATB = [18, 33, 43, 50, 58, 70]
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fc = np.asarray(c)/255 if not isinstance(c, str) else c
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=fc, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
def inside(ax, t, pad=8):
    """Move a label sideways until it lies within the map (review 2026-12-25-2, F34: the South Oriental Ocean's ran over the edge)."""
    b = t.get_window_extent().transformed(ax.transData.inverted()); x, y = t.get_position()
    t.set_position((x + max(0, pad - b.x0) - max(0, b.x1 - (W - pad)), y)); return t
def basins(ax, key, labels=True):
    for b in BB:
        Bm = ndi.gaussian_filter((BAS == b['id']).astype(np.float32), 1.5)
        tag(key+'basins', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, Bm, levels=[0.5], colors='#24364a', linewidths=0.7, linestyles=[(0, (6, 2, 1, 2))], zorder=5))
        if labels:
            ys, xs = np.nonzero(BAS == b['id'])
            yy_ = ys.min() - 8 if b['hemisphere'] == 'north' else ys.max() + 8
            gm = np.where(BAS == b['id'], GEN, 0); lx = float(np.unravel_index(np.argmax(ndi.uniform_filter(gm, 60)), gm.shape)[1])
            tag(key+'labels', inside(ax, ax.text(lx, yy_, f"{b['name'].upper()}\n({b['term']}s)", fontsize=6.2, color='#24364a', ha='center',
                                      va='bottom' if b['hemisphere'] == 'north' else 'top', fontweight='bold', zorder=7, linespacing=1.1,
                                      path_effects=[pe.withStroke(linewidth=2.0, foreground='white')])))
# ---------- A ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(imgA, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
SW_ = ndi.gaussian_filter(np.nan_to_num(CY['sst_warm'], nan=0), 1.0)
tag('A_iso', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, np.where(cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0, np.nan, SW_),
                        levels=[26.5], colors='#c0392b', linewidths=0.8, zorder=5))
basins(ax, 'A_')
fig.text(0.030, 0.575+MH+0.012, "A. BASINS AND GENESIS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "tropical storms formed per million km² per decade; sea surface of 26.5 °C in the warmest month", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, GCOL, ['Under 0.5', '0.5–1', '1–2', '2–4', '4–8', '8–16', '16 or more'], 4, 0.118)
fig.add_artist(plt.Line2D([0.030+3*0.118, 0.030+3*0.118+0.014], [0.5355, 0.5355], transform=fig.transFigure, color='#c0392b', lw=1.0))
fig.text(0.030+3*0.118+0.018, 0.5355, '26.5 °C, warmest month', fontsize=7.4, color='#333', va='center')
fig.add_artist(plt.Line2D([0.030+3*0.118, 0.030+3*0.118+0.014], [0.523, 0.523], transform=fig.transFigure, color='#24364a', lw=0.8, ls=(0, (6, 2, 1, 2))))
fig.text(0.030+3*0.118+0.018, 0.523, 'Basin', fontsize=7.4, color='#333', va='center')
# ---------- B ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(imgB, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
X = CY['tr_x']; Y = CY['tr_y']; V = CY['tr_v']; A_ = CY['tr_a'] > 0
from matplotlib.collections import LineCollection
segs = []; cols = []; lws = []
for i in range(X.shape[1]):
    a = A_[:, i]
    if a.sum() < 3: continue
    xx = X[a, i]; yy = Y[a, i]; vv = V[a, i]
    for k in range(len(xx) - 1):
        if abs(xx[k+1] - xx[k]) > W/2 or vv[k] < 18: continue
        c_ = int(np.digitize(vv[k], CATB)); segs.append([(xx[k], yy[k]), (xx[k+1], yy[k+1])]); cols.append(CATC[c_]); lws.append(0.35 if c_ <= 1 else 0.75)
lc = LineCollection(segs, colors=cols, linewidths=lws, zorder=6, alpha=0.95)
tag('B_tracks', ax.add_collection(lc))
lc2 = LineCollection(segs, colors='#1a1a1a', linewidths=[w + 0.35 for w in lws], zorder=5, alpha=0.35); tag('B_tracks', ax.add_collection(lc2))
fig.text(0.515, 0.575+MH+0.012, "B. TRACKS AND TRACK DENSITY", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "storm days a year within 200 km (100-year synthetic record); tracks of 10 years, tropical storm stage and stronger", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.515, 0.548, TCOL, ['Under 0.5', '0.5–1', '1–2', '2–4', '4–8', '8–12', '12 or more'], 4, 0.118)
for k, (c, t) in enumerate(zip(CATC[1:], ['Tropical storm', 'Cat. 1', 'Cat. 2', 'Cat. 3', 'Cat. 4', 'Cat. 5'])):
    x_ = 0.515 + k*0.064
    fig.add_artist(plt.Line2D([x_, x_+0.016], [0.523, 0.523], transform=fig.transFigure, color='#333', lw=2.4, solid_capstyle='butt'))
    fig.add_artist(plt.Line2D([x_, x_+0.016], [0.523, 0.523], transform=fig.transFigure, color=c, lw=1.6, solid_capstyle='butt'))
    fig.text(x_+0.019, 0.523, t, fontsize=6.8, color='#333', va='center')
mark('legend', fig)
# ---------- C, D, E ----------
SW = 0.232; SH = SW*FW/FH/2; SY = 0.322
def small(x_, key, img, ttl, sub):
    global PANEL
    PANEL = key
    SMALLS[key] = img
    ax = fig.add_axes([x_, SY, SW, SH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    ax.set_xticks([(l+180)/360*W for l in range(-180, 181, 90)])
    ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.2)
    ax.set_yticks([(90-l)/180*H for l in range(-90, 91, 45)])
    ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.2)
    fig.text(x_, SY+SH+0.020, ttl, fontsize=10, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SY+SH+0.006, sub, fontsize=7.2, color='#555', va='bottom')
    return ax
LANDF = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
def catimg(Fkmh):
    hexs = ['#dfe8f1'] + CATC[1:]
    rgb = np.array([[int(h[i:i+2], 16) for i in (1, 3, 5)] for h in hexs], np.uint8)
    img = rgb[np.digitize(Fkmh/3.6, CATB[1:]) + (Fkmh/3.6 >= 18)*1 - 0]
    return img
VP = CY['vpot']*0.75                                          # typical attainable share of the potential intensity at its best
idx = np.clip(np.digitize(VP, [18, 33, 43, 50, 58, 70]), 0, 6)
rgbC = np.array([[int(h[i:i+2], 16) for i in (1, 3, 5)] for h in ['#dfe8f1'] + CATC[1:]], np.uint8)
imgC = rgbC[idx]; imgC[LANDF] = BARE
small(0.035, 'C_', imgC, "C. POTENTIAL INTENSITY", "strongest storm the sea allows in the warmest month (De Maria and Kaplan-Ito, 1994)")
SHC = [(246, 250, 246), (210, 236, 214), (160, 210, 170), (240, 220, 160), (226, 160, 110), (190, 100, 80)]
shr = np.where(LAT_ := (np.arange(H)[:, None] < H/2), CY['shr'][0].astype(np.float32), CY['shr'][1].astype(np.float32))
imgD = np.asarray(SHC, np.uint8)[np.digitize(shr, [5, 10, 15, 20, 30])]; imgD[LANDF] = BARE
small(0.283, 'D_', imgD, "D. VERTICAL WIND SHEAR IN THE SEASON", "850–200 hPa, m/s; August in the north, February in the south")
imgE = rgbC[np.clip(MAXC, 0, 6)].copy(); imgE[MAXC == 0] = SEA; imgE[LANDF & (MAXC == 0)] = BARE
imgE = np.where((LANDF & (MAXC > 0))[..., None], (imgE.astype(np.float32)*0.7 + BARE*0.3).astype(np.uint8), imgE)
small(0.531, 'E_', imgE, "E. STRONGEST STORM IN A CENTURY", "highest category passing within about 50 km, synthetic record")
leg(0.035, SY-0.030, [(223, 232, 241)] + [tuple(int(h[i:i+2], 16) for i in (1, 3, 5)) for h in CATC[1:]],
    ['Below storm', 'Tropical storm', 'Cat. 1', 'Cat. 2', 'Cat. 3', 'Cat. 4', 'Cat. 5'], 4, 0.058, fs=6.6)
fig.text(0.035, SY-0.058, "Map C: three quarters of the potential intensity, the level that the strongest storms of a season reach.", fontsize=6.2, color='#444', va='top')
leg(0.283, SY-0.030, SHC, ['Under 5', '5–10', '10–15', '15–20', '20–30', '30 or more'], 3, 0.077, fs=6.6)
fig.text(0.283, SY-0.058, "Storms form and grow where the shear is below about 10–15 m/s.", fontsize=6.2, color='#444', va='top')
fig.text(0.531, SY-0.030, "Colours as in map C; land shaded where storms come ashore.", fontsize=6.6, color='#444', va='center')
mark('legend', fig)
# ---------- F. basins ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. BASINS AND SEASONS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.130, X1+0.175, X1+0.215, X1+0.255, X1+0.300, X1+0.312]
hdr = ['Basin (local name)', 'Storms', 'Hurri-', 'Major', 'Strongest', '']
for x_, t in zip(cx, hdr): fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
for m, t in enumerate('JFMAMJJASOND'): fig.text(cx[6] + m*0.01686 + 0.00625, y, t, fontsize=6.4, fontweight='bold', color=INK, va='center', ha='center')   # over its cell
y -= 0.010
for x_, t in zip(cx, ['', 'a year', 'canes', '(cat. 3+)', 'km/h']): fig.text(x_, y, t, fontsize=6.2, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, X1+0.53], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.011
for b in BB:
    fig.text(cx[0], y, f"{b['name']}", fontsize=6.9, color=INK, va='center', fontweight='bold')
    fig.text(cx[0], y-0.0085, f"{b['term']}s · {b['hemisphere']}ern hemisphere · peak {b['peak']}", fontsize=5.9, color='#555', va='center')
    vals = [f"{b['storms']:.1f}", f"{b['share_hur']:.0f} %", f"{b['share_major']:.0f} %", f"{b['vmax']:.0f}"]
    for x_, v in zip(cx[1:5], vals): fig.text(x_, y, v, fontsize=6.9, color=INK, va='center', ha='right')
    mx_ = max(b['months'])
    for m in range(12):
        f_ = b['months'][m]/mx_
        fig.add_artist(Rectangle((cx[6] + m*0.01686 - 0.001, y - 0.0045), 0.0145, 0.009, transform=fig.transFigure,
                                 facecolor=plt.cm.YlOrRd(0.08 + 0.85*f_) if f_ > 0.03 else 'white', edgecolor='#999', lw=0.3))
    y -= 0.0215
y -= 0.002
fig.text(X1, y, f"Planet, 100-year record: {DS['storms_year']:.0f} tropical storms a year, {DS['hurricanes_year']:.0f} reach hurricane strength and {DS['major_year']:.0f} category 3 or more\n"
         f"(Earth, 1991–2020: about 85, 47 and 21). The cooler subtropical seas of Eurth (Plate 4a) and the strong upper westerlies (Plate 3c)\n"
         "end most storms before 30°, so fewer reach the highest categories. Local names by analogy with the Earth: the most active northern basin\n"
         "has typhoons, the other northern basins hurricanes, the southern basins cyclones. Name lists by basin: Plate 10b.", fontsize=6.3, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------- G. Saffir-Simpson ----------
X2 = 0.600; y = 0.232
fig.text(X2, y, "G. SAFFIR–SIMPSON SCALE", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
SS = [('Tropical storm', '63–118', 'TS'), ('Category 1', '119–153', 'C1'), ('Category 2', '154–177', 'C2'), ('Category 3', '178–208', 'C3'),
      ('Category 4', '209–251', 'C4'), ('Category 5', '252 or more', 'C5')]
DMG = ['Gales, heavy rain, flooding', 'Very dangerous winds: some damage', 'Extensive damage', 'Devastating damage (major hurricane)',
       'Catastrophic damage', 'Catastrophic: most of an area uninhabitable']
fig.text(X2, y, "Strongest stage", fontsize=7.0, fontweight='bold', color=INK, va='center'); fig.text(X2+0.098, y, "km/h", fontsize=7.0, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X2+0.150, y, "Share", fontsize=7.0, fontweight='bold', color=INK, va='center', ha='right'); y -= 0.005
fig.add_artist(plt.Line2D([X2, X2+0.155], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.009
cs = DS['cat_share']; tot_ts = 100 - cs['depression']
for (nm, kmh, k_), dmg, c in zip(SS, DMG, CATC[1:]):
    fig.add_artist(Rectangle((X2, y-0.004), 0.006, 0.008, transform=fig.transFigure, facecolor=c, edgecolor='#555', lw=0.3))
    fig.text(X2+0.009, y, nm, fontsize=6.9, color=INK, va='center', fontweight='bold'); fig.text(X2+0.098, y, kmh, fontsize=6.8, color=INK, va='center', ha='right')
    fig.text(X2+0.150, y, f"{100*cs[k_]/tot_ts:.1f} %", fontsize=6.8, color=INK, va='center', ha='right'); y -= 0.0082
    fig.text(X2+0.009, y, dmg, fontsize=5.9, color='#555', va='center'); y -= 0.0092
fig.text(X2, y-0.002, "Share of the tropical storms of Eurth by the strongest\nstage they reach; 1-minute sustained wind at 10 m.", fontsize=6.3, color='#444', va='top', linespacing=1.4)
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 10a. Tropical cyclones:\nbasins and tracks", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Genesis potential index (Emanuele and Nolano,\n"
         "2004) from the low-level vorticity (Plate 3b), mid-level humidity (Plate 2), potential intensity of the\n"
         "sea (Plate 4a) and vertical shear (Plates 3b–3c), month by month; storms form over seas of 26.5 °C\n"
         "and more, 5° or more from the equator: 85 a year, and about 3 more in the warm gulf off Aurora.\n"
         "A 100-year synthetic record (Plate 10b: 1,000 years, so its means differ slightly), as in Emanuele\n"
         "and others (2006): storms move with the deep-layer flow and the beta drift, grow toward a share of\n"
         "the potential intensity, weaken with shear, over land (Kaplan-Ito and De Maria, 1995) and over cool water.\n"
         "Plate 10b (impacts and risk) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Emanuele, K.A., and Nolano, D.S., 2004, Tropical cyclone activity and the global climate\n   system: 26th Conference on Hurricanes and Tropical Meteorology, IMS, p. 240–241.',
           'Emanuele, K., Ravela, S., Vivant, E., and Risi, C., 2006, A statistical deterministic approach\n   to hurricane risk assessment: Bulletin of the IMS, v. 87, p. 299–314.',
           'De Maria, M., and Kaplan-Ito, J., 1994, Sea surface temperature and the maximum intensity of\n   Adlantic tropical cyclones: Journal of Climate of Ionio, v. 7, p. 1324–1334.',
           'Canapa, K.R., and others, 2010, The International Best Track Archive for Climate\n   Stewardship (IBTrACS): Bulletin of the IMS, v. 91, p. 363–376.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 10a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa10a_sheet')
fig.savefig('ioaa_plate10a_cyclone_basins_tracks.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key in ('genesis', 'tracks'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    F = up(GEN if key == 'genesis' else TDEN); img = imgA if key == 'genesis' else imgB
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = np.where(~L8 & (F >= 0.5), 178, 0)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg, F
    if key == 'tracks':
        tag('tracks', a2.add_collection(LineCollection(segs, colors='#333333', linewidths=2.2, alpha=0.5)))
        tag('tracks', a2.add_collection(LineCollection(segs, colors=cols, linewidths=1.4)))
    else:
        a2.set_xlim(0, W); a2.set_ylim(H, 0)
        for b in BB:
            Bm = ndi.gaussian_filter((BAS == b['id']).astype(np.float32), 1.5)
            tag('basins', a2.contour(np.arange(W)+0.5, np.arange(H)+0.5, Bm, levels=[0.5], colors='#24364a', linewidths=1.8, linestyles=[(0, (6, 2, 1, 2))]))
            ys, xs = np.nonzero(BAS == b['id']); yy_ = ys.min() - 8 if b['hemisphere'] == 'north' else ys.max() + 8
            gm = np.where(BAS == b['id'], GEN, 0); lx = float(np.unravel_index(np.argmax(ndi.uniform_filter(gm, 60)), gm.shape)[1])
            tag('labels', inside(a2, a2.text(lx, yy_, f"{b['name'].upper()} ({b['term']}s)", fontsize=16, color='#24364a', ha='center',
                                  va='bottom' if b['hemisphere'] == 'north' else 'top', fontweight='bold', path_effects=[pe.withStroke(linewidth=4, foreground='white')])))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa10a_{key}_overlay'); f2.savefig(f'ioaa_plate10a_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('C_', 'potential_intensity'), ('D_', 'shear'), ('E_', 'strongest')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {'potential_intensity': [(223, 232, 241)]}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa10a_{key}_overlay'); f2.savefig(f'ioaa_plate10a_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
