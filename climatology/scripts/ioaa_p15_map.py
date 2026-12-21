"""IOAA Climate Atlas of Eurth, Plate 15: tides."""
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
TD = np.load('ioaa_tide.npz'); DS = json.load(open('ioaa_tide.json'))['stats']
M2A = TD['m2a']; M2P = TD['m2p']; WET = TD['wet']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 15", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Oceans and coasts", fontsize=9.5, color='#555', va='center', ha='right')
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
NYt, NXt = M2A.shape
LANDC = np.array([238, 234, 224], np.uint8)
up8 = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
xt = (np.arange(NXt) + 0.5)/NXt*W; yt = (np.arange(NYt) + 0.5)/NYt*H
def oceanimg(F, bounds, cols):
    img = np.asarray(cols, np.uint8)[np.digitize(up8(np.where(WET, F, 0)), bounds)]
    wet8 = up8(WET.astype(np.float32)) > 0.5
    img[L8] = LANDC; img[~L8 & ~wet8] = (214, 222, 232)
    return img
AB = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0]
ACOL = [(240, 244, 250), (214, 228, 244), (180, 208, 236), (140, 186, 226), (100, 160, 212), (110, 190, 170), (180, 210, 120), (240, 210, 90), (240, 150, 60), (200, 70, 50)]
def cotidal(ax, Pf, Af, key, step=30, col='#1a1a1a'):
    for L_ in range(-180, 180, step):
        d = (Pf - L_ + 180) % 360 - 180
        d = np.where(WET & (np.abs(d) < 90) & (Af > 0.01), d, np.nan)
        cs = ax.contour(xt, yt, d, levels=[0], colors=col, linewidths=0.9 if L_ == 0 else 0.4, alpha=0.8, zorder=5)
        tag(key+'iso', cs)
def amph(ax, key):
    for a in DS['amph']:
        x_ = (a['lon'] + 180)/360*W; y_ = (90 - a['lat'])/180*H
        tag(key+'amph', ax.plot(x_, y_, marker='o', ms=4.5, mfc='white', mec='#c0392b', mew=1.0, zorder=7)[0])
PANEL = 'A_'
imgA = oceanimg(M2A, AB, ACOL)
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(imgA, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax); cotidal(ax, M2P, M2A, 'A_'); amph(ax, 'A_')
fig.text(0.030, 0.575+MH+0.012, "A. THE SEMIDIURNAL LUNAR TIDE (M2)", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "amplitude (m); co-tidal lines every 30° of phase (1 h 2 min); amphidromic points (circles)", fontsize=8, color='#555', va='bottom', ha='right')
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
leg(0.030, 0.548, ACOL, ['Under 0.05', '0.05–0.1', '0.1–0.2', '0.2–0.3', '0.3–0.5', '0.5–0.75', '0.75–1', '1–1.5', '1.5–2', '2 or more'], 5, 0.094)
fig.text(0.030, 0.522, f"{DS['n_amph']} amphidromic points: there the M2 tide vanishes and the high water turns round them, once every 12 h 25 min (Earth: about 12-15).", fontsize=6.6, color='#444', va='center')
# B: coastal range
PANEL = 'B_'
SPR = TD['spring']; COAST = TD['coast']
_, (cy_, cx_) = ndi.distance_transform_edt(~COAST, return_indices=True)
edge8 = L8 ^ ndi.binary_erosion(L8, iterations=1)
band8 = ndi.distance_transform_edt(~edge8) <= 15
yy8, xx8 = np.nonzero(band8)
RB = [0.5, 1, 2, 3, 4, 6, 8]
RCOL = [(200, 220, 236), (150, 196, 226), (100, 170, 200), (120, 190, 140), (200, 210, 90), (240, 170, 60), (220, 100, 50), (160, 30, 60)]
imgB = np.where(L8[..., None], LANDC, np.array([226, 234, 243], np.uint8)).astype(np.uint8)
jj = np.clip((yy8/H8*NYt).astype(int), 0, NYt - 1); ii = np.clip((xx8/W8*NXt).astype(int), 0, NXt - 1)
v = SPR[cy_[jj, ii], cx_[jj, ii]]
imgB[yy8, xx8] = np.asarray(RCOL, np.uint8)[np.digitize(v, RB)]
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(imgB, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
for d in DS['largest'][:6]:
    x_ = (d['lon'] + 180)/360*W; y_ = (90 - d['lat'])/180*H
    tag('B_labels', ax.text(x_ + 8, y_, f"{d['spring']:.1f} m", fontsize=5.8, color=INK, fontweight='bold', zorder=7, path_effects=[pe.withStroke(linewidth=2, foreground='white')]))
fig.text(0.515, 0.575+MH+0.012, "B. TIDAL RANGE AT THE COAST", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "spring range, m: from low to high water at new and full Mun, 2 (M2 + S2)", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.515, 0.548, RCOL, ['Under 0.5 (microtidal)', '0.5–1', '1–2 (mesotidal)', '2–3', '3–4 (macrotidal)', '4–6', '6–8', '8 or more'], 4, 0.118)
fig.text(0.515, 0.522, f"Median at the coast: mean range {DS['mean_coast']:.1f} m. Earth: Bay of Fundy 16 m, the open-ocean M2 about 0.3 m (Eurth {DS['m2_open_median']:.2f} m).", fontsize=6.6, color='#444', va='center')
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
small_img = lambda F, b, c: cv2.resize(oceanimg(F, b, c), (2000, 1000), interpolation=cv2.INTER_AREA)
TCOL = [(70, 120, 190), (130, 180, 210), (240, 190, 110), (210, 90, 60)]
imgC = small_img(TD['type'].astype(np.float32) + 0.5, [1, 2, 3], TCOL)
small(0.035, 'C_', imgC, "C. TIDE TYPE", "form factor (K1 + O1)/(M2 + S2) (Cortese, 1938)")
leg(0.035, SY-0.030, TCOL, ['Semidiurnal (two equal tides)', 'Mixed, mainly semidiurnal', 'Mixed, mainly diurnal', 'Diurnal (one tide a day)'], 2, 0.118, fs=6.4)
fig.text(0.035, SY-0.058, "Coasts: " + ", ".join(f"{k} {v:.0f} %" for k, v in DS['type_coast'].items()) + ".", fontsize=6.0, color='#444', va='top')
UB = [0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0]
UCOL = [(240, 244, 250), (214, 228, 244), (180, 208, 236), (130, 180, 220), (90, 150, 200), (220, 180, 80), (230, 120, 60), (180, 40, 50)]
imgD = small_img(TD['cur'], UB, UCOL)
small(0.283, 'D_', imgD, "D. TIDAL CURRENTS", "spring-tide current, m/s (M2 + S2): fast over shallow shelves and in straits")
leg(0.283, SY-0.030, UCOL, ['Under 0.02', '0.02–0.05', '0.05–0.1', '0.1–0.2', '0.2–0.4', '0.4–0.7', '0.7–1', '1 or more'], 4, 0.058, fs=6.4)
K1A = TD['k1a']
imgE = small_img(K1A, [0.02, 0.05, 0.1, 0.15, 0.2, 0.3], [(240, 244, 250), (214, 228, 244), (180, 208, 236), (130, 180, 220), (110, 190, 170), (220, 190, 90), (210, 110, 60)])
small(0.531, 'E_', imgE, "E. THE DIURNAL TIDE (K1)", "amplitude (m) of the lunisolar diurnal tide, period 23 h 56 min")
leg(0.531, SY-0.030, [(240, 244, 250), (214, 228, 244), (180, 208, 236), (130, 180, 220), (110, 190, 170), (220, 190, 90), (210, 110, 60)],
    ['Under 0.02', '0.02–0.05', '0.05–0.1', '0.1–0.15', '0.15–0.2', '0.2–0.3', '0.3 or more'], 4, 0.058, fs=6.4)
mark('legend', fig)
# ---------- F. largest tides and tidal streams ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. THE GREATEST TIDES AND TIDAL STREAMS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
fig.text(X1, y, "Sea or bay", fontsize=6.9, fontweight='bold', color=INK, va='center'); fig.text(X1+0.200, y, "Spring range", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X1+0.250, y, "Mean range", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right'); y -= 0.005
fig.add_artist(plt.Line2D([X1, X1+0.25], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['largest'][:7]:
    fig.text(X1, y, d['where'][:34], fontsize=6.5, color=INK, va='center'); fig.text(X1+0.200, y, f"{d['spring']:.1f} m", fontsize=6.5, color=INK, va='center', ha='right')
    fig.text(X1+0.250, y, f"{d['mean']:.1f} m", fontsize=6.5, color=INK, va='center', ha='right'); y -= 0.0088
y -= 0.006
fig.text(X1, y, "Tidal stream sites", fontsize=6.9, fontweight='bold', color=INK, va='center'); fig.text(X1+0.200, y, "Spring current", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X1+0.250, y, "Power", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right'); y -= 0.011
for d in DS['streams'][:4]:
    fig.text(X1, y, d['where'][:34], fontsize=6.5, color=INK, va='center'); fig.text(X1+0.200, y, f"{d['speed']:.1f} m/s", fontsize=6.5, color=INK, va='center', ha='right')
    fig.text(X1+0.250, y, f"{d['power']:.1f} kW/m²", fontsize=6.5, color=INK, va='center', ha='right'); y -= 0.0088
fig.text(X1, y - 0.002, "Power: 0.42 x ½ ρ v³ at spring tide (turbine efficiency). Grid of 0.5°: narrow straits and bays are faster still.", fontsize=6.0, color='#555', va='top')
mark('table', fig)
# ---------- G. ports ----------
X2 = 0.345; y = 0.232
fig.text(X2, y, "G. TIDES AT THE PORTS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
TN = ['semidiurnal', 'mixed, semidiurnal', 'mixed, diurnal', 'diurnal']
cx = [X2, X2+0.145, X2+0.190, X2+0.290]
for x_, t in zip(cx, ['Place (nation)', 'Spring range', 'Type', '']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ != cx[1] else 'right')
y -= 0.005; fig.add_artist(plt.Line2D([X2, X2+0.29], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['places'][:14]:
    nm = f"{d['name']} ({d['nation']})" if d['nation'] else d['name']
    fig.text(cx[0], y, nm[:30], fontsize=6.4, color=INK, va='center'); fig.text(cx[1], y, f"{d['spring']:.1f} m", fontsize=6.4, color=INK, va='center', ha='right')
    fig.text(cx[2], y, TN[d['type']], fontsize=6.4, color=INK, va='center'); y -= 0.0083
fig.text(X2, y - 0.002, "Two high and two low waters a day (semidiurnal) except where noted.", fontsize=6.0, color='#555', va='top')
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 15. Tides", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.030
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. The Mun is identical to the Moon and the San\n"
         "to the Sun. Linear shallow-water equations on a 0.5° grid, one constituent at a time (M2, S2, K1, O1),\n"
         "forced by the equilibrium tide with the Love numbers (0.69), self-attraction and loading, bottom\n"
         "friction and the loss to internal tides; ten days from rest, harmonic analysis of the last two. Depths:\n"
         "the ocean of Plate 4c and the shelf of the IGS map (to 140 m at its edge); the ocean beyond 76° is\n"
         "closed. Amphidromes from the winding of the M2 phase over deep water.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Egberti, G.D., and Rei-Ota, R.D., 2000, Significant dissipation of tidal energy in the deep\n   ocean inferred from satellite altimeter data: Nature Ionica, v. 405, p. 775–778.',
           'Endrizzi, M.C., 1972, The effects of solid earth deformation on global ocean tides:\n   Geophysical Journal of the Ionian Astronomical Society, v. 29, p. 389–402.',
           'Cortese, A., 1938, Marées: Ionian Hydrographic Service, San Foca, 249 p.',
           'IOAA National Ocean Service, 2023, Tides and Currents, tidal datums: Ionio.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 15", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa15_sheet')
fig.savefig('ioaa_plate15_tides.png', dpi=200, facecolor='white')
plt.close(fig)
import gc
for key in ('m2', 'range'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8)
    if key == 'm2':
        rg[..., :3] = imgA; rg[..., 3] = np.where(~L8, 170, 0)
    else:
        rg[..., :3] = imgB; al = np.zeros((H8, W8), np.uint8); al[yy8, xx8] = 230; rg[..., 3] = al
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    if key == 'm2':
        for L_ in range(-180, 180, 30):
            d = (M2P - L_ + 180) % 360 - 180; d = np.where(WET & (np.abs(d) < 90) & (M2A > 0.01), d, np.nan)
            tag('iso', a2.contour(xt, yt, d, levels=[0], colors='#1a1a1a', linewidths=1.6 if L_ == 0 else 0.8))
        for a in DS['amph']:
            tag('amph', a2.plot((a['lon'] + 180)/360*W, (90 - a['lat'])/180*H, marker='o', ms=12, mfc='white', mec='#c0392b', mew=2.4)[0])
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa15_{key}_overlay'); f2.savefig(f'ioaa_plate15_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('C_', 'tide_type'), ('D_', 'currents'), ('E_', 'k1')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {'currents': [(240, 244, 250)], 'k1': [(240, 244, 250)]}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa15_{key}_overlay'); f2.savefig(f'ioaa_plate15_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
