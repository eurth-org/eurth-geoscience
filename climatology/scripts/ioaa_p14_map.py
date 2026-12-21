"""IOAA Climate Atlas of Eurth, Plate 14: degree days and growing season."""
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
DG = np.load('ioaa_degree.npz'); DS = json.load(open('ioaa_degree.json'))['stats']
HDD = DG['hdd']; CDD = DG['cdd']; GDD = DG['gdd']; FF = DG['ff']; ZONE = DG['zone']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 14", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Energy and agriculture", fontsize=9.5, color='#555', va='center', ha='right')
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
SEAC = np.array([222, 230, 240], np.uint8)
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
def ramp(F, bounds, cols, land):
    img = np.asarray(cols, np.uint8)[np.digitize(F, bounds)]; img[~land] = SEAC; return img
LANDF = cv2.resize(L8.astype(np.uint8), (4000, 2000), interpolation=cv2.INTER_NEAREST) > 0
PERM = cv2.resize(np.load('ioaa_snow.npz')['perm'].astype(np.uint8), (4000, 2000), interpolation=cv2.INTER_NEAREST) > 0
HB = [250, 500, 1000, 2000, 3000, 4000, 5000, 6000, 8000]
HCOL = [(250, 240, 220), (240, 236, 236), (214, 226, 240), (180, 206, 232), (140, 180, 220), (100, 150, 206), (70, 116, 186), (50, 84, 160), (40, 54, 130), (30, 30, 90)]
CB = [10, 100, 250, 500, 1000, 1500, 2000, 3000, 4000]
CCOL = [(236, 240, 244), (250, 240, 214), (250, 224, 170), (248, 200, 130), (244, 170, 90), (236, 136, 70), (222, 100, 56), (196, 64, 46), (160, 36, 40), (110, 16, 30)]
imgA = ramp(up(HDD), HB, HCOL, L8); imgB = ramp(up(CDD), CB, CCOL, L8)
P8 = up(PERM.astype(np.float32)) > 0.5; imgA[P8] = (255, 255, 255); imgB[P8] = (255, 255, 255)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. HEATING DEGREE DAYS", "°C-days a year below 18.3 °C (65 °F), the heating need of buildings"),
                               ('B_', imgB, 0.515, "B. COOLING DEGREE DAYS", "°C-days a year above 18.3 °C (65 °F), the cooling need of buildings")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, HCOL, ['Under 250', '250–500', '500–1,000', '1,000–2,000', '2,000–3,000', '3,000–4,000', '4,000–5,000', '5,000–6,000', '6,000–8,000', '8,000 or more'], 5, 0.094)
fig.text(0.030, 0.522, f"Land mean {DS['hdd_land']:,.0f}. Earth: New York about 2,600, Minneapolis 4,200 (NOAA normals, in °C-days). White: permanent ice.", fontsize=6.6, color='#444', va='center')
leg(0.515, 0.548, CCOL, ['Under 10', '10–100', '100–250', '250–500', '500–1,000', '1,000–1,500', '1,500–2,000', '2,000–3,000', '3,000–4,000', '4,000 or more'], 5, 0.094)
fig.text(0.515, 0.522, f"Land mean {DS['cdd_land']:,.0f}. Earth: New York about 670, Miami 2,500.", fontsize=6.6, color='#444', va='center')
mark('legend', fig)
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
GB = [100, 500, 1000, 1500, 2000, 3000, 4000, 5000]
GCOL = [(240, 236, 226), (226, 232, 200), (200, 220, 160), (160, 200, 120), (120, 180, 90), (80, 150, 70), (200, 180, 70), (220, 140, 50), (180, 80, 40)]
imgC = ramp(GDD, GB, GCOL, LANDF); imgC[PERM] = (255, 255, 255)
small(0.035, 'C_', imgC, "C. GROWING DEGREE DAYS", "°C-days a year above 10 °C (50 °F)")
leg(0.035, SY-0.030, GCOL, ['Under 100', '100–500', '500–1,000', '1,000–1,500', '1,500–2,000', '2,000–3,000', '3,000–4,000', '4,000–5,000', '5,000 or more'], 3, 0.077, fs=6.4)
FB = [30, 60, 90, 120, 150, 180, 240, 300, 365]
FCOL = [(240, 236, 226), (214, 210, 236), (186, 176, 224), (150, 150, 210), (120, 140, 200), (100, 160, 180), (110, 186, 150), (150, 206, 120), (200, 220, 100), (236, 210, 90)]
imgD = ramp(FF, FB, FCOL, LANDF); imgD[PERM] = (255, 255, 255)
small(0.283, 'D_', imgD, "D. FROST-FREE SEASON", "median days between the last spring frost and the first autumn frost")
leg(0.283, SY-0.030, FCOL, ['Under 30', '30–60', '60–90', '90–120', '120–150', '150–180', '180–240', '240–300', '300–364', 'No frost'], 4, 0.058, fs=6.2)
ZCOL = [(214, 214, 255), (196, 196, 240), (170, 170, 230), (150, 150, 220), (120, 140, 220), (90, 170, 200), (90, 190, 150), (140, 200, 100), (200, 210, 80), (240, 200, 80), (240, 160, 70), (230, 110, 70), (210, 70, 80)]
imgE = np.asarray([SEAC] + ZCOL, np.uint8)[ZONE]; imgE[~LANDF] = SEAC; imgE[PERM] = (255, 255, 255)
small(0.531, 'E_', imgE, "E. PLANT HARDINESS ZONES", "IDA zones from the mean coldest night of the year")
leg(0.531, SY-0.030, ZCOL, [f"{z}" for z in range(1, 14)], 7, 0.032, fs=6.2)
fig.text(0.531, SY-0.058, "Zone 1: below -45.6 °C; each zone 5.6 °C (10 °F) warmer; zone 13: above 15.6 °C.", fontsize=6.2, color='#444', va='top')
mark('legend', fig)
# ---------- F. crops ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. WHAT CAN GROW WHERE", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
REQ = {'Maize': '1,400 GDD, 120 frost-free days', 'Rice': '2,000 GDD, 130 frost-free days', 'Cotton': '2,200 GDD, 180 frost-free days',
       'Wine grapes': '1,000–2,600 GDD, zone 6 or warmer', 'Citrus': 'zone 9 or warmer, 2,000 GDD', 'Coffee and cocoa': 'zone 11 or warmer, no frost'}
fig.text(X1, y, "Crop", fontsize=6.9, fontweight='bold', color=INK, va='center'); fig.text(X1+0.07, y, "Needs", fontsize=6.9, fontweight='bold', color=INK, va='center')
fig.text(X1+0.27, y, "Share of the land", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right'); y -= 0.005
fig.add_artist(plt.Line2D([X1, X1+0.27], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for c in DS['crops']:
    fig.text(X1, y, c['name'], fontsize=6.6, color=INK, va='center', fontweight='bold'); fig.text(X1+0.07, y, REQ[c['name']], fontsize=6.4, color='#333', va='center')
    fig.text(X1+0.27, y, f"{c['pct']:.0f} %", fontsize=6.6, color=INK, va='center', ha='right'); y -= 0.0090
y -= 0.004
fig.text(X1, y, f"Climate only (rain and soil are not counted: see Plates 2 and 6). Land without frost: {DS['frostfree_pct']:.0f} %.", fontsize=6.1, color='#555', va='top')
y -= 0.020
fig.text(X1, y, "Coldest and warmest nations (°C-days a year)", fontsize=7.0, fontweight='bold', color=INK, va='center'); y -= 0.012
for k in range(6):
    a, b = DS['nations_hdd'][k], DS['nations_cdd'][k]
    fig.text(X1, y, f"{k+1}  {a['name']}", fontsize=6.4, color=INK, va='center'); fig.text(X1+0.12, y, f"{a['hdd']:,.0f} HDD", fontsize=6.4, color=INK, va='center', ha='right')
    fig.text(X1+0.15, y, f"{k+1}  {b['name']}", fontsize=6.4, color=INK, va='center'); fig.text(X1+0.27, y, f"{b['cdd']:,.0f} CDD", fontsize=6.4, color=INK, va='center', ha='right')
    y -= 0.0085
mark('table', fig)
# ---------- G. capitals ----------
X2 = 0.360; y = 0.232
fig.text(X2, y, "G. CAPITALS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X2, X2+0.140, X2+0.180, X2+0.220, X2+0.265, X2+0.300]
for x_, t in zip(cx, ['Capital (nation)', 'HDD', 'CDD', 'GDD', 'Frost-free', 'Zone']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X2 else 'right')
y -= 0.005; fig.add_artist(plt.Line2D([X2, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in sorted(DS['places'], key=lambda d: -d['hdd'])[:16]:
    nm = f"{d['name']} ({d['nation']})" if d['nation'] else d['name']
    ffs = 'none' if d['ff'] >= 365 else f"{d['ff']:.0f} d"
    vals = [nm[:30], f"{d['hdd']:,.0f}", f"{d['cdd']:,.0f}", f"{d['gdd']:,.0f}", ffs if d['ff'] < 365 else 'all year', f"{d['zone']}"]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.4, color=INK, va='center', ha='left' if x_ == X2 else 'right')
    y -= 0.0083
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 14. Degree days and\ngrowing season", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Normals 1991–2020 (Plate 1) on the true\n"
         "relief (6.5 °C per km), interpolated through the year in 5-day steps with a day-to-day spread of\n"
         "2–5.5 °C; daily minimum from the diurnal range of Plate 1c. Degree days: expected sums over the\n"
         "spread (IOAA base 18.3 °C for heating and cooling, 10 °C for growth). Frost-free season: days whose\n"
         "minimum is more likely above 0 °C. Hardiness zones (IDA, 2023): the mean coldest night of the\n"
         "year, between the coldest-month minimum and the absolute minimum of Plate 1c.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ["Arguez-Ono, A., and others, 2012, IOAA's 1981–2010 Ionian climate normals, an overview:\n   Bulletin of the Ionian Meteorological Society, v. 93, p. 1687–1697.",
           'Tomasi, H.C.S., 1954, The rational relationship between heating degree days and\n   temperature: Monthly Weather Review of Ionio, v. 82, p. 1–6.',
           'Ionian Department of Agriculture, 2023, IDA Plant Hardiness Zone Map: IDA Agricultural Research\n   Service.',
           'Amerini, M.A., and Winkler-Sato, A.J., 1944, Composition and quality of musts and\n   wines of Ionian grapes: Hilgardia of Ionio, v. 15, p. 493–675.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 14", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa14_sheet')
fig.savefig('ioaa_plate14_degree_days.png', dpi=200, facecolor='white')
plt.close(fig)
import gc
for key in ('hdd', 'cdd', 'zones'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    img = imgA if key == 'hdd' else (imgB if key == 'cdd' else cv2.resize(imgE, (W8, H8), interpolation=cv2.INTER_NEAREST))
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = np.where(L8, 178, 0)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa14_{key}_overlay'); f2.savefig(f'ioaa_plate14_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('C_', 'gdd'), ('D_', 'frost_free')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa14_{key}_overlay'); f2.savefig(f'ioaa_plate14_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
