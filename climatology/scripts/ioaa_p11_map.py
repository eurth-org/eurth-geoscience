"""IOAA Climate Atlas of Eurth, Plate 11: the Last Glacial Maximum."""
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
LG = np.load('ioaa_lgm.npz'); DS = json.load(open('ioaa_lgm.json'))['stats']
ICE = LG['ice']; THK = LG['thk']; DT = LG['dt']; BIO = LG['bio']; PF = LG['pf']; LAKE = LG['lake']; HOL = LG['hol']; GREEN = LG['green']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 11", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Past climates", fontsize=9.5, color='#555', va='center', ha='right')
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
EXP8 = np.unpackbits(LG['exp8'])[:H8*W8].reshape(H8, W8).astype(bool)
SEAC = np.array([206, 220, 234], np.uint8); BARE = np.array([240, 236, 226], np.uint8); EXPC = np.array([196, 176, 128], np.uint8)
up = lambda A, it=cv2.INTER_LINEAR: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=it)
# A: paleogeography
TB = [500, 1000, 1500, 2000, 2500, 3000, 3500, 4000]
TCOL = np.array([(246, 250, 254), (226, 238, 248), (204, 224, 242), (178, 206, 234), (148, 186, 224), (118, 162, 210), (88, 134, 192), (60, 104, 170), (40, 76, 140)], np.uint8)
imgA = np.full((H8, W8, 3), SEAC, np.uint8); imgA[L8] = BARE; imgA[EXP8] = EXPC
I8 = up(ICE.astype(np.float32)) > 0.5; T8 = up(THK)
imgA[I8] = TCOL[np.digitize(T8, TB)][I8]
LK8 = up(LAKE.astype(np.float32)) > 0.5; imgA[LK8 & ~I8] = (86, 150, 200)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(imgA, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
LL = cv2.resize(EXP8.astype(np.uint8) | L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_AREA).astype(float)
tag('A_coast', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, LL, levels=[0.5], colors='#5a4a30', linewidths=0.4, zorder=4))
LP = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_AREA).astype(float)
tag('A_today', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, LP, levels=[0.5], colors='#7a6a50', linewidths=0.3, linestyles=[(0, (1.5, 1.5))], zorder=4))
for d in DS['sheets']:
    if d['max_thk'] < 500: continue
    tag('A_labels', ax.text(d['x'], d['y'], d['name'].replace(' Ice Sheet', '\nIce Sheet').upper(), fontsize=5.6, color='#16324f', ha='center', va='center', fontweight='bold',
                            zorder=7, linespacing=1.0, path_effects=[pe.withStroke(linewidth=2.0, foreground='white')]))
for b in DS['bridges'][:10]:
    tag('A_labels', ax.plot(b['x'], b['y'], marker='o', ms=2.6, color='#8a3a10', mec='white', mew=0.4, zorder=7)[0])
for k, d in enumerate(DS['lakes'][:6]):
    tag('A_labels', ax.text(d['x'] + 8, d['y'], d['name'], fontsize=5.0, color='#1d4f7a', fontstyle='italic', zorder=7, va='center', path_effects=[pe.withStroke(linewidth=1.6, foreground='white')]))
fig.text(0.030, 0.575+MH+0.012, "A. EURTH 21,000 YEARS AGO", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, f"ice sheets by thickness (m); sea level {DS['sea_level']:.0f} m: exposed shelves, land bridges (dots), pluvial lakes", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, [tuple(c) for c in TCOL], ['Ice under 500', '500–1,000', '1,000–1,500', '1,500–2,000', '2,000–2,500', '2,500–3,000', '3,000–3,500', '3,500–4,000', '4,000 or more'], 5, 0.094)
leg(0.030, 0.523, [tuple(EXPC), tuple(BARE), (86, 150, 200)], ['Exposed shelf (land then)', 'Land of today (dotted: coast of today)', 'Pluvial lake'], 3, 0.118)
# B: temperature anomaly
PANEL = 'B_'
DB = [-20, -15, -12, -9, -7, -5, -3, -1]
DCOL = [(30, 30, 110), (50, 60, 150), (70, 100, 180), (100, 140, 200), (140, 180, 220), (180, 210, 234), (210, 228, 242), (232, 240, 248), (250, 250, 250)]
imgB = np.asarray(DCOL, np.uint8)[np.digitize(up(DT), DB)]
LG8 = L8 | EXP8
imgB = np.where(LG8[..., None], imgB, (imgB.astype(np.float32)*0.6 + np.array([226, 234, 243])*0.4).astype(np.uint8)).astype(np.uint8)
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(imgB, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
IC = cv2.resize(ICE.astype(np.float32), (W, H)); tag('B_ice', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(ICE.astype(np.float32), 1), levels=[0.5], colors='#16324f', linewidths=0.6, zorder=5))
fig.text(0.515, 0.575+MH+0.012, "B. GLACIAL COOLING", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "annual mean temperature, 21,000 years ago minus today, °C (line: ice-sheet margin)", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.515, 0.548, DCOL, ['-20 or colder', '-20 to -15', '-15 to -12', '-12 to -9', '-9 to -7', '-7 to -5', '-5 to -3', '-3 to -1', 'Over -1'], 5, 0.094)
fig.text(0.515, 0.522, f"Planet {DS['dt_global']:.1f} °C, land {DS['dt_land']:.1f} °C (Earth about -6 °C, Tierni and others, 2020); the ice surfaces are colder still with their height.", fontsize=6.4, color='#444', va='center')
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
LGM_LAND = LG['lgm_land']
BCOL = np.array([SEAC, (250, 252, 255), (200, 196, 210), (214, 206, 160), (90, 130, 110), (90, 160, 90), (226, 210, 130), (240, 222, 180), (200, 180, 90), (40, 120, 60)], np.uint8)
imgC = BCOL[BIO]; imgC[~LGM_LAND] = SEAC
small(0.035, 'C_', imgC, "C. GLACIAL BIOMES", "vegetation of the glacial climate, on the land of the time")
BN = ['Ice sheets', 'Polar desert, tundra', 'Steppe-tundra', 'Taiga', 'Temperate forest', 'Steppe, grassland', 'Desert', 'Savanna, dry forest', 'Rainforest']
leg(0.035, SY-0.030, [tuple(c) for c in BCOL[1:]], BN, 3, 0.077, fs=6.4)
PCOL = np.array([BARE, (110, 60, 130), (170, 120, 186), (220, 196, 226)], np.uint8)
imgD = PCOL[PF]; imgD[~LGM_LAND] = SEAC; imgD[ICE] = (250, 252, 255)
small(0.283, 'D_', imgD, "D. GLACIAL PERMAFROST", "mean annual air temperature below -1 °C, land free of ice")
pf = DS['permafrost']
leg(0.283, SY-0.030, [tuple(c) for c in PCOL[1:]] + [(250, 252, 255)], [f"Continuous ({pf['continuous']/1e6:.1f})", f"Discontinuous ({pf['discontinuous']/1e6:.1f})", f"Sporadic ({pf['sporadic']/1e6:.1f})", 'Ice sheet'], 2, 0.115, fs=6.4)
fig.text(0.283, SY-0.058, f"Million km². Today: {DS['permafrost_now']/1e6:.1f} (Plate 8b).", fontsize=6.2, color='#444', va='top')
HB = [-1, -0.5, -0.2, 0.2, 0.5, 1.0]
HCOL = [(60, 100, 170), (120, 160, 210), (190, 210, 230), (240, 240, 236), (246, 210, 160), (236, 150, 90), (200, 80, 50)]
imgE = np.asarray(HCOL, np.uint8)[np.digitize(HOL, HB)]
LANDF = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
imgE = np.where(LANDF[..., None], imgE, (imgE.astype(np.float32)*0.5 + np.array([226, 234, 243])*0.5).astype(np.uint8)).astype(np.uint8)
ax = small(0.531, 'E_', imgE, "E. HOLOCENE OPTIMUM (6,000 YEARS AGO)", "summer temperature anomaly, °C (July in the north, January in the south)")
plt.rcParams['hatch.color'] = '#1f5a1f'; plt.rcParams['hatch.linewidth'] = 0.8
tag('E_green', ax.contourf(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(GREEN.astype(np.float32), 1), levels=[0.5, 2], colors='none', hatches=['////'], zorder=4))
leg(0.531, SY-0.030, HCOL, ['-1 or colder', '-1 to -0.5', '-0.5 to -0.2', '-0.2 to 0.2', '0.2 to 0.5', '0.5 to 1', 'Over 1'], 4, 0.058, fs=6.4)
fig.text(0.531, SY-0.058, f"Hatched: green deserts ({DS['hol']['green_km2']/1e6:.1f} million km²), grassland under the stronger monsoon (its cooling is not modelled).", fontsize=6.2, color='#444', va='top')
mark('legend', fig)
# ---------- F. ice sheets ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. ICE SHEETS 21,000 YEARS AGO", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.120, X1+0.165, X1+0.210, X1+0.255]
for x_, t in zip(cx, ['Ice sheet', 'Area', 'Volume', 'Thickest', 'Sea level']): fig.text(x_, y, t, fontsize=6.9, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.009
for x_, t in zip(cx, ['', 'million km²', 'million km³', 'm', 'equivalent, m']): fig.text(x_, y, t, fontsize=6.0, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
small_ = [d for d in DS['sheets'] if d['max_thk'] < 500]
for d in [d for d in DS['sheets'] if d['max_thk'] >= 500]:
    vals = [d['name'], f"{d['area_km2']/1e6:.2f}", f"{d['vol_km3']/1e6:.2f}", f"{d['max_thk']:,.0f}", f"{d['sle']:.1f}"]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.6, color=INK, va='center', ha='left' if x_ == X1 else 'right')
    y -= 0.0088
if small_:
    vals = [f"Tropical ice caps ({len(small_)})", f"{sum(d['area_km2'] for d in small_)/1e6:.2f}", f"{sum(d['vol_km3'] for d in small_)/1e6:.2f}", '', f"{sum(d['sle'] for d in small_):.1f}"]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.6, color=INK, va='center', ha='left' if x_ == X1 else 'right')
    y -= 0.0088
fig.add_artist(plt.Line2D([X1, cx[-1]], [y + 0.004, y + 0.004], transform=fig.transFigure, color=INK, lw=0.4))
vals = ['All ice', f"{DS['ice_km2']/1e6:.1f}", f"{DS['ice_vol']/1e6:.1f}", '', f"{DS['sle_total']:.0f}"]
for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.6, color=INK, va='center', ha='left' if x_ == X1 else 'right', fontweight='bold')
y -= 0.012
fig.text(X1, y, f"Today's ice holds {DS['sle_present']:.0f} m (Plate 8b), so the glacial ice locked {DS['sle_excess']:.0f} m more water: the sea stood about {abs(DS['sea_level']):.0f} m\n"
         "lower, not 120 m as on the Earth, where the great northern ice sheets (Laurentide, Fennoscandian) stood on wide lowlands near the pole.\n"
         f"Exposed shelves: {DS['exposed_km2']/1e6:.1f} million km² (land {DS['land_now']/1e6:.0f} → {DS['land_lgm']/1e6:.0f} million km²).", fontsize=6.1, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------- G. biomes, bridges, lakes ----------
X2 = 0.335; y = 0.232
fig.text(X2, y, "G. A DIFFERENT WORLD", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
fig.text(X2, y, "Biome (same rules)", fontsize=6.9, fontweight='bold', color=INK, va='center'); fig.text(X2+0.135, y, "Today", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X2+0.175, y, "21 ka", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right'); y -= 0.005
fig.add_artist(plt.Line2D([X2, X2+0.175], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for k, (nm, (a, b)) in enumerate(DS['biomes'].items()):
    fig.text(X2, y, nm, fontsize=6.4, color=INK, va='center'); fig.text(X2+0.135, y, f"{a/1e6:.1f}", fontsize=6.4, color=INK, va='center', ha='right')
    fig.text(X2+0.175, y, f"{b/1e6:.1f}", fontsize=6.4, color=INK, va='center', ha='right'); y -= 0.0083
fig.text(X2, y - 0.002, "Million km²; on the land of each time.", fontsize=6.0, color='#555', va='top')
X3 = 0.535; y = 0.232
fig.text(X3, y, "Land bridges", fontsize=7.2, fontweight='bold', color=INK, va='center'); y -= 0.012
for b in DS['bridges'][:10]:
    fig.text(X3, y, b['name'].replace(' land bridge', ''), fontsize=6.3, color=INK, va='center')
    fig.text(X3+0.205, y, f"{abs(b['lat']):.0f}° {'N' if b['lat'] > 0 else 'S'} {abs(b['lon']):.0f}° {'E' if b['lon'] > 0 else 'W'}", fontsize=6.3, color='#555', va='center', ha='right'); y -= 0.0082
y -= 0.004
fig.text(X3, y, "Pluvial lakes", fontsize=7.2, fontweight='bold', color=INK, va='center'); y -= 0.012
for d in DS['lakes'][:5]:
    fig.text(X3, y, d['name'] + (f" ({d['nation']})" if d['nation'] else ''), fontsize=6.3, color=INK, va='center')
    fig.text(X3+0.205, y, f"{d['area_km2']:,.0f} km²", fontsize=6.3, color='#555', va='center', ha='right'); y -= 0.0082
fig.text(X3, y - 0.002, f"Earth: Lake Bonneville about 51,000 km².", fontsize=6.0, color='#555', va='top')
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 11. The Last Glacial\nMaximum, 21,000 years ago", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. The San and the orbit are those of the Earth,\n"
         "so the ice ages are paced alike. Cooling of -6 °C on the planet (PMIP4), stronger at the poles and on\n"
         "land; drier, with the winter storm tracks nearer the equator. Ice sheets where the glacial snow line\n"
         "(degree days, Plate 8a) lies below the surface, spread down to 1,200 m under it, with the plastic\n"
         "profile of Nye. Sea level from the ice: the shelf of the IGS map falls to 140 m at its edge. Biomes\n"
         "and permafrost from the glacial climate. Holocene optimum: insolation of 6,000 years ago (Bergamo,\n"
         f"1978; +{DS['hol']['dq_65n_jun']:.0f} W/m² at 65° N in June); the summer warming is stronger over land (Briarelli and\n"
         "others, 2020), and in this model it grows inland and on dry ground.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Tierni, J.E., and others, 2020, Glacial cooling and climate sensitivity revisited: Nature\n   Ionica, v. 584, p. 569–573.',
           'Kageyama-Rossi, M., and others, 2017, The PMIP4 contribution to CMIP6, Part 4: Geoscientific\n   Model Development of Ionio, v. 10, p. 4035–4055.',
           'Clarke-Ueda, P.U., and others, 2009, The Last Glacial Maximum: Science of Ionio, v.\n   325, p. 710–714.',
           'Bergamo, A., 1978, Long-term variations of daily insolation and Quaternary climatic\n   changes: Ionian Journal of the Atmospheric Sciences, v. 35, p. 2362–2367.',
           'Briarelli, C.M., and others, 2020, Large-scale features and evaluation of the PMIP4-CMIP6\n   midHolocene simulations: Climate of the Past of Ionio, v. 16, p. 1847–1872.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 11", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa11_sheet')
fig.savefig('ioaa_plate11_glacial_maximum.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key in ('paleogeography', 'cooling'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8)
    if key == 'paleogeography':
        rg[..., :3] = imgA; rg[..., 3] = np.where(I8 | EXP8 | LK8, 220, 0)
    else:
        rg[..., :3] = imgB; rg[..., 3] = 150
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa11_{key}_overlay'); f2.savefig(f'ioaa_plate11_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('C_', 'glacial_biomes'), ('D_', 'glacial_permafrost'), ('E_', 'holocene')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    if key in ['holocene']: bg |= ~L8                                 # land only
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa11_{key}_overlay'); f2.savefig(f'ioaa_plate11_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
