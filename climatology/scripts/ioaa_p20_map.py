"""IOAA Climate Atlas of Eurth, Plate 20: wildfires."""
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
FI = np.load('ioaa_fire.npz'); DS = json.load(open('ioaa_fire.json'))['stats']
D21 = FI['d21']; BA = FI['ba']; REG = FI['reg']; PEAK = FI['peak']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 20", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Land and ecosystems", fontsize=9.5, color='#555', va='center', ha='right')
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
LANDC = np.array([238, 234, 224], np.uint8); SEAC = np.array([226, 234, 243], np.uint8)
up = lambda A, it=cv2.INTER_LINEAR: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=it)
edge8 = L8 ^ ndi.binary_erosion(L8, iterations=1)
band8 = ndi.distance_transform_edt(~edge8) <= 15
yy8, xx8 = np.nonzero(band8)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
MON = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
MON3 = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
def ramp(F, bounds, cols, base):
    o = np.asarray(cols, np.uint8)[np.digitize(F, bounds)]
    return o
L1 = cv2.resize(L8.astype(np.uint8), (2000, 1000), interpolation=cv2.INTER_NEAREST) > 0
# A: fire weather
DB = [5, 15, 30, 60, 90, 120, 180, 240, 300]
DCOL = [(246, 244, 232), (250, 236, 190), (248, 216, 140), (244, 186, 100), (236, 150, 70), (222, 112, 50), (200, 72, 40), (170, 40, 40), (130, 20, 50), (90, 10, 50)]
dimg = ramp(up(D21), DB, DCOL, None)
imgA = np.where(L8[..., None], dimg, SEAC).astype(np.uint8)
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(imgA, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. FIRE WEATHER", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "days a year of very high or extreme fire danger: Fire Weather Index 21.3 or more (IFFIS classes)", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, DCOL, ['Under 5', '5–15', '15–30', '30–60', '60–90', '90–120', '120–180', '180–240', '240–300', '300 or more'], 10, 0.045)
fig.text(0.030, 0.530, f"Land mean {DS['d21_land']:.0f} days. The index measures the weather only: deserts score highest but have little to burn (panel B).", fontsize=6.4, color='#444', va='center')
# B: burned area
BB = [0.001, 0.003, 0.01, 0.03, 0.06, 0.1, 0.15, 0.25]
BCOL = [(238, 234, 224), (246, 236, 196), (244, 218, 150), (240, 190, 110), (232, 152, 76), (216, 110, 52), (190, 70, 40), (150, 36, 36), (100, 20, 40)]
bimg = ramp(up(BA), BB, BCOL, None)
imgB = np.where(L8[..., None], bimg, SEAC).astype(np.uint8)
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(imgB, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
for d in DS['regions'][:12]:
    tag('B_labels', ax.text(d['x'], d['y'], d['name'], fontsize=5.4, color='#4a1a10', fontstyle='italic', ha='center', va='center', zorder=7,
                            path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
fig.text(0.515, 0.575+MH+0.012, "B. TYPICAL BURNED AREA", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "share of the land burned in an average year, per cent", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.515, 0.548, BCOL, ['Under 0.1', '0.1–0.3', '0.3–1', '1–3', '3–6', '6–10', '10–15', '15–25', '25 or more'], 9, 0.050)
fig.text(0.515, 0.530, f"{DS['burned_Mkm2']:.1f} million km² a year, {DS['burned_pct']:.1f} % of the land ({DS['savanna_share']:.0f} % in tropical savannas). Earth about {DS['earth_Mkm2']} million km² (GFED4s; Giglioli and others, 2013).", fontsize=6.4, color='#444', va='center')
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
RCOL = {1: (236, 190, 90), 2: (200, 120, 80), 3: (150, 170, 90), 4: (90, 110, 70), 5: (214, 222, 206)}
imgC = np.where(L1[..., None], LANDC, SEAC).astype(np.uint8)
for k_, c_ in RCOL.items(): imgC[REG == k_] = c_
small(0.035, 'C_', imgC, "C. FIRE REGIME", "kind of fire, from the biomes of Plate 6")
rk = DS['regime_km2']
nm_ = ['Savanna and grassland', 'Shrubland (chaparral)', 'Surface fires in forests', 'Crown fires (conifer, boreal)', 'Rare fires']
leg(0.035, SY-0.030, [RCOL[1], RCOL[2], RCOL[3]], nm_[:3], 3, 0.078, fs=6.0)
leg(0.035, SY-0.043, [RCOL[4], RCOL[5]], nm_[3:], 3, 0.078, fs=6.0)
MCOL = [(40, 80, 160), (60, 120, 190), (90, 170, 200), (110, 190, 150), (170, 200, 90), (230, 200, 60), (240, 160, 50), (226, 110, 50), (200, 70, 70), (160, 60, 120), (120, 60, 150), (70, 60, 160)]
pimg = np.asarray(MCOL, np.uint8)[PEAK]
pimg = np.where((L1 & (BA >= 0.001))[..., None], pimg, np.where(L1[..., None], LANDC, SEAC)).astype(np.uint8)
small(0.283, 'D_', pimg, "D. FIRE SEASON", "month with the most burning (0.1 % or more burned a year)")
leg(0.283, SY-0.030, MCOL, MON3, 6, 0.038, fs=6.2)
fig.text(0.283, SY-0.058, "Tropical fires burn in the dry season; mid-latitude fires in late summer.", fontsize=6.2, color='#444', va='top')
RET = np.where(BA > 1e-6, 1/np.maximum(BA, 1e-9), 1e9)
RB = [3, 10, 30, 100, 300, 1000]
RTC = [(120, 20, 40), (190, 60, 40), (232, 140, 70), (244, 206, 140), (214, 226, 196), (160, 196, 160), (100, 150, 120)]
eimg = np.asarray(RTC, np.uint8)[np.digitize(RET, RB)]
eimg = np.where((L1 & (REG > 0))[..., None], eimg, np.where(L1[..., None], LANDC, SEAC)).astype(np.uint8)
small(0.531, 'E_', eimg, "E. FIRE RETURN INTERVAL", "years between fires at one place (one over the share burned a year)")
leg(0.531, SY-0.030, RTC, ['Under 3', '3–10', '10–30', '30–100', '100–300', '300–1,000', '1,000 or more'], 4, 0.058, fs=6.4)
mark('legend', fig)
# ---------- F. regions ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. FIRE REGIONS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.140, X1+0.180, X1+0.190, X1+0.262]
hd = ['Ecoregion (nation)', 'Burned', 'Return', 'Fire season', 'Regime']
for x_, t in zip(cx, hd): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='right' if x_ in (cx[1], cx[2]) else 'left')
y -= 0.009
for x_, t in zip(cx, ['', 'km² a year', 'years', '', '']): fig.text(x_, y, t, fontsize=6.0, color='#555', va='center', ha='right' if x_ in (cx[1], cx[2]) else 'left')
y -= 0.005; fig.add_artist(plt.Line2D([X1, X1+0.310], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
RS = {'Savanna and grassland fires': 'grass', 'Shrubland fires': 'shrub', 'Surface fires in forests': 'surface', 'Crown fires in conifer and boreal forests': 'crown'}
for d in DS['regions'][:12]:
    nm = ' '.join(d['name'].split()) + (f" ({d['nations'][0]})" if d['nations'] and d['nations'][0] not in d['name'] else '')
    sea = 'all year' if d['start'] is None else f"{MON3[MON.index(d['start'])]}–{MON3[MON.index(d['end'])]} (peak {MON3[MON.index(d['peak'])]})"
    for x_, v in zip(cx, [nm[:34], f"{d['burned_km2']:,.0f}", f"{d['ret']:.0f}", sea, RS.get(d['regime'], '')]):
        fig.text(x_, y, v, fontsize=6.4, color=INK, va='center', ha='right' if x_ in (cx[1], cx[2]) else 'left')
    y -= 0.0083
fig.text(X1, y - 0.002, "Fire season: the months with 30 % or more of the peak month's burning.", fontsize=6.0, color='#555', va='top')
mark('table', fig)
# ---------- G. nations and towns ----------
X2 = 0.390; y = 0.232
fig.text(X2, y, "G. NATIONS AND TOWNS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X2, X2+0.120, X2+0.160, X2+0.205]
for x_, t in zip(cx, ['Nation', 'Burned', 'Share', 'Danger days']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X2 else 'right')
y -= 0.005; fig.add_artist(plt.Line2D([X2, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['nations'][:9]:
    for x_, v in zip(cx, [d['name'], f"{d['burned_km2']:,.0f} km²", f"{d['pct']:.1f} %", f"{d['d21']:.0f}"]): fig.text(x_, y, v, fontsize=6.4, color=INK, va='center', ha='left' if x_ == X2 else 'right')
    y -= 0.0083
y -= 0.006
fig.text(X2, y, "Towns among the most burned land", fontsize=7.0, fontweight='bold', color=INK, va='center'); y -= 0.011
for p in DS['places'][:6]:
    nm = f"{p['name']} ({p['nation']})" if p['nation'] else p['name']
    fig.text(X2, y, nm, fontsize=6.4, color=INK, va='center')
    fig.text(cx[-1], y, f"{100*p['ba']:.0f} % a year, peak {MON3[MON.index(p['peak'])]}", fontsize=6.4, color='#333', va='center', ha='right'); y -= 0.0083
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 20. Wildfires", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.028
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Ionian Fire Weather Index (Van Wagner-Ota,\n"
         "1987) run day by day over five years of daily weather made from the normals of Plates 1, 2b and 3b;\n"
         "noon values, codes restarted after frozen days. Burned area from the daily severity rating and the\n"
         "fuel of the biomes of Plate 6, scaled to the Earth's burned area by biome. Fire regions are the\n"
         "ecoregions of Plate 6. Ignitions are assumed to be everywhere (lightning of Plate 9b and people).")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Van Wagner-Ota, C.E., 1987, Development and structure of the Ionian Forest Fire Weather\n   Index System: Ionian Forest Service, Forestry Technical Report 35, 37 p.',
           'Giglioli, L., Randerson, J.T., and van der Werf, G.R., 2013, Analysis of daily, monthly, and\n   annual burned area using the fourth-generation global fire emissions database (GFED4): Ionian\n   Journal of Geophysical Research, Biogeosciences, v. 118, p. 317–328.',
           'San-Michele-Ayanz, J., and others, 2012, Comprehensive monitoring of wildfires in Ionio, the\n   Ionian Forest Fire Information System (IFFIS): InTech, p. 87–108.',
           'Olson-Ueda, D.M., and others, 2001, Terrestrial ecoregions of the world, a new map of life on\n   Eurth: BioScience of Ionio, v. 51, p. 933–938.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 20", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa20_sheet')
fig.savefig('ioaa_plate20_wildfires.png', dpi=200, facecolor='white')
plt.close(fig)
import gc
for key in ('danger', 'burned'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8)
    if key == 'danger':
        rg[..., :3] = dimg; rg[..., 3] = np.where(L8 & (up(D21) >= 5), 220, 0)
    else:
        rg[..., :3] = bimg; rg[..., 3] = np.where(L8 & (up(BA) >= 0.001), 220, 0)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa20_{key}_overlay'); f2.savefig(f'ioaa_plate20_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('C_', 'regime'), ('D_', 'season'), ('E_', 'return_interval')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa20_{key}_overlay'); f2.savefig(f'ioaa_plate20_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
