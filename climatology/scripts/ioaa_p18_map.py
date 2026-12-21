"""IOAA Climate Atlas of Eurth, Plate 18: ozone and UV index."""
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
OZ = np.load('ioaa_ozone.npz'); DS = json.load(open('ioaa_ozone.json'))['stats']
ANN = OZ['ann']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 18", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Ozone and ultraviolet", fontsize=9.5, color='#555', va='center', ha='right')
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
SEAC = np.array([222, 230, 240], np.float32); BARE = np.array([240, 237, 228], np.uint8)
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
def ramp(F, bounds, cols, land, sea_fade=0.0):
    i = np.digitize(F, bounds); img = np.asarray(cols, np.uint8)[i]
    if sea_fade: img = np.where(land[..., None], img, (img.astype(np.float32)*(1 - sea_fade) + SEAC*sea_fade).astype(np.uint8)).astype(np.uint8)
    return img
OB = [180, 220, 250, 270, 290, 310, 330, 350, 380]
OCOL = [(90, 10, 80), (190, 70, 160), (90, 80, 180), (60, 110, 200), (70, 160, 200), (110, 196, 170), (180, 214, 120), (236, 214, 90), (244, 160, 60), (222, 90, 50)]
imgA = ramp(up(ANN), OB, OCOL, L8)
UB = [1, 3, 6, 8, 11, 14]
UCOL = [(232, 240, 232), (140, 200, 90), (240, 230, 80), (246, 170, 60), (226, 70, 50), (160, 60, 170), (90, 30, 120)]   # WHO colours (and 14+)
imgB = ramp(up(OZ['uv_jan']), UB, UCOL, L8, 0.45)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
XX = np.arange(W)+0.5; YY = np.arange(H)+0.5
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. TOTAL OZONE", "mean column of the year, Dobson units (DU)"),
                               ('B_', imgB, 0.515, "B. UV INDEX IN JANUARY", "typical noon UV index of the month (clear spells and cloud together)")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    if key == 'A_':
        cs = ax.contour(XX, YY, ndi.gaussian_filter(ANN, 2), levels=list(range(260, 420, 20)), colors='#26323f', linewidths=0.35, alpha=0.7, zorder=5); tag('A_iso', cs)
        tag('A_labels', ax.clabel(cs, fmt='%d', fontsize=5.2, inline=True))
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, OCOL, ['Under 180', '180–220', '220–250', '250–270', '270–290', '290–310', '310–330', '330–350', '350–380', '380 or more'], 5, 0.094)
fig.text(0.030, 0.522, f"Mean {DS['o3_mean']:.0f} DU (Earth about 300): thin in the tropics, thick in the late-winter high latitudes (Brewer–Dobson circulation).", fontsize=6.6, color='#444', va='center')
UVL = ['0–1', '1–2 Low', '3–5 Moderate', '6–7 High', '8–10 Very high', '11–13 Extreme', '14 or more']
leg(0.515, 0.548, UCOL, UVL, 4, 0.118)
fig.text(0.515, 0.522, "WHO colours. Clear-sky noon values are higher by up to a third; see the scale in section F.", fontsize=6.6, color='#444', va='center')
mark('legend', fig)
# ---------- C, D small; E polar ----------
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
imgC = np.asarray(UCOL, np.uint8)[np.digitize(OZ['uv_jul'], UB)]
imgC = np.where(LANDF[..., None], imgC, (imgC.astype(np.float32)*0.55 + SEAC*0.45).astype(np.uint8)).astype(np.uint8)
small(0.035, 'C_', imgC, "C. UV INDEX IN JULY", "typical noon UV index of the month")
leg(0.035, SY-0.030, UCOL, UVL, 4, 0.058, fs=6.0)
EB = [1, 30, 60, 120, 180, 240]
ECOL = [(240, 237, 228), (226, 210, 236), (200, 170, 220), (170, 120, 200), (136, 76, 176), (100, 40, 140), (70, 20, 100)]
imgD = np.asarray(ECOL, np.uint8)[np.digitize(OZ['extreme'], EB)]; imgD[~LANDF] = SEAC.astype(np.uint8)
small(0.283, 'D_', imgD, "D. EXTREME UV DAYS", "days a year with a typical noon UV index of 11 or more")
leg(0.283, SY-0.030, ECOL, ['None', '1–30', '30–60', '60–120', '120–180', '180–240', '240 or more'], 4, 0.058, fs=6.6)
# E: Antargis ozone hole in October, south polar stereographic
PANEL = 'E_'
NS = 900; RM = 2*6371*np.tan(np.radians((90 - 35)/2))
g = (np.arange(NS) + 0.5)/NS*2*RM - RM; GX, GY = np.meshgrid(g, g)
GR = np.hypot(GX, GY); GLAT = -(90 - 2*np.degrees(np.arctan(GR/(2*6371)))); GLON = np.degrees(np.arctan2(GX, GY))
mx = ((GLON + 180)/360*W - 0.5).astype(np.float32) % W; my = ((90 - GLAT)/180*H - 0.5).astype(np.float32)
SL = (cv2.remap(LANDF.astype(np.float32), mx, my, cv2.INTER_NEAREST) > 0.5) & (GR <= RM)
SO = cv2.remap(OZ['oct'].astype(np.float32), mx, my, cv2.INTER_LINEAR)
imgE = ramp(SO, OB, OCOL, SL); imgE[GR > RM] = 255
axE = fig.add_axes([0.556, SY - 0.062, 0.150, 0.150*FW/FH]); axE.axis('off')
tag('E_fill', axE.imshow(imgE, extent=(0, NS, 0, NS), origin='upper', interpolation='antialiased', zorder=1))
xx = np.arange(NS) + 0.5
tag('E_coast', axE.contour(xx, NS - xx, SL.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.4, zorder=4))
tag('E_iso', axE.contour(xx, NS - xx, np.where(GR <= RM, SO, np.nan), levels=[220], colors='white', linewidths=1.2, zorder=5))
tag('E_iso', axE.contour(xx, NS - xx, np.where(GR <= RM, SO, np.nan), levels=[220], colors='#26323f', linewidths=0.5, zorder=5, linestyles=[(0, (3, 2))]))
th = np.linspace(0, 2*np.pi, 721)
for la_ in (-40, -50, -60, -70, -80):
    r = 2*6371*np.tan(np.radians((90 + la_)/2))/RM*NS/2
    tag('E_grid', axE.plot(NS/2 + r*np.cos(th), NS/2 + r*np.sin(th), color='#4a5a68', lw=0.3, alpha=0.5, zorder=3)[0])
for lo_ in range(0, 360, 30):
    a = np.radians(lo_); tag('E_grid', axE.plot([NS/2, NS/2 + NS/2*np.sin(a)], [NS/2, NS/2 + NS/2*np.cos(a)], color='#4a5a68', lw=0.3, alpha=0.5, zorder=3)[0])
    L_ = lo_ if lo_ <= 180 else lo_ - 360
    tag('E_frame', axE.text(NS/2 + NS/2*1.07*np.sin(a), NS/2 + NS/2*1.07*np.cos(a), '180°' if lo_ == 180 else f"{abs(L_)}°{'E' if L_ > 0 else ('W' if L_ < 0 else '')}", fontsize=5.2, color='#333', ha='center', va='center'))
tag('E_frame', axE.plot(NS/2 + NS/2*np.cos(th), NS/2 + NS/2*np.sin(th), color=INK, lw=0.8, zorder=7)[0])
axE.set_xlim(-NS*0.09, NS*1.09); axE.set_ylim(-NS*0.09, NS*1.09)
fig.text(0.531, SY+SH+0.020, "E. THE ANTARGIS OZONE HOLE", fontsize=10, fontweight='bold', color=INK, va='bottom')
fig.text(0.531, SY+SH+0.006, "total ozone in October, DU; white line: 220 DU (hole edge); polar stereographic", fontsize=7.2, color='#555', va='bottom')
mark('legend', fig)
# ---------- F. UV scale ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. UV INDEX SCALE (WHO)", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
SC = [('1–2', 'Low', 'No protection needed', 'over 60 min'), ('3–5', 'Moderate', 'Shade at midday; hat, sunscreen', '30–45 min'),
      ('6–7', 'High', 'Reduce time in the sun 11–16 h', '15–25 min'), ('8–10', 'Very high', 'Avoid the midday sun', '10–15 min'),
      ('11+', 'Extreme', 'Stay indoors at midday', 'under 10 min')]
cx = [X1, X1+0.040, X1+0.090, X1+0.270]
for x_, t in zip(cx, ['UVI', 'Category', 'Protection', 'Sunburn, fair skin']): fig.text(x_, y, t, fontsize=6.9, fontweight='bold', color=INK, va='center', ha='left' if x_ != cx[-1] else 'right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for k, r_ in enumerate(SC):
    fig.add_artist(Rectangle((X1 - 0.010, y - 0.004), 0.007, 0.008, transform=fig.transFigure, facecolor=np.asarray(UCOL[k+1])/255, edgecolor='#555', lw=0.3))
    for x_, v in zip(cx, r_): fig.text(x_, y, v, fontsize=6.5, color=INK, va='center', ha='left' if x_ != cx[-1] else 'right')
    y -= 0.0088
y -= 0.004
hm = DS['hole_km2']; mx_m = max(hm, key=lambda k_: hm[k_])
MONS = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
fig.text(X1, y, f"Ozone hole (below 220 DU): largest in {MONS[int(mx_m)]}, {DS['hole_max']:.0f} million km² (Earth 1991–2020: about 24); lowest column\n"
         f"{DS['o3_min']:.0f} DU in {MONS[DS['o3_min_month']]} (NOAA South Pole record, Earth: about 120–150). Each 1 % less ozone gives about 1.2 % more UV.\n"
         f"The Argic vortex is disturbed by the ring of continents: only small spring losses in the north, as in the Arctic.", fontsize=6.2, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------- G. nations and places ----------
X2 = 0.405; y = 0.232
fig.text(X2, y, "G. HIGHEST UV", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
fig.text(X2, y, "Nation", fontsize=6.9, fontweight='bold', color=INK, va='center'); fig.text(X2+0.125, y, "Extreme days", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X2+0.165, y, "Peak", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X2+0.19, y, "Place (nation)", fontsize=6.9, fontweight='bold', color=INK, va='center'); fig.text(X2+0.33, y, "Highest UVI", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X2, X2+0.33], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
MS = 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split()
for k in range(10):
    d = DS['nations'][k]; p = DS['places_high'][k]
    fig.text(X2, y, f"{k+1:>2}  {d['name']}", fontsize=6.5, color=INK, va='center'); fig.text(X2+0.125, y, f"{d['extreme']:.0f}", fontsize=6.5, color=INK, va='center', ha='right')
    fig.text(X2+0.165, y, MS[d['month']], fontsize=6.5, color=INK, va='center', ha='right')
    nm = f"{p['name']} ({p['nation']})" if p['nation'] else p['name']
    fig.text(X2+0.19, y, nm[:26], fontsize=6.5, color=INK, va='center'); fig.text(X2+0.33, y, f"{p['uvmax']:.1f}", fontsize=6.5, color=INK, va='center', ha='right')
    y -= 0.0088
fig.text(X2, y - 0.003, "Extreme days: typical noon UVI 11 or more (nation mean). Highest UVI: the month of the strongest typical noon sun.", fontsize=6.1, color='#444', va='top')
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 18. Ozone and UV index\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection (maps A–D); sphere of radius 6 371 km. Ozone: the zonal climatology of\n"
         "the Earth (TOMS/SBUV) with a planetary wave from the winter land-sea contrast. Ozone hole: Antargis\n"
         "is a polar continent in an open circumpolar ocean (Plate 4b), so its winter vortex is as strong as\n"
         "the Antarctic one: up to 55 % depletion inside 65° S, August–November. UV index: WHO formula\n"
         "12.5 µ^2.42 (ozone/300)^-1.23 at solar noon, +7 % per km of height, +25 % over snow (Plate 8a),\n"
         "times the cloud factor 0.55 + 0.45 x relative sunshine (Plate 13).")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['WHO-Ionio, 2002, Global solar UV index, a practical guide: Ionio, 28 p.',
           'Madronici, S., 2007, Analytic formula for the clear-sky UV index: Photochemistry and\n   Photobiology of Ionio, v. 83, p. 1537–1538.',
           'Farmani, J.C., Gardiner, B.G., and Shanklin, J.D., 1985, Large losses of total ozone\n   in Antargis reveal seasonal ClOx/NOx interaction: Nature Ionica, v. 315, p.\n   207–210.',
           'Fioletti, V.E., and others, 2002, Global and zonal total ozone variations estimated from\n   ground-based and satellite measurements: Ionian Journal of Geophysical Research, v.\n   107, 4647.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 18", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa18_sheet')
fig.savefig('ioaa_plate18_ozone_uv.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key in ('ozone', 'uv_january', 'uv_july'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    if key == 'ozone': img = imgA
    elif key == 'uv_january': img = ramp(up(OZ['uv_jan']), UB, UCOL, L8)
    else: img = ramp(up(OZ['uv_jul']), UB, UCOL, L8)
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = 150
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa18_{key}_overlay'); f2.savefig(f'ioaa_plate18_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('D_', 'extreme_uv')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa18_{key}_overlay'); f2.savefig(f'ioaa_plate18_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
