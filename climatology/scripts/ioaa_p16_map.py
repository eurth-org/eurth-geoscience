"""IOAA Climate Atlas of Eurth, Plate 16: sea level and coastal vulnerability."""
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
SL = np.load('ioaa_sealevel.npz'); DS = json.load(open('ioaa_sealevel.json'))['stats']
RSLR = SL['rslr']; VLM = SL['vlm']; RISK1 = SL['risk1']; LECZ = SL['lecz']; CVC = SL['cvc']; DELTA = SL['delta']; COAST = SL['coast']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 16", fontsize=13, color=INK, va='center', ha='right')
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
LANDC = np.array([238, 234, 224], np.uint8); SEAC = np.array([226, 234, 243], np.uint8)
up = lambda A, it=cv2.INTER_LINEAR: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=it)
edge8 = L8 ^ ndi.binary_erosion(L8, iterations=1)
band8 = ndi.distance_transform_edt(~edge8) <= 15
yy8, xx8 = np.nonzero(band8)
C2 = COAST
_, (cy_, cx_) = ndi.distance_transform_edt(~C2, return_indices=True)
def band(img, F, bounds, cols):
    v = F[cy_[yy8//2, xx8//2], cx_[yy8//2, xx8//2]]
    img[yy8, xx8] = np.asarray(cols, np.uint8)[np.digitize(v, bounds)]
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
# A: relative sea-level rise
RB = [-4, -2, 0, 1.5, 2.5, 3.0, 3.5, 4.0, 5.0, 6.5]
RCOL = [(40, 110, 60), (90, 160, 100), (170, 210, 170), (220, 236, 240), (190, 214, 236), (150, 190, 226), (110, 160, 212), (90, 120, 196), (130, 90, 180), (180, 60, 140), (140, 20, 80)]
oc = np.asarray(RCOL, np.uint8)[np.digitize(up(RSLR), RB)]
imgA = np.where(L8[..., None], LANDC, (oc.astype(np.float32)*0.55 + SEAC*0.45).astype(np.uint8)).astype(np.uint8)
band(imgA, RSLR, RB, RCOL)
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(imgA, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. SEA-LEVEL RISE RELATIVE TO THE LAND", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "mm a year, 1993–2026: the ocean's rise minus the rise of the land (coast band; the sea shaded)", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, RCOL, ['Falling, 4+', 'Falling, 2–4', 'Falling, 0–2', '0–1.5', '1.5–2.5', '2.5–3.0', '3.0–3.5', '3.5–4.0', '4.0–5.0', '5.0–6.5', '6.5 or more'], 6, 0.078)
fig.text(0.030, 0.522, f"Global mean {DS['gmsl']} mm a year (Earth: 3.3). The sea falls where the crust rebounds from the glacial ice of Plate 11 (up to {DS['gia_max']:.0f} mm a year), rises fastest on sinking deltas.", fontsize=6.4, color='#444', va='center')
# B: land at risk
imgB = np.where(L8[..., None], LANDC, SEAC).astype(np.uint8)
LZ8 = ndi.binary_dilation(up(LECZ.astype(np.float32)) > 0.5, iterations=4) & ~ndi.binary_erosion(~L8, iterations=2) ; R8 = ndi.binary_dilation(up(RISK1.astype(np.float32)) > 0.5, iterations=5)
imgB[LZ8] = (246, 206, 140); imgB[R8] = (200, 40, 40)
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(imgB, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
tag('B_deltas', ax.contour(np.arange(4000)/2 + 0.25, np.arange(2000)/2 + 0.25, ndi.gaussian_filter((DELTA > 0).astype(np.float32), 1.5), levels=[0.5], colors='#3a2a6a', linewidths=0.6, zorder=5))
for d in DS['deltas'][:8]:
    tag('B_labels', ax.text(d['x']/2 + 6, d['y']/2, d['name'], fontsize=5.4, color='#3a2a6a', fontstyle='italic', zorder=7, va='center', path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
fig.text(0.515, 0.575+MH+0.012, "B. LOW COASTS AND DELTAS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "land flooded by +1 m of sea level at high tide; low elevation coastal zone below 10 m", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.515, 0.548, [(200, 40, 40), (246, 206, 140)], [f"Under water with +1 m ({DS['risk_km2']/1e3:,.0f} thousand km²)", f"Below 10 m ({DS['lecz_km2']/1e6:.1f} million km², {DS['lecz_pct']:.1f} % of the land)"], 2, 0.20)
fig.add_artist(plt.Line2D([0.515+0.40, 0.515+0.414], [0.548, 0.548], transform=fig.transFigure, color='#3a2a6a', lw=0.8))
fig.text(0.515+0.418, 0.548, f"Delta ({DS['n_deltas']})", fontsize=7.4, color='#333', va='center')
fig.text(0.515, 0.534, "Areas drawn wider than true scale to be seen. Earth: about 2 % of the land lies below 10 m near the coast (McGranahan-Ito and others, 2007).", fontsize=6.4, color='#444', va='center')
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
CCOL = [(120, 170, 110), (230, 220, 120), (240, 150, 60), (200, 40, 40)]
imgC = np.where(L8[..., None], LANDC, SEAC).astype(np.uint8)
band(imgC, CVC.astype(np.float32), [1.5, 2.5, 3.5], CCOL)
imgC = cv2.resize(imgC, (2000, 1000), interpolation=cv2.INTER_AREA)
small(0.035, 'C_', imgC, "C. COASTAL VULNERABILITY INDEX", "IGS index of six variables (Tieri and Ammari-Klose, 1999)")
leg(0.035, SY-0.030, CCOL, ['Low', 'Moderate', 'High', 'Very high'], 4, 0.058, fs=6.6)
fig.text(0.035, SY-0.045, "Geology, slope, sea-level rise, waves, tidal range, storm surge; quartiles of the coast.", fontsize=6.2, color='#444', va='top')
VB = [-6, -3, -1, -0.3, 0.3, 1, 3, 6]
VCOL = [(170, 30, 50), (220, 90, 70), (246, 170, 130), (250, 220, 200), (240, 240, 236), (200, 228, 200), (130, 196, 140), (60, 150, 90), (20, 100, 60)]
VL = VLM - np.where(DELTA > 0, -0, 0)
vimg = np.asarray(VCOL, np.uint8)[np.digitize(cv2.resize(VLM, (2000, 1000), interpolation=cv2.INTER_AREA), VB)]
LF1 = cv2.resize(L8.astype(np.uint8), (2000, 1000), interpolation=cv2.INTER_NEAREST) > 0
vimg[~LF1] = SEAC
DL1 = cv2.resize((DELTA > 0).astype(np.uint8), (2000, 1000), interpolation=cv2.INTER_MAX if False else cv2.INTER_NEAREST) > 0
vimg[DL1] = (170, 30, 50)
small(0.283, 'D_', vimg, "D. VERTICAL LAND MOTION", "mm a year: rebound from the glacial ice (up), bulge and deltas (down)")
leg(0.283, SY-0.030, VCOL, ['Down 6+', 'Down 3–6', 'Down 1–3', 'Down 0.3–1', '±0.3', 'Up 0.3–1', 'Up 1–3', 'Up 3–6', 'Up 6+'], 5, 0.046, fs=6.0)
WVB = [0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]
WVCOL = [(236, 242, 248), (210, 226, 242), (176, 204, 232), (140, 180, 220), (110, 150, 206), (90, 120, 190), (80, 80, 160), (70, 40, 120)]
wimg = np.asarray(WVCOL, np.uint8)[np.digitize(cv2.resize(SL['wave'], (2000, 1000), interpolation=cv2.INTER_AREA), WVB)]
wimg[LF1] = LANDC
small(0.531, 'E_', wimg, "E. WAVES", "mean significant wave height, m, from the winds of Plate 3b (erosion of open coasts)")
leg(0.531, SY-0.030, WVCOL, ['Under 0.4', '0.4–0.6', '0.6–0.8', '0.8–1.0', '1.0–1.2', '1.2–1.5', '1.5–2.0', '2.0 or more'], 4, 0.058, fs=6.4)
mark('legend', fig)
# ---------- F. deltas ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. THE GREAT DELTAS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.130, X1+0.175, X1+0.215, X1+0.255, X1+0.300]
for x_, t in zip(cx, ['Delta (nation)', 'Area', 'Below 5 m', 'Sinking', 'Relative rise']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.009
for x_, t in zip(cx, ['', 'km²', 'km²', 'mm/yr', 'mm/yr']): fig.text(x_, y, t, fontsize=6.0, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, cx[4]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['deltas'][:12]:
    nm = d['name'] + (f" ({d['nation']})" if d['nation'] else '')
    vals = [nm, f"{d['area_km2']:,.0f}", f"{d['low5_km2']:,.0f}", f"{d['subs']:.1f}", f"{d['rslr']:.1f}"]
    for x_, v in zip(cx, vals):
        t_ = fig.text(x_, y, v, fontsize=6.4, color=INK, va='center', ha='left' if x_ == X1 else 'right')
        if x_ == X1:                                                    # review F107: a long name is set smaller, not cut
            w_ = t_.get_window_extent(fig.canvas.get_renderer()).width/fig.bbox.width
            if w_ > 0.098: t_.set_fontsize(6.4*0.098/w_)
    y -= 0.0083
fig.text(X1, y - 0.002, "Deltas sink as their young mud compacts (and faster where water or oil is pumped from them).", fontsize=6.0, color='#555', va='top')
mark('table', fig)
# ---------- G. nations and places ----------
X2 = 0.360; y = 0.232
fig.text(X2, y, "G. NATIONS AND TOWNS AT RISK", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X2, X2+0.120, X2+0.160, X2+0.200]
for x_, t in zip(cx, ['Nation', 'Under +1 m', 'Share', 'Very high CVI']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X2 else 'right')
y -= 0.005; fig.add_artist(plt.Line2D([X2, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['nations'][:10]:
    vals = [d['name'], f"{d['risk_km2']:,.0f} km²", f"{d['risk_pct']:.1f} %", f"{d['vh']:.0f} % of coast"]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.4, color=INK, va='center', ha='left' if x_ == X2 else 'right')
    y -= 0.0083
y -= 0.006
fig.text(X2, y, "Low-lying coastal towns", fontsize=7.0, fontweight='bold', color=INK, va='center'); y -= 0.011
for p in DS['places'][:6]:
    nm = f"{p['name']} ({p['nation']})" if p['nation'] else p['name']
    fig.text(X2, y, nm, fontsize=6.4, color=INK, va='center')
    fig.text(X2 + 0.200, y, f"{p['elev']:.0f} m, rise {p['rslr']:.1f} mm/yr", fontsize=6.4, color='#333', va='center', ha='right'); y -= 0.0083
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 16. Sea level and coastal\nvulnerability", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Sea-level rise 1993–2026: global 3.4 mm a\n"
         "year (warming of Plate 12, melt of Plate 8b), faster over the warm gyres (Plate 4b), minus the motion\n"
         "of the land: rebound where the glacial ice of Plate 11 has melted, the sinking bulge around it\n"
         "(Pelletti, 2004) and compacting deltas (Sivitti and others, 2009). +1 m: land below 1 m above the\n"
         "mean higher high water of Plate 15 that the sea reaches. Deltas: river mouths of the IGS map on\n"
         "alluvial ground (SIM 2026-8). Coastal vulnerability index after the IGS (1999).")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Tieri, E.R., and Ammari-Klose, E.S., 1999, National assessment of coastal vulnerability to\n   sea-level rise: Ionian Geological Survey Open-File Report 99-593.',
           'Pelletti, W.R., 2004, Global glacial isostasy and the surface of the ice-age Eurth, the\n   ICE-5G (VM2) model and GRACE: Annual Review of Eurth and Planetary Sciences, v. 32, p.\n   111–149.',
           'Sivitti, J.P.M., and others, 2009, Sinking deltas due to human activities: Nature Geoscience,\n   v. 2, p. 681–686.',
           'McGranahan-Ito, G., Balk, D., and Anderson, B., 2007, The rising tide, assessing the\n   risks of climate change and human settlements in low elevation coastal zones:\n   Environment and Urbanization of Ionio, v. 19, p. 17–37.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 16", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa16_sheet')
fig.savefig('ioaa_plate16_sea_level.png', dpi=200, facecolor='white')
plt.close(fig)
import gc
for key in ('rise', 'flood', 'cvi'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8)
    if key == 'rise':
        rg[..., :3] = imgA; al = np.zeros((H8, W8), np.uint8); al[yy8, xx8] = 230; rg[..., 3] = al
    elif key == 'flood':
        rg[..., :3] = imgB; rg[..., 3] = np.where(LZ8 | R8, 220, 0)
    else:
        im3 = np.zeros((H8, W8, 3), np.uint8); band(im3, CVC.astype(np.float32), [1.5, 2.5, 3.5], CCOL); rg[..., :3] = im3
        al = np.zeros((H8, W8), np.uint8); al[yy8, xx8] = 230; rg[..., 3] = al
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa16_{key}_overlay'); f2.savefig(f'ioaa_plate16_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('D_', 'land_motion'), ('E_', 'waves')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {'land_motion': [(240, 240, 236)]}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa16_{key}_overlay'); f2.savefig(f'ioaa_plate16_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
