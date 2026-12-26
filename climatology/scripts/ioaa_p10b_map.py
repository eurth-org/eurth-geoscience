"""IOAA Climate Atlas of Eurth, Plate 10b: tropical cyclone impacts and risk."""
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
CY = np.load('ioaa_cyclone.npz'); BAS = CY['basin']
RK = np.load('ioaa_cyclone_risk.npz'); DS = json.load(open('ioaa_cyclone_risk.json'))['stats']; BB = DS['basins']
DS10 = json.load(open('ioaa_cyclone.json'))['stats']                          # the 100-year record of Plate 10a (F34)
RP1 = RK['rp1']; RP3 = RK['rp3']; V100 = RK['v100']; SURGE = RK['surge']; ZONE = RK['zone']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 10b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Tropical cyclones, sheet 2 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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
SEA = np.array([226, 234, 243], np.uint8); BARE = np.array([242, 239, 231], np.uint8)
LANDC = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# coastal band at 8000 x 4000: value of the nearest coastal cell of the 1000 x 2000 grid
COAST = RK['coast']
_, (cy_, cx_) = ndi.distance_transform_edt(~COAST, return_indices=True)
edge8 = L8 ^ ndi.binary_erosion(L8, iterations=1)
band8 = ndi.distance_transform_edt(~edge8) <= 17
yy8, xx8 = np.nonzero(band8)
def band_img(F, bounds, cols, never=None):
    img = np.where(L8[..., None], BARE, SEA).astype(np.uint8)
    v = F[cy_[yy8//4, xx8//4], cx_[yy8//4, xx8//4]]
    i = np.digitize(v, bounds); c = np.asarray(cols, np.uint8)[i]
    keep = v < (never if never is not None else np.inf)
    img[yy8[keep], xx8[keep]] = c[keep]
    return img
RB = [5, 10, 20, 50, 100, 300]
RCOL = [(150, 20, 40), (210, 50, 50), (240, 120, 60), (248, 184, 90), (250, 226, 140), (204, 222, 190), (160, 196, 210)]
imgA = band_img(RP1, RB, RCOL, never=1000); imgB = band_img(RP3, RB, RCOL, never=1000)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fc = np.asarray(c)/255 if not isinstance(c, str) else c
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=fc, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
def basins(ax, key):
    for b in BB:
        Bm = ndi.gaussian_filter((BAS == b['id']).astype(np.float32), 1.5)
        tag(key+'basins', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, Bm, levels=[0.5], colors='#7d8ea0', linewidths=0.5, linestyles=[(0, (6, 2, 1, 2))], zorder=5))
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. HURRICANES: RETURN PERIOD", "years between storms of category 1 or more passing within 93 km (50 nautical miles)"),
                               ('B_', imgB, 0.515, "B. MAJOR HURRICANES: RETURN PERIOD", "years between storms of category 3 or more passing within 93 km")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax); basins(ax, key)
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
for x_ in (0.030, 0.515):
    leg(x_, 0.548, RCOL, ['5 years or less', '5–10', '10–20', '20–50', '50–100', '100–300', '300–1,000'], 4, 0.118)
    fig.add_artist(plt.Line2D([x_+3*0.118, x_+3*0.118+0.014], [0.5355, 0.5355], transform=fig.transFigure, color='#7d8ea0', lw=0.7, ls=(0, (6, 2, 1, 2))))
    fig.text(x_+3*0.118+0.018, 0.5355, 'Basin of genesis (Plate 10a)', fontsize=7.4, color='#333', va='center')
fig.text(0.515, 0.522, "Coasts without a colour band: rarer than once in 1,000 years. Earth, category 1+: about 7 years at Miami, 20 at New Orleans (NOAA).", fontsize=6.6, color='#444', va='center')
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
SB = [0.5, 1, 2, 3, 5]
SCOL = [(226, 234, 243), (200, 222, 240), (150, 192, 226), (96, 150, 206), (50, 100, 180), (20, 50, 130)]
imgC = band_img(SURGE, SB, SCOL)
Z8 = cv2.resize(ZONE.astype(np.uint8), (W8, H8), interpolation=cv2.INTER_NEAREST) > 0
imgC[Z8 & ~band8] = (120, 170, 220)
ax = small(0.035, 'C_', imgC, "C. STORM SURGE", "100-year surge at the coast, m; surge zone (land below it, within 30 km)")
leg(0.035, SY-0.030, SCOL[1:] + [(120, 170, 220)], ['0.5–1 m', '1–2 m', '2–3 m', '3–5 m', '5 m or more', 'Surge zone'], 3, 0.077, fs=6.6)
fig.text(0.035, SY-0.058, f"Surge zone: {DS['zone_km2']/1e3:,.0f} thousand km². Broad, shallow shelves pile the water up (SLOSH model, NHC).", fontsize=6.2, color='#444', va='top')
# D: ACE bar chart
PANEL = 'D_'
axd = fig.add_axes([0.300, SY+0.012, SW-0.030, SH-0.010])
names = [b['name'].replace(' basin', '').replace(' Ocean', '\nOcean') for b in BB]
vals = [b['ace'] for b in BB]; col = ['#d4553a' if b['hemisphere'] == 'north' else '#3a78b5' for b in BB]
bars = axd.bar(range(len(BB)), vals, color=col, width=0.6, zorder=3); tag('D_fill', bars)
for i_, b in enumerate(BB):
    tag('D_fill', axd.text(i_, b['ace'] + 12, f"{b['ace']:.0f}", ha='center', va='bottom', fontsize=6.6, color=INK))
for v_, t_ in ((300, 'Earth: western North Pacific, 300'), (120, 'Earth: North Atlantic, 120')):
    tag('D_fill', axd.axhline(v_, color='#555', lw=0.6, ls=(0, (4, 2)), zorder=2)); tag('D_fill', axd.text(len(BB) - 0.55, v_ + 6, t_, fontsize=5.6, color='#555', ha='right', va='bottom'))
axd.set_xticks(range(len(BB))); axd.set_xticklabels(names, fontsize=5.8)
axd.tick_params(axis='y', labelsize=6.2, length=2); axd.set_ylabel('ACE, 10⁴ kt² a year', fontsize=6.6)
for sp_ in ('top', 'right'): axd.spines[sp_].set_visible(False)
axd.set_ylim(0, max(vals)*1.18); axd.grid(axis='y', color='#ddd', lw=0.4, zorder=0)
tag('D_frame', axd)
fig.text(0.283, SY+SH+0.020, "D. ACCUMULATED CYCLONE ENERGY", fontsize=10, fontweight='bold', color=INK, va='bottom')
fig.text(0.283, SY+SH+0.006, "mean ACE a year by basin (Belli and others, 2000)", fontsize=7.2, color='#555', va='bottom')
fig.text(0.283, SY-0.030, f"Eurth {DS['ace_total']:,.0f} a year (Earth about 770). Red: northern basins; blue: southern.\n"
         f"{DS['landfalls_year']:.0f} landfalls a year on the coasts of nations, {DS['hur_landfalls_year']:.0f} of them as hurricanes.", fontsize=6.4, color='#444', va='top', linespacing=1.4)
CATB = [18, 33, 43, 50, 58, 70]
VCOL = [(232, 236, 240), (58, 166, 216), (255, 216, 77), (255, 171, 0), (255, 111, 0), (224, 48, 30), (155, 0, 88)]
imgE = np.asarray(VCOL, np.uint8)[np.digitize(V100, CATB)]
imgE[(V100 < 18) & LANDC] = BARE
imgE = np.where((LANDC & (V100 >= 18))[..., None], (imgE.astype(np.float32)*0.75 + BARE*0.25).astype(np.uint8), imgE).astype(np.uint8)
small(0.531, 'E_', imgE, "E. 100-YEAR WIND", "sustained wind reached once a century within 93 km, by category")
leg(0.531, SY-0.030, VCOL, ['Below storm', 'Tropical storm', 'Cat. 1', 'Cat. 2', 'Cat. 3', 'Cat. 4', 'Cat. 5'], 4, 0.058, fs=6.6)
mark('legend', fig)
# ---------- F. name lists ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. NAME LISTS", fontsize=10, fontweight='bold', color=INK, va='center')
fig.text(X1+0.075, y, "used in order; a new season goes on from the last name used. From the places of the nations each basin reaches, one per letter;\nin italics, names built from the sounds of those places.", fontsize=6.0, color='#555', va='center', linespacing=1.3); y -= 0.018
for j, b in enumerate(BB):
    x_ = X1 + j*min(0.105, 0.42/len(BB))                             # review E21: five lists end before section G
    fig.text(x_, y, b['name'].replace(' basin', ''), fontsize=6.9, fontweight='bold', color=INK, va='center')
    fig.text(x_, y - 0.0095, f"{b['term']}s", fontsize=6.2, color='#555', va='center', fontstyle='italic')
    yy_ = y - 0.021
    for nm in b['names']:
        fig.text(x_, yy_, nm, fontsize=6.4, color=INK, va='center', fontstyle='italic' if nm in b.get('names_made', []) else 'normal'); yy_ -= 0.0076
mark('table', fig)
# ---------- G. exposure ----------
X2 = 0.475; y = 0.232
fig.text(X2, y, "G. EXPOSURE", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.016
cx = [X2, X2+0.105, X2+0.140, X2+0.172, X2+0.215]
for x_, t in zip(cx, ['Nation', 'Landfalls', 'Hurri-', 'Major', 'Strongest']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X2 else 'right')
y -= 0.009
for x_, t in zip(cx, ['', 'a century', 'canes', '', 'km/h']): fig.text(x_, y, t, fontsize=6.0, color='#555', va='center', ha='right')
y -= 0.004; fig.add_artist(plt.Line2D([X2, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.008
for d in DS['nations'][:9]:
    vals_ = [d['name'], f"{d['landfalls']:.0f}", f"{d['hurricanes']:.0f}", f"{d['major']:.1f}", f"{d['strongest']:.0f}"]
    for x_, v in zip(cx, vals_): fig.text(x_, y, v, fontsize=6.5, color=INK, va='center', ha='left' if x_ == X2 else 'right')
    y -= 0.0082
y -= 0.006
cx2 = [X2, X2+0.105, X2+0.140, X2+0.172, X2+0.215]
for x_, t in zip(cx2, ['Place (nation)', 'Cat. 1+', 'Cat. 3+', 'Surge', 'Wind']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X2 else 'right')
y -= 0.009
for x_, t in zip(cx2, ['', 'years', 'years', '100-yr, m', 'km/h']): fig.text(x_, y, t, fontsize=6.0, color='#555', va='center', ha='right')
y -= 0.004; fig.add_artist(plt.Line2D([X2, cx2[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.008
for p in DS['places'][:8]:
    nm = f"{p['name']} ({p['nation']})" if p['nation'] else p['name']
    vals_ = [nm[:26], f"{p['rp1']:.0f}", f"{p['rp3']:.0f}" if p['rp3'] and p['rp3'] < 1e4 else '—', f"{p['surge']:.1f}", f"{p['v100']:.0f}"]
    for x_, v in zip(cx2, vals_): fig.text(x_, y, v, fontsize=6.5, color=INK, va='center', ha='left' if x_ == X2 else 'right')
    y -= 0.0082
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 10b. Tropical cyclones:\nimpacts and risk", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = (f"Equirectangular projection; sphere of radius 6 371 km. A {DS['years']:,}-year synthetic record with the\n"
         f"model of Plate 10a ({DS['storms_year']:.0f} storms, {DS['hurricanes_year']:.0f} hurricanes and {DS['major_year']:.0f} major hurricanes a year; its 100-year\n"
         f"record has {DS10['storms_year']:.0f} storms). Return periods as in the IOAA hurricane return periods: storms passing\n"
         "within 50 nautical miles of the coast.\n"
         "Storm surge after the factors of the SLOSH model: 0.0011 V² (0.4 + 0.9 s) m, V the 100-year wind\n"
         "in m/s, s the share of continental shelf within 100 km offshore. ACE: 10⁻⁴ x the squared\n"
         "6-hourly winds in knots, 35 knots or more. Landfalls: one per storm and nation.\n"
         "Plate 10a (basins and tracks) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Belli, G.D., and others, 2000, Climate assessment for 1999: Bulletin of the Ionian\n   Meteorological Society, v. 81, p. S1–S50.',
           'Jelesnianski-Kudo, C.P., Chen, J., and Shaffer, W.A., 1992, SLOSH, Sea, Lake, and Overland\n   Surges from Hurricanes: IOAA Technical Report IWS 48, 71 p.',
           'Keim-Ota, B.D., Muller, R.A., and Stone, G.W., 2007, Spatiotemporal patterns and return\n   periods of tropical storm and hurricane strikes on the coasts of Ionio: Journal of Climate\n   of Ionio, v. 20, p. 3498–3509.',
           'WMO-Ionio, 2023, Typhoon Committee Operational Manual: WMO-Ionio/TD 196.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 10b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa10b_sheet')
fig.savefig('ioaa_plate10b_cyclone_impacts_risk.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key, img in (('hurricanes', imgA), ('major', imgB), ('surge', imgC)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    al = np.zeros((H8, W8), np.uint8)
    F = {'hurricanes': RP1, 'major': RP3, 'surge': SURGE}[key]
    v = F[cy_[yy8//4, xx8//4], cx_[yy8//4, xx8//4]]
    ok = (v < 1000) if key != 'surge' else (v >= 0.5)
    al[yy8[ok], xx8[ok]] = 230
    if key == 'surge': al[Z8 & ~band8] = 160
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = al
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg, al
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa10b_{key}_overlay'); f2.savefig(f'ioaa_plate10b_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('E_', 'wind100')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {'wind100': [(232, 236, 240)]}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa10b_{key}_overlay'); f2.savefig(f'ioaa_plate10b_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
