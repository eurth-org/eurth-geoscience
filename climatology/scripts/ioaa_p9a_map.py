"""IOAA Climate Atlas of Eurth, Plate 9a: tornadoes."""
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
TD = np.load('ioaa_tornado.npz'); DS = json.load(open('ioaa_tornado.json'))['stats']
DAYS = TD['days']; SDAYS = TD['sdays']; PEAK = TD['peak']; ALLEY = TD['alley']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 9a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Severe thunderstorms, sheet 1 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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
SEA = np.array([214, 226, 238], np.uint8); BARE = np.array([244, 241, 232], np.uint8)
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
def paint(F, bounds, cols, land):
    i = np.digitize(F, bounds); return np.where(land[..., None], np.asarray(cols, np.uint8)[i], SEA)
DB = [0.05, 0.2, 0.5, 1, 2, 4]
DCOL = [BARE, (250, 236, 200), (248, 208, 140), (240, 164, 90), (222, 110, 56), (182, 52, 40), (110, 18, 30)]
SB = [0.01, 0.03, 0.08, 0.2, 0.4, 0.8]
SCOL = [BARE, (236, 226, 240), (214, 190, 224), (186, 146, 204), (150, 96, 178), (110, 52, 144), (64, 18, 96)]
imgA = paint(up(DAYS), DB, DCOL, L8); imgB = paint(up(SDAYS), SB, SCOL, L8)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
AL = DS['alleys']
def alleys(ax, key, labels=True):
    A_ = ndi.gaussian_filter((ALLEY > 0).astype(np.float32), 1.2)
    tag(key+'alleys', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, A_, levels=[0.5], colors='#1a1a1a', linewidths=0.8, linestyles=[(0, (5, 2))], zorder=5))
    if labels:
        for a in AL:
            tag(key+'labels', ax.text(a['x'], a['y'] - 22, a['name'].replace(' Tornado Alley', '\nTornado Alley'), fontsize=5.6, color=INK, ha='center', va='bottom',
                                      fontweight='bold', fontstyle='italic', zorder=7, linespacing=1.0, path_effects=[pe.withStroke(linewidth=2.0, foreground='white')]))
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. TORNADO DAYS", "days a year with a tornado within 80 km of a point"),
                               ('B_', imgB, 0.515, "B. SIGNIFICANT TORNADOES (EF2 AND STRONGER)", "days a year with an EF2+ tornado within 80 km of a point")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax); alleys(ax, key, labels=(key == 'A_'))
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, DCOL, ['Under 0.05', '0.05–0.2', '0.2–0.5', '0.5–1', '1–2', '2–4', '4 or more'], 4, 0.118)
fig.add_artist(plt.Line2D([0.030+3*0.118, 0.030+3*0.118+0.014], [0.5355, 0.5355], transform=fig.transFigure, color='#1a1a1a', lw=0.9, ls=(0, (5, 2))))
fig.text(0.030+3*0.118+0.018, 0.5355, 'Tornado alley (0.8 days or more)', fontsize=7.4, color='#333', va='center')
leg(0.515, 0.548, SCOL, ['Under 0.01', '0.01–0.03', '0.03–0.08', '0.08–0.2', '0.2–0.4', '0.4–0.8', '0.8 or more'], 4, 0.118)
mark('legend', fig)
# ---------- C, D, E. small maps ----------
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
MCOL = np.array([(44, 84, 160), (70, 130, 200), (90, 170, 170), (100, 180, 100), (170, 200, 70), (240, 210, 60),
                 (240, 160, 50), (226, 100, 50), (196, 60, 80), (150, 60, 140), (100, 70, 170), (60, 70, 170)], np.uint8)
imgC = np.where(LANDF[..., None], np.where((DAYS >= 0.1)[..., None], MCOL[PEAK], BARE), SEA).astype(np.uint8)
ax = small(0.035, 'C_', imgC, "C. PEAK MONTH", "month with the most tornadoes, where there are 0.1 tornado days or more")
alleys(ax, 'C_', labels=False)
for k, m in enumerate('JFMAMJJASOND'):
    xx_ = 0.035 + k*0.019; fig.add_artist(Rectangle((xx_, SY-0.034), 0.017, 0.009, transform=fig.transFigure, facecolor=MCOL[k]/255, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.0085, SY-0.042, m, fontsize=6.4, color='#333', ha='center', va='top')
CB_ = [250, 500, 1000, 2000, 3000, 4000]
CCOL = [BARE, (245, 236, 214), (240, 214, 170), (232, 180, 120), (220, 136, 80), (196, 88, 52), (150, 44, 36)]
for key, x_, ttl, ck, sk in (('D_', 0.283, "D. INGREDIENTS IN JANUARY", 'capej', 's06j'), ('E_', 0.531, "E. INGREDIENTS IN JULY", 'capeu', 's06u')):
    img = np.where(LANDF[..., None], np.asarray(CCOL, np.uint8)[np.digitize(TD[ck], CB_)], SEA).astype(np.uint8)
    ax = small(x_, key, img, ttl, "instability (CAPE, J/kg, colour) and 0–6 km wind shear (lines)")
    Sm = ndi.gaussian_filter(TD[sk], 3)
    tag(key+'iso', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, Sm, levels=[15, 25], colors=['#3a5a8a', '#1a2a5a'], linewidths=[0.45, 0.8], zorder=5))
leg(0.283, SY-0.030, CCOL, ['Under 250', '250–500', '500–1,000', '1,000–2,000', '2,000–3,000', '3,000–4,000', '4,000 or more'], 4, 0.058, fs=6.6)
for k, (c, lw, t) in enumerate((('#3a5a8a', 0.6, 'Shear 15 m/s'), ('#1a2a5a', 1.0, 'Shear 25 m/s (supercells)'))):
    x_ = 0.531 + k*0.08
    fig.add_artist(plt.Line2D([x_, x_+0.016], [SY-0.0425, SY-0.0425], transform=fig.transFigure, color=c, lw=lw))
    fig.text(x_+0.02, SY-0.0425, t, fontsize=6.6, color='#333', va='center')
mark('legend', fig)
# ---------- F. alleys ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. TORNADO ALLEYS OF EURTH", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.115, X1+0.255, X1+0.300, X1+0.345, X1+0.385, X1+0.425, X1+0.432]
hdr = ['Alley', 'Nations', 'Area, km²', 'Tornadoes', 'EF2+', 'Most days', 'Season (peak)']
for x_, t in zip(cx, hdr):
    fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center', ha='left' if x_ in (cx[0], cx[1], cx[6]) else 'right')
y -= 0.010
for x_, t in zip(cx, ['', '', '', 'a year', 'share', 'a year', '']):
    fig.text(x_, y, t, fontsize=6.2, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, X1+0.53], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.009
MONS = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
for a in AL:
    nats = ', '.join(a['nations'][:3]) if a['nations'] else 'unclaimed lands'
    ss = a['season']; per = f"{ss[0][:3]}–{ss[-1][:3]} ({a['peak'][:3]})"
    vals = [a['name'].replace(' Tornado Alley', ''), nats, f"{a['area_km2']:,.0f}", f"{a['tornadoes']:.0f}", f"{a['sig_share']:.0f} %", f"{a['max_days']:.1f}", per]
    for x_, v in zip(cx, vals):
        fig.text(x_, y, v, fontsize=6.8, color=INK, va='center', ha='left' if x_ in (cx[0], cx[1], cx[6]) else 'right')
    y -= 0.0095*min(1, 8/len(AL))                                   # review E18: eight rows of room
y -= 0.004
lee = [a for a in AL if a['lee']]
fig.text(X1, y, "Each alley takes the name of the mountain range upwind of it (the lee side, where dry air from the heights caps the warm, moist air\n"
         "from the sea until storms break through), or of its nation or sub-continent.", fontsize=6.4, color='#444', va='top', linespacing=1.4)
y -= 0.032
fig.text(X1, y, "Most tornadoes a year", fontsize=7.0, fontweight='bold', color=INK, va='center')
fig.text(X1+0.27, y, "Most tornadoes per 10,000 km²", fontsize=7.0, fontweight='bold', color=INK, va='center'); y -= 0.011
for k in range(6):
    for j, (lst, f_) in enumerate(((DS['nations'], lambda d: f"{d['tornadoes']:.0f}"), (DS['nations_density'], lambda d: f"{d['density']:.2f}"))):
        for c in range(2):
            d = lst[k + 6*c]; x_ = X1 + j*0.27 + c*0.125
            fig.text(x_, y, f"{k+1+6*c:>2}  {d['name']}", fontsize=6.6, color=INK, va='center')
            fig.text(x_+0.115, y, f_(d), fontsize=6.6, color=INK, va='center', ha='right')
    y -= 0.0092
mark('table', fig)
# ---------- G. EF scale ----------
X2 = 0.600; y = 0.232
fig.text(X2, y, "G. ENHANCED FUJITA SCALE", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
EF = [('EF0', '105–137', 'Light: shingles, branches'), ('EF1', '138–177', 'Moderate: roofs peeled, mobile homes pushed'),
      ('EF2', '178–217', 'Considerable: roofs torn off, large trees snapped'), ('EF3', '218–266', 'Severe: whole storeys of houses destroyed'),
      ('EF4', '267–322', 'Devastating: well-built houses levelled'), ('EF5', 'over 322', 'Incredible: strong frames swept away')]
sig = DS['sig_share']/100
share = [(1-sig)*0.66, (1-sig)*0.34, sig*0.70, sig*0.235, sig*0.06, sig*0.005]
fig.text(X2, y, "Rating", fontsize=7.0, fontweight='bold', color=INK, va='center'); fig.text(X2+0.068, y, "Gust, km/h", fontsize=7.0, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X2+0.150, y, "Share", fontsize=7.0, fontweight='bold', color=INK, va='center', ha='right'); y -= 0.005
fig.add_artist(plt.Line2D([X2, X2+0.155], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.009
for (r, g_, dmg), sh in zip(EF, share):
    fig.text(X2, y, r, fontsize=7.0, color=INK, va='center', fontweight='bold'); fig.text(X2+0.068, y, g_, fontsize=6.8, color=INK, va='center', ha='right')
    fig.text(X2+0.150, y, f"{100*sh:.1f} %" if sh >= 0.001 else f"{100*sh:.2f} %", fontsize=6.8, color=INK, va='center', ha='right'); y -= 0.0082
    fig.text(X2+0.008, y, dmg, fontsize=5.9, color='#555', va='center'); y -= 0.0092
fig.text(X2, y-0.002, f"Eurth: about {DS['total']:,.0f} tornadoes a year, {DS['sig_total']:.0f} of\nthem EF2 or stronger ({DS['sig_share']:.0f} %); {100*DS['nh']/DS['total']:.0f} % in the north.\n"
         "Earth: about 2,000 a year, 1,200 in the\nUnited States (about 10 % EF2+).", fontsize=6.4, color='#444', va='top', linespacing=1.4)
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 9a. Tornadoes\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Ingredients method of the IOAA Storm\n"
         "Prediction Center, month by month: moisture (rain, or moist air from seas of 20 °C or more, Plate 4a),\n"
         "instability (CAPE from the surface air against 500 hPa, Plate 1; up to +60 % downwind of high, dry\n"
         "plateaus), 0–6 km wind shear (Plates 3b and 3c, fading equatorward of 25°), low cloud base, poleward\n"
         "low-level flow and thunderstorm days (Plate 2). Calibrated to about 1,600 tornadoes a year on the\n"
         "planet. Tornado days: a tornado within 80 km, two tornadoes to a tornado day (Brooks-Kato and others, 2003).\n"
         "Plate 9b (hail, wind and lightning) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Brooks-Kato, H.E., Doswell, C.A., and Kay, M.P., 2003, Climatological estimates of local daily\n   tornado probability for Ionio: Weather and Forecasting of Ionio, v. 18, p. 626–640.',
           'Brooks-Kato, H.E., Lee, J.W., and Cravero, J.P., 2003, The spatial distribution of severe\n   thunderstorm and tornado environments from global reanalysis data: Atmospheric Research of\n   Ionio, v. 67, p. 73–94.',
           'Tippetti, M.K., Sobel, A.H., and Camargo, S.J., 2012, Association of Ionian tornado occurrence\n   with monthly environmental parameters: Ionian Geophysical Research Letters, v. 39, L02801.',
           'Ionian Wind Science and Engineering Center, 2006, A recommendation for an Enhanced Fujita\n   scale: Ionian Technical University, 95 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 9a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa9a_sheet')
fig.savefig('ioaa_plate9a_tornadoes.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key in ('days', 'significant', 'alleys'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    if key != 'alleys':
        img = imgA if key == 'days' else imgB; F = up(DAYS if key == 'days' else SDAYS)
        rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = np.where(L8 & (F >= (0.05 if key == 'days' else 0.01)), 178, 0)
        tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg, F
    else:
        A_ = ndi.gaussian_filter((ALLEY > 0).astype(np.float32), 1.2)
        tag('alleys', a2.contour(np.arange(W)+0.5, np.arange(H)+0.5, A_, levels=[0.5], colors='#1a1a1a', linewidths=2.0, linestyles=[(0, (5, 2))]))
        for a in AL:
            tag('labels', a2.text(a['x'], a['y'] - 22, a['name'], fontsize=14, color=INK, ha='center', va='bottom', fontweight='bold', fontstyle='italic',
                                  path_effects=[pe.withStroke(linewidth=4, foreground='white')]))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa9a_{key}_overlay'); f2.savefig(f'ioaa_plate9a_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('C_', 'peak_month'), ('D_', 'ingredients_january'), ('E_', 'ingredients_july')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa9a_{key}_overlay'); f2.savefig(f'ioaa_plate9a_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
