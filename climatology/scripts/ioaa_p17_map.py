"""IOAA Climate Atlas of Eurth, Plate 17: space weather and aurorae."""
import numpy as np, json, cv2
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, LinearSegmentedColormap
from matplotlib.patches import Rectangle
import matplotlib.patheffects as pe
from scipy import ndimage as ndi
from ioaa_layers import tag, mark, export
PANEL = ''
plt.rcParams['font.family'] = 'Fira Sans'
INK = '#1a1a1a'; NAVY = '#0a3566'
halo = [pe.withStroke(linewidth=1.6, foreground='white')]
SP = np.load('ioaa_space.npz'); DS = json.load(open('ioaa_space.json'))['stats']
MLAT = SP['mlat']; NIGHTS = SP['nights']; KPN = SP['kp']; GCLS = SP['gcls']; SCLS = SP['scls']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 17", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Space weather and aurorae", fontsize=9.5, color='#555', va='center', ha='right')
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
def ramp(F, bounds, cols, land, sea_fade=0.6):
    i = np.digitize(F, bounds); img = np.asarray(cols, np.uint8)[i]
    return np.where(land[..., None], img, (img.astype(np.float32)*(1 - sea_fade) + SEAC*sea_fade).astype(np.uint8)).astype(np.uint8)
AM = np.abs(MLAT)
KB = [2.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.01]
KCOL = [(30, 120, 80), (70, 170, 100), (150, 205, 110), (230, 220, 110), (245, 180, 80), (232, 120, 70), (200, 60, 70), (238, 234, 224)]
kpf = up(np.where(AM > 75, 0, KPN))
imgA = ramp(kpf, KB, KCOL, L8)
NB = [1, 5, 10, 25, 50, 100, 150]
NCOL = [(238, 234, 224), (214, 236, 214), (170, 220, 180), (110, 200, 160), (60, 170, 150), (30, 130, 130), (20, 90, 110), (30, 50, 90)]
imgB = ramp(up(NIGHTS), NB, NCOL, L8)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
XX = np.arange(W)+0.5; YY = np.arange(H)+0.5
pole = DS['pole']
def magstuff(ax, key, equator=True):
    tag(key+'mag', ax.contour(XX, YY, MLAT, levels=[-60, -30, 30, 60], colors='#6a3d8a', linewidths=0.35, linestyles=[(0, (2, 2))], alpha=0.7, zorder=4))
    if equator: tag(key+'mag', ax.contour(XX, YY, MLAT, levels=[0], colors='#6a3d8a', linewidths=0.8, zorder=4))
    for la_, lo_ in ((pole['lat'], pole['lon']), (-pole['lat'], pole['lon'] + 180 if pole['lon'] < 0 else pole['lon'] - 180)):
        tag(key+'mag', ax.plot((lo_ + 180)/360*W, (90 - la_)/180*H, marker='P', ms=6, color='#6a3d8a', mec='white', mew=0.6, zorder=7)[0])
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. HOW STRONG A STORM BRINGS THE AURORA OVERHEAD", "planetary K index (Kp) that moves the night-side auroral oval over the place"),
                               ('B_', imgB, 0.515, "B. AURORA NIGHTS", "nights a year with the aurora overhead: dark, clear sky and a strong enough storm")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax); magstuff(ax, key)
    if key == 'A_':
        for kp, col in ((2, '#0f5a3a'), (5, '#8a7a10'), (7, '#b04020'), (9, '#7a1030')):
            e = 66.5 - 2*kp
            tag('A_ovals', ax.contour(XX, YY, AM, levels=[e], colors=col, linewidths=0.9, zorder=5))
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, KCOL, ['Kp 2 or less (quiet)', 'Kp 3–4', 'Kp 5 (G1)', 'Kp 6 (G2)', 'Kp 7 (G3)', 'Kp 8 (G4)', 'Kp 9 (G5)', 'Never overhead'], 4, 0.118)
fig.text(0.030, 0.522, "Lines: night-side edge of the oval at Kp 2, 5, 7 and 9; purple: magnetic equator, magnetic latitudes 30° and 60°, geomagnetic poles (+).", fontsize=6.6, color='#444', va='center')
leg(0.515, 0.548, NCOL, ['Under 1', '1–5', '5–10', '10–25', '25–50', '50–100', '100–150', '150 or more'], 4, 0.118)
fig.text(0.515, 0.522, "In summer the sky never darkens poleward of about 55° (white nights): the aurora is there but cannot be seen.", fontsize=6.6, color='#444', va='center')
mark('legend', fig)
# ---------- C, D small maps; E polar view ----------
SW = 0.232; SH = SW*FW/FH/2; SY = 0.322
def small(x_, key, img, ttl, sub):
    global PANEL
    PANEL = key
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
GCOL = [(238, 234, 224), (236, 228, 190), (240, 200, 120), (226, 130, 70), (176, 50, 50)]
imgC = np.asarray(GCOL, np.uint8)[GCLS]; imgC[~LANDF] = SEAC.astype(np.uint8)
ax = small(0.035, 'C_', imgC, "C. POWER GRIDS", "risk of geomagnetically induced currents in great storms (G3–G5)")
magstuff(ax, 'C_', equator=False)
leg(0.035, SY-0.030, GCOL, ['Very low', 'Low', 'Moderate', 'High', 'Very high'], 3, 0.077, fs=6.6)
fig.text(0.035, SY-0.058, "Highest under the auroral electrojet, on resistive crystalline shields and near the sea.", fontsize=6.2, color='#444', va='top')
SCOLs = [(236, 240, 244), (210, 220, 236), (160, 180, 220), (100, 120, 196)]
imgD = np.asarray(SCOLs, np.uint8)[SCLS]
imgD = np.where(LANDF[..., None], (imgD.astype(np.float32)*0.8 + BARE*0.2).astype(np.uint8), imgD).astype(np.uint8)
ax = small(0.283, 'D_', imgD, "D. GPS AND RADIO", "ionospheric scintillation: equatorial anomaly, auroral zone and polar cap")
magstuff(ax, 'D_')
leg(0.283, SY-0.030, SCOLs, ['Low', 'Moderate', 'High', 'Very high'], 4, 0.058, fs=6.6)
fig.text(0.283, SY-0.058, "Equatorial crests: after sunset, most near solar maximum. Polar cap: radio blackouts in proton events (S scale).", fontsize=6.0, color='#444', va='top')
# E: northern auroral oval, polar stereographic, at 00 UT (midnight on the 0° meridian)
PANEL = 'E_'
NS = 900; RM = 2*6371*np.tan(np.radians((90 - 35)/2))
g = (np.arange(NS) + 0.5)/NS*2*RM - RM; GX, GY = np.meshgrid(g, -g)
GR = np.hypot(GX, GY); GLAT = 90 - 2*np.degrees(np.arctan(GR/(2*6371))); GLON = np.degrees(np.arctan2(GX, -GY))
mx = ((GLON + 180)/360*W - 0.5).astype(np.float32) % W; my = ((90 - GLAT)/180*H - 0.5).astype(np.float32)
SL = (cv2.remap(LANDF.astype(np.float32), mx, my, cv2.INTER_NEAREST) > 0.5) & (GR <= RM)
SM = cv2.remap(MLAT.astype(np.float32), mx, my, cv2.INTER_LINEAR)
psi = np.radians(GLON)                                               # angle from the midnight meridian (0 E at 00 UT)
off = 4*(1 - np.cos(psi))
imgE = np.where(SL[..., None], np.array([70, 74, 82], np.uint8), np.array([22, 28, 44], np.uint8)).astype(np.float32)
for kp, colr, a_ in ((3, (80, 230, 120), 0.85), (7, (230, 90, 90), 0.55)):
    eq = 66.5 - 2*kp + off; pw = 75 - 0.6*kp + 0.6*off
    band = (SM >= eq) & (SM <= pw)
    mid = (eq + pw)/2; wdt = (pw - eq)/2
    inten = np.clip(1 - np.abs(SM - mid)/np.maximum(wdt, 0.1), 0, 1)**0.7*band
    imgE = imgE*(1 - a_*inten[..., None]) + np.array(colr, np.float32)*a_*inten[..., None]
imgE[GR > RM] = 255
CW = 0.150; CHt = CW*FW/FH; CX = 0.585 - 0.02; CY = SY - 0.03
axE = fig.add_axes([0.556, SY - 0.062, CW, CHt]); axE.axis('off')
tag('E_fill', axE.imshow(imgE.astype(np.uint8), extent=(0, NS, 0, NS), origin='upper', interpolation='antialiased', zorder=1))
xx = np.arange(NS) + 0.5
tag('E_coast', axE.contour(xx, NS - xx, SL.astype(float), levels=[0.5], colors='#b8c0cc', linewidths=0.35, zorder=4))
th = np.linspace(0, 2*np.pi, 721)
for la_ in (40, 50, 60, 70, 80):
    r = 2*6371*np.tan(np.radians((90 - la_)/2))/RM*NS/2
    tag('E_grid', axE.plot(NS/2 + r*np.cos(th), NS/2 + r*np.sin(th), color='#8a94a6', lw=0.3, alpha=0.6, zorder=3)[0])
for lo_ in range(0, 360, 30):
    a = np.radians(lo_); tag('E_grid', axE.plot([NS/2, NS/2 + NS/2*np.sin(a)], [NS/2, NS/2 - NS/2*np.cos(a)], color='#8a94a6', lw=0.3, alpha=0.6, zorder=3)[0])
    L_ = lo_ if lo_ <= 180 else lo_ - 360
    tag('E_frame', axE.text(NS/2 + NS/2*1.07*np.sin(a), NS/2 - NS/2*1.07*np.cos(a), '180°' if lo_ == 180 else f"{abs(L_)}°{'E' if L_ > 0 else ('W' if L_ < 0 else '')}", fontsize=5.2, color='#333', ha='center', va='center'))
tag('E_frame', axE.plot(NS/2 + NS/2*np.cos(th), NS/2 + NS/2*np.sin(th), color=INK, lw=0.8, zorder=7)[0])
axE.set_xlim(-NS*0.09, NS*1.09); axE.set_ylim(-NS*0.09, NS*1.09)
fig.text(0.531, SY+SH+0.020, "E. NORTHERN AURORAL OVAL", fontsize=10, fontweight='bold', color=INK, va='bottom')
fig.text(0.531, SY+SH+0.006, "at 00 UT; green Kp 3, red Kp 7 (great storm); polar stereographic", fontsize=7.2, color='#555', va='bottom')
mark('legend', fig)
# ---------- F. NOAA scales ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. IOAA SPACE WEATHER SCALES (GEOMAGNETIC STORMS)", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
GS = [('G1', 'Minor', 'Kp 5', 'Weak grid swings; minor effects on satellites', '1,700 (900 days)', f"{66.5-10:.0f}°"),
      ('G2', 'Moderate', 'Kp 6', 'High-latitude grid alarms; HF radio fades', '600 (360 days)', f"{66.5-12:.0f}°"),
      ('G3', 'Strong', 'Kp 7', 'Voltage corrections; satellite drag; GPS errors', '200 (130 days)', f"{66.5-14:.0f}°"),
      ('G4', 'Severe', 'Kp 8', 'Widespread voltage problems; GPS degraded for hours', '100 (60 days)', f"{66.5-16:.0f}°"),
      ('G5', 'Extreme', 'Kp 9', 'Grid collapse and transformer damage possible; HF out', '4 (4 days)', f"{66.5-18:.0f}°")]
cx = [X1, X1+0.022, X1+0.065, X1+0.098, X1+0.330, X1+0.395]
for x_, t in zip(cx, ['', 'Level', 'Kp', 'Effects', 'Per 11-year cycle', 'Aurora to']): fig.text(x_, y, t, fontsize=6.9, fontweight='bold', color=INK, va='center', ha='left' if x_ in cx[:4] else 'right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for r_ in GS:
    for x_, v in zip(cx, r_): fig.text(x_, y, v, fontsize=6.5, color=INK, va='center', ha='left' if x_ in cx[:4] else 'right', fontweight='bold' if x_ == X1 else 'normal')
    y -= 0.0088
y -= 0.003
fig.text(X1, y, "'Aurora to': magnetic latitude of the night-side edge of the oval (overhead); low on the horizon about 7° further. The San is identical to the\n"
         "Sun: radio blackouts (R1–R5, solar flares) strike the day side; solar radiation storms (S1–S5, protons) the polar caps and spacecraft.",
         fontsize=6.1, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------- G. nations and places ----------
X2 = 0.045; y = 0.112
fig.text(X2, y, "Most aurora nights (nation, magnetic latitude)", fontsize=7.0, fontweight='bold', color=INK, va='center')
fig.text(X2+0.21, y, "Greatest grid risk (share at high risk)", fontsize=7.0, fontweight='bold', color=INK, va='center'); y -= 0.011
for k in range(8):
    a = DS['nations_aurora'][k]; g_ = DS['nations_gic'][k]
    fig.text(X2, y, f"{k+1:>2}  {a['name']} ({a['mlat']:.0f}°)", fontsize=6.5, color=INK, va='center'); fig.text(X2+0.175, y, f"{a['nights']:.0f}", fontsize=6.5, color=INK, va='center', ha='right')
    fig.text(X2+0.21, y, f"{k+1:>2}  {g_['name']}", fontsize=6.5, color=INK, va='center'); fig.text(X2+0.385, y, f"{g_['gic_high']:.0f} %", fontsize=6.5, color=INK, va='center', ha='right')
    y -= 0.0085
X3 = 0.49; y = 0.232
fig.text(X3, y, "G. AURORA TOWNS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.016
fig.text(X3, y, "Place (nation)", fontsize=6.9, fontweight='bold', color=INK, va='center'); fig.text(X3+0.165, y, "Nights", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X3+0.205, y, "Mag. lat.", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right'); fig.text(X3+0.240, y, "Kp", fontsize=6.9, fontweight='bold', color=INK, va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X3, X3+0.24], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['places'][:12]:
    nm = f"{d['name']} ({d['nation']})" if d['nation'] else d['name']
    fig.text(X3, y, nm[:30], fontsize=6.5, color=INK, va='center'); fig.text(X3+0.165, y, f"{d['nights']:.0f}", fontsize=6.5, color=INK, va='center', ha='right')
    fig.text(X3+0.205, y, f"{d['mlat']:.0f}°", fontsize=6.5, color=INK, va='center', ha='right'); fig.text(X3+0.240, y, f"{d['kp']:.0f}" if d['kp'] > 0.5 else 'any', fontsize=6.5, color=INK, va='center', ha='right')
    y -= 0.0088
fig.text(X3, y - 0.003, "Kp: the storm level that brings the aurora overhead.", fontsize=6.1, color='#444', va='top')
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 17. Space weather\nand aurorae", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection (maps A–D); sphere of radius 6 371 km. Main field: a centred dipole\n"
         f"tilted like the Earth's, geomagnetic north pole at {pole['lat']:.2f}° N {abs(pole['lon']):.2f}° W (IGRF-Ionio 2020); the crustal anomalies\n"
         "of the IGS magnetic map (SIM 2026-5) do not move the aurorae. Oval after Starkov-Ono (1994): night-side\n"
         "edge at 66.5 - 2 Kp degrees of magnetic latitude. Storm days from the IOAA G scale; aurora nights\n"
         "need two hours of dark (sun 12° below the horizon) and a clear sky (Plate 13). Grid risk: storms\n"
         "that bring the electrojet overhead x ground resistivity (geologic map, SIM 2026-8) x coast effect.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Starkov-Ono, G.V., 1994, Mathematical model of the auroral boundaries: Geomagnetism\n   and Aeronomy of Ionio, v. 34, p. 331–336.',
           'Novelli, P.T., Sotirelis, T., and Wing, S., 2009, Diffuse, monoenergetic, and broadband\n   aurora, the OVATION Prime model: Ionian Journal of Geophysical Research, v. 114, A09207.',
           'Botelli, D.H., and Pirjola-Mori, R.J., 1998, The complex-image method for calculating the\n   magnetic and electric fields produced at the surface of the Eurth by the auroral\n   electrojet: Geophysical Journal of the Ionian Astronomical Society, v. 132, p. 31–40.',
           'IOAA Space Weather Prediction Center, 2011, IOAA space weather scales: Ionio.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 17", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa17_sheet')
fig.savefig('ioaa_plate17_space_weather.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key in ('kp', 'nights', 'grid', 'gps'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    if key == 'kp': img = imgA; al = np.where(kpf < 9.01, 160, 0)
    elif key == 'nights': img = imgB; al = np.where(up(NIGHTS) >= 1, 170, 0)
    elif key == 'gps':                                   # ionospheric scintillation, land and sea (classes Moderate to Very high)
        S8 = cv2.resize(SCLS.astype(np.uint8), (W8, H8), interpolation=cv2.INTER_NEAREST)
        img = np.asarray(SCOLs, np.uint8)[S8]; al = np.where(S8 >= 1, 178, 0)
    else:
        img = cv2.resize(imgC, (W8, H8), interpolation=cv2.INTER_NEAREST); al = np.where(L8 & (cv2.resize(GCLS, (W8, H8), interpolation=cv2.INTER_NEAREST) >= 1), 178, 0)
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = al
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg, al
    if key == 'kp':
        for kp, col in ((2, '#0f5a3a'), (5, '#8a7a10'), (7, '#b04020'), (9, '#7a1030')):
            tag('ovals', a2.contour(XX, YY, AM, levels=[66.5 - 2*kp], colors=col, linewidths=2.2))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa17_{key}_overlay'); f2.savefig(f'ioaa_plate17_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
