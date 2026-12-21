"""IOAA Climate Atlas of Eurth, Plate 9b: hail, wind and lightning."""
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
SV = np.load('ioaa_severe.npz'); DS = json.load(open('ioaa_severe.json'))['stats']
FLASH = SV['flash']; HAIL = SV['hail']; WIND = SV['wind']; DER = SV['der']; CORR = SV['corr']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 9b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Severe thunderstorms, sheet 2 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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
FB = [0.5, 1, 2, 5, 10, 20, 40, 80]
FCOL = np.array([(236, 240, 246), (214, 222, 240), (184, 196, 232), (150, 164, 220), (118, 128, 206), (150, 100, 196), (196, 80, 170), (232, 80, 110), (250, 150, 60)], np.uint8)
fi = np.digitize(up(FLASH), FB); imgA = FCOL[fi]
imgA = np.where(L8[..., None], imgA, (imgA.astype(np.float32)*0.86 + np.array([232, 240, 247])*0.14).astype(np.uint8))
HB = [0.02, 0.1, 0.25, 0.5, 1, 2]
HCOL = [BARE, (226, 240, 222), (190, 222, 186), (140, 196, 140), (84, 162, 110), (36, 120, 90), (12, 72, 70)]
imgB = paint(up(HAIL), HB, HCOL, L8)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. LIGHTNING", "flashes per km² per year (cloud-to-ground and in-cloud)"),
                               ('B_', imgB, 0.515, "B. LARGE HAIL (5 CM AND MORE)", "days a year with large hail within 80 km of a point")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
    if key == 'A_':
        for k, h in enumerate(DS['hotspots'][:5]):
            tag('A_labels', ax.plot(h['x'], h['y'], marker='*', ms=5.5, color='#ffe14d', mec=INK, mew=0.4, zorder=7)[0])
            tag('A_labels', ax.text(h['x']+10, h['y']-6, f"{h['flash']:.0f}", fontsize=5.6, color=INK, zorder=7, fontweight='bold', path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
leg(0.030, 0.548, FCOL, ['Under 0.5', '0.5–1', '1–2', '2–5', '5–10', '10–20', '20–40', '40–80', '80 or more'], 5, 0.094)
fig.add_artist(plt.Line2D([0.030+4*0.094+0.007], [0.5355], transform=fig.transFigure, marker='*', ms=7, color='#ffe14d', mec=INK, mew=0.4, lw=0))
fig.text(0.030+4*0.094+0.018, 0.5355, "Hotspots, flashes per km²", fontsize=7.4, color='#333', va='center')
leg(0.515, 0.548, HCOL, ['Under 0.02', '0.02–0.1', '0.1–0.25', '0.25–0.5', '0.5–1', '1–2', '2 or more'], 4, 0.118)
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
WB = [0.1, 0.5, 1, 2, 4]
WCOL = [BARE, (240, 230, 214), (226, 204, 170), (204, 166, 120), (170, 120, 80), (120, 76, 50)]
imgC = np.where(LANDF[..., None], np.asarray(WCOL, np.uint8)[np.digitize(WIND, WB)], SEA).astype(np.uint8)
ax = small(0.035, 'C_', imgC, "C. DAMAGING WINDS AND DERECHOS", "days a year with gusts of 93 km/h or more within 80 km; derecho corridors")
Cm = ndi.gaussian_filter((CORR > 0).astype(np.float32), 1.5)
tag('C_corr', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, Cm, levels=[0.5], colors='#b0182a', linewidths=0.8, zorder=5))
for c in DS['corridors']:
    sp = np.hypot(c['u'], c['v']) + 1e-6; L_ = 70
    tag('C_arrows', ax.annotate('', xy=(c['x'] + c['u']/sp*L_, c['y'] - c['v']/sp*L_), xytext=(c['x'] - c['u']/sp*L_, c['y'] + c['v']/sp*L_),
                                arrowprops=dict(arrowstyle='-|>', color='#b0182a', lw=1.1, mutation_scale=7), zorder=6))
leg(0.035, SY-0.030, WCOL, ['Under 0.1', '0.1–0.5', '0.5–1', '1–2', '2–4', '4 or more'], 4, 0.058, fs=6.6)
fig.add_artist(plt.Line2D([0.035+2*0.058, 0.035+2*0.058+0.014], [SY-0.0425, SY-0.0425], transform=fig.transFigure, color='#b0182a', lw=1.0))
fig.text(0.035+2*0.058+0.018, SY-0.0425, 'Derecho corridor and track', fontsize=6.6, color='#333', va='center')
SB_ = [5e3, 1e4, 2e4, 4e4, 8e4]
SCOL = [(246, 246, 246), (232, 226, 236), (206, 192, 222), (172, 146, 204), (134, 92, 180), (92, 40, 140)]
for key, x_, ttl, k_ in (('D_', 0.283, "D. SEVERE STORM ENVIRONMENT, JANUARY", 'sspj'), ('E_', 0.531, "E. SEVERE STORM ENVIRONMENT, JULY", 'sspu')):
    F = SV[k_]
    img = np.asarray(SCOL, np.uint8)[np.digitize(F, SB_)]
    img = np.where(LANDF[..., None], img, (img.astype(np.float32)*0.8 + np.array(SEA)*0.2).astype(np.uint8)).astype(np.uint8)
    ax = small(x_, key, img, ttl, "CAPE × 0–6 km shear, m³/s³ (Cravero and Brooks-Kato, 2004)")
    tag(key+'iso', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(F, 2), levels=[2e4], colors='#3a1060', linewidths=0.6, zorder=5))
leg(0.283, SY-0.030, SCOL, ['Under 5,000', '5,000–10,000', '10,000–20,000', '20,000–40,000', '40,000–80,000', '80,000 or more'], 4, 0.058, fs=6.6)
fig.add_artist(plt.Line2D([0.531+0.058*2, 0.531+0.058*2+0.014], [SY-0.0425, SY-0.0425], transform=fig.transFigure, color='#3a1060', lw=0.8))
fig.text(0.531+0.058*2+0.018, SY-0.0425, '20,000: significant severe storms', fontsize=6.6, color='#333', va='center')
mark('legend', fig)
# ---------- F. nations ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. NATIONS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cols = (("Lightning, flashes per km² a year", DS['nations_flash'], lambda d: f"{d['flash']:.1f}"),
        ("Large hail, days a year", DS['nations_hail'], lambda d: f"{d['hail']:.2f}"),
        ("Damaging winds, days a year", DS['nations_wind'], lambda d: f"{d['wind']:.1f}"))
for j, (t, lst, f_) in enumerate(cols):
    x_ = X1 + j*0.16
    fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center')
    fig.add_artist(plt.Line2D([x_, x_+0.145], [y-0.006, y-0.006], transform=fig.transFigure, color=INK, lw=0.5))
    yy_ = y - 0.015
    for k, d in enumerate(lst[:12]):
        fig.text(x_, yy_, f"{k+1:>2}  {d['name']}", fontsize=6.6, color=INK, va='center')
        fig.text(x_+0.145, yy_, f_(d), fontsize=6.6, color=INK, va='center', ha='right'); yy_ -= 0.0090
y = yy_ - 0.006
fig.text(X1, y, "National means over the land. For a bulletin: the maps give how often each hazard strikes near a place; the season follows the tornado\n"
         "season of Plate 9a (peak of storms in the warm months, earlier and wetter near the sea).", fontsize=6.4, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------- G. derecho corridors and hotspots ----------
X2 = 0.545; y = 0.232
fig.text(X2, y, "G. DERECHO CORRIDORS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.016
for c in DS['corridors']:
    nats = ', '.join(c['nations']) if c['nations'] else f"unclaimed lands of {c['sub']}"
    fig.text(X2, y, c['name'], fontsize=6.9, fontweight='bold', color=INK, va='center'); y -= 0.0085
    fig.text(X2+0.006, y, f"{nats}; up to {c['per_year']:.1f} a year; {c['season'][0][:3]}–{c['season'][-1][:3]}, peak {c['peak']}; tracks toward the {c['toward']}",
             fontsize=6.0, color='#444', va='center'); y -= 0.0105
y -= 0.006
fig.text(X2, y, "LIGHTNING HOTSPOTS", fontsize=8.0, fontweight='bold', color=INK, va='center'); y -= 0.012
for h in DS['hotspots'][:5]:
    where = h['nation'] if h['nation'] else 'unclaimed land'
    fig.add_artist(plt.Line2D([X2+0.003], [y], transform=fig.transFigure, marker='*', ms=6, color='#ffe14d', mec=INK, mew=0.4, lw=0))
    fig.text(X2+0.010, y, f"{where}, {abs(h['lat']):.0f}° {'N' if h['lat'] > 0 else 'S'} {abs(h['lon']):.0f}° {'E' if h['lon'] > 0 else 'W'}", fontsize=6.6, color=INK, va='center')
    fig.text(X2+0.205, y, f"{h['flash']:.0f}", fontsize=6.6, color=INK, va='center', ha='right'); y -= 0.0088
y -= 0.004
fig.text(X2, y, f"Planet: {DS['flash_rate_s']:.0f} flashes a second, {DS['flash_mean']:.1f} per km² a year;\nland {DS['flash_land']:.1f}, sea {DS['flash_sea']:.1f}. Earth: about 45 a second, 2.8 per km²;\n"
         "greatest hotspot Lake Maracaibo, 233 per km².", fontsize=6.4, color='#444', va='top', linespacing=1.4)
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 9b. Hail, wind and lightning\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Monthly storm ingredients of Plate 9a on land\n"
         "and sea. Lightning: CAPE x rain rate (Romps-Ito and others, 2014), twenty times weaker over the sea, scaled\n"
         "to the Earth's 2.8 flashes per km² a year. Large hail: storms x CAPE x shear, melting where the freezing\n"
         "level is above 3,500-5,000 m; about 1.3 events per tornado. Damaging winds: storms x CAPE x high cloud\n"
         "base x shear; about 10 events per tornado. Derechos: summer CAPE of 2,000 J/kg under an upper flow\n"
         "of 15 m/s (Johns-Mori and Hirt-Ono, 1987), about 30 a year. Days: an event within 80 km of a point.\n"
         "Plate 9a (tornadoes) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Cristiani, H.J., and others, 2003, Global frequency and distribution of lightning as observed from\n   space by the Optical Transient Detector: Ionian Journal of Geophysical Research, v. 108, 4005.',
           'Romps-Ito, D.M., Seeley, J.T., Vollaro, D., and Molinari, J., 2014, Projected increase in\n   lightning strikes in Ionio due to global warming: Science of Ionio, v. 346, p. 851–854.',
           'Cravero, J.P., and Brooks-Kato, H.E., 2004, Baseline climatology of sounding derived\n   parameters associated with deep moist convection: Ionian Weather Digest, v. 28, p.\n   13–24.',
           'Johns-Mori, R.H., and Hirt-Ono, W.D., 1987, Derechos, widespread convectively induced\n   windstorms: Weather and Forecasting of Ionio, v. 2, p. 32–49.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 9b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa9b_sheet')
fig.savefig('ioaa_plate9b_hail_wind_lightning.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key in ('lightning', 'hail', 'wind'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    if key == 'lightning':
        img = imgA; al = np.where(up(FLASH) >= 0.5, 178, 0)
    elif key == 'hail':
        img = imgB; al = np.where(L8 & (up(HAIL) >= 0.02), 178, 0)
    else:
        img = paint(up(WIND), WB, WCOL, L8); al = np.where(L8 & (up(WIND) >= 0.1), 178, 0)
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = al
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg, al
    if key == 'wind':
        tag('corr', a2.contour(np.arange(W)+0.5, np.arange(H)+0.5, Cm, levels=[0.5], colors='#b0182a', linewidths=2.0))
        for c in DS['corridors']:
            sp = np.hypot(c['u'], c['v']) + 1e-6; L_ = 70
            tag('corr', a2.annotate('', xy=(c['x'] + c['u']/sp*L_, c['y'] - c['v']/sp*L_), xytext=(c['x'] - c['u']/sp*L_, c['y'] + c['v']/sp*L_),
                                    arrowprops=dict(arrowstyle='-|>', color='#b0182a', lw=3, mutation_scale=20)))
            tag('labels', a2.text(c['x'], c['y'] + 30, c['name'], fontsize=14, color='#b0182a', ha='center', va='top', fontweight='bold', fontstyle='italic',
                                  path_effects=[pe.withStroke(linewidth=4, foreground='white')]))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa9b_{key}_overlay'); f2.savefig(f'ioaa_plate9b_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('D_', 'environment_january'), ('E_', 'environment_july')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {'environment_january': [(246, 246, 246), (238, 242, 244)], 'environment_july': [(246, 246, 246), (238, 242, 244)]}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa9b_{key}_overlay'); f2.savefig(f'ioaa_plate9b_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
