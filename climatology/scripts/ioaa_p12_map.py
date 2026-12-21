"""IOAA Climate Atlas of Eurth, Plate 12: State of the Climate in 2026."""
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
SC = np.load('ioaa_soc.npz'); DS = json.load(open('ioaa_soc.json'))['stats']
TAN = SC['tanom']; PCT = SC['pct']; SSTA = SC['ssta']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 12", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "State of the Climate in 2026", fontsize=9.5, color='#555', va='center', ha='right')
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
SEAF = np.array([226, 234, 243], np.float32)
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
TB = [-3, -2, -1, -0.5, -0.2, 0.2, 0.5, 1, 2, 3]
TCOL = [(40, 60, 140), (70, 110, 180), (120, 160, 210), (170, 200, 230), (210, 226, 240), (245, 245, 240), (250, 220, 190), (244, 180, 140), (230, 120, 80), (200, 60, 50), (140, 20, 30)]
imgA = np.asarray(TCOL, np.uint8)[np.digitize(up(TAN), TB)]
PB = [50, 70, 85, 95, 105, 115, 130, 150]
PCOL = [(140, 80, 30), (180, 120, 60), (214, 170, 110), (236, 214, 170), (245, 245, 240), (190, 226, 190), (130, 196, 150), (70, 150, 120), (30, 100, 100)]
imgB = np.asarray(PCOL, np.uint8)[np.digitize(up(PCT), PB)]
imgB = np.where(L8[..., None], imgB, (imgB.astype(np.float32)*0.55 + SEAF*0.45).astype(np.uint8)).astype(np.uint8)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. TEMPERATURE IN 2026", "difference from the 1991–2020 normal, °C"),
                               ('B_', imgB, 0.515, "B. PRECIPITATION IN 2026", "per cent of the 1991–2020 normal")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    if key == 'A_':
        NATN = json.load(open('../nations_oil.json'))['names']; NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
        for k_, ev in enumerate(DS['events']):
            if ev['where'] not in NATN: continue
            ys, xs = np.nonzero(NAT == NATN.index(ev['where']) + 1)
            if len(ys) == 0: continue
            cy, cx = float(np.median(ys)), float(np.median(xs))
            mk = {'Heatwave': ('^', '#b01020'), 'Drought': ('s', '#8a5a20'), 'Floods': ('o', '#1a5a9a'), 'Cold spell': ('v', '#2a4a9a')}[ev['kind']]
            tag('A_events', ax.plot(cx, cy, marker=mk[0], ms=5.5, color=mk[1], mec='white', mew=0.6, zorder=7)[0])
            tag('A_events', ax.text(cx + 10, cy, str(k_ + 1), fontsize=5.6, color=INK, fontweight='bold', va='center', zorder=7, path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, TCOL, ['-3 or less', '-3 to -2', '-2 to -1', '-1 to -0.5', '-0.5 to -0.2', '-0.2 to 0.2', '0.2 to 0.5', '0.5 to 1', '1 to 2', '2 to 3', 'Over 3'], 6, 0.078)
fig.text(0.030, 0.522, "Numbered symbols: notable events of the year (section F): heat ▲, drought ■, floods ●, cold ▼.", fontsize=6.6, color='#444', va='center', family='DejaVu Sans')
leg(0.515, 0.548, PCOL, ['Under 50', '50–70', '70–85', '85–95', '95–105', '105–115', '115–130', '130–150', '150 or more'], 5, 0.094)
mark('legend', fig)
# ---------- C. global series ----------
SW = 0.232; SH = SW*FW/FH/2; SY = 0.322
YR = SC['years']; G = SC['gt_ref']
PANEL = 'C_'
axc = fig.add_axes([0.055, SY + 0.012, SW - 0.030, SH - 0.010])
cols = plt.cm.RdBu_r(np.clip((G + 1.0)/2.0, 0, 1))
tag('C_fill', axc.bar(YR, G, width=0.9, color=cols, zorder=3))
tag('C_fill', axc.plot(YR, np.convolve(G, np.ones(11)/11, 'same'), color=INK, lw=0.8, zorder=4)[0])
for ye in DS['erupt']:
    tag('C_fill', axc.annotate('', xy=(ye, -1.25), xytext=(ye, -1.45), arrowprops=dict(arrowstyle='-|>', color='#555', lw=0.5, mutation_scale=5), zorder=5))
axc.axhline(0, color='#555', lw=0.5); axc.set_xlim(1849, 2027); axc.set_ylim(-1.5, 1.0)
axc.tick_params(labelsize=6.2, length=2); axc.set_ylabel('°C from 1991–2020', fontsize=6.6)
for sp_ in ('top', 'right'): axc.spines[sp_].set_visible(False)
axc.grid(axis='y', color='#ddd', lw=0.4, zorder=0); tag('C_frame', axc)
fig.text(0.035, SY+SH+0.020, "C. GLOBAL TEMPERATURE, 1850–2026", fontsize=10, fontweight='bold', color=INK, va='bottom')
fig.text(0.035, SY+SH+0.006, "planetary mean, °C from 1991–2020; line: 11-year mean; arrows: great eruptions", fontsize=7.2, color='#555', va='bottom')
fig.text(0.035, SY-0.030, f"2026: {DS['g26']:+.2f} °C on 1991–2020 and {DS['g26_pre']:+.2f} °C on 1850–1900, the {['', 'warmest', 'second warmest', 'third warmest', 'fourth warmest', 'fifth warmest'][min(DS['rank'], 5)]} year\n"
         f"on record (warmest: {', '.join(str(y) for y in DS['warmest'][:5])}). CO₂ {DS['co2']:.0f} ppm. Land {DS['land']:+.2f} °C, sea {DS['ocean']:+.2f} °C.", fontsize=6.4, color='#444', va='top', linespacing=1.4)
# ---------- D. SST anomaly OND ----------
PANEL = 'D_'
SBk = [-2, -1.5, -1, -0.5, -0.2, 0.2, 0.5, 1, 1.5, 2]
imgD = np.asarray(TCOL, np.uint8)[np.digitize(np.nan_to_num(SSTA, nan=0), SBk)]
LANDF = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
imgD[LANDF] = (232, 228, 218)
SMALLS['D_'] = imgD
axd = fig.add_axes([0.283, SY, SW, SH])
imgDr = np.roll(imgD, W//2, axis=1); LR = np.roll(LANDF, W//2, axis=1)       # centred on 180 degrees
tag('D_fill', axd.imshow(imgDr, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
axd.set_xlim(0, W); axd.set_ylim(H, 0)
for lo_ in range(0, 361, 30): tag('D_grid', axd.axvline(lo_/360*W, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
for la_ in range(-90, 91, 30): tag('D_grid', axd.axhline((90-la_)/180*H, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
tag('D_coast', axd.contour(np.arange(W)+0.5, np.arange(H)+0.5, LR.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.35, zorder=4))
axd.set_xticks([l/360*W for l in range(0, 361, 90)]); axd.set_xticklabels(['0°', '90°E', '180°', '90°W', '0°'], fontsize=6.2)
axd.set_yticks([(90-l)/180*H for l in range(-90, 91, 45)]); axd.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.2)
axd.tick_params(length=3, width=0.5, color='#333', direction='out'); tag('D_frame', axd)
tag("D_box", axd.add_patch(Rectangle((170/360*W, (90 - 5)/180*H), 30/360*W, 10/180*H, fill=False, edgecolor=INK, lw=0.9, zorder=6)))
fig.text(0.283, SY+SH+0.020, "D. THE ORIENTAL OSCILLATION, LATE 2026", fontsize=10, fontweight='bold', color=INK, va='bottom')
fig.text(0.283, SY+SH+0.006, "sea surface anomaly October–December, °C; box: index region", fontsize=7.2, color='#555', va='bottom')
leg(0.283, SY-0.030, TCOL, ['-2 or less', '-2 to -1.5', '-1.5 to -1', '-1 to -0.5', '-0.5 to -0.2', '±0.2', '0.2 to 0.5', '0.5 to 1', '1 to 1.5', '1.5 to 2', 'Over 2'], 4, 0.058, fs=6.0)
# ---------- E. index series ----------
PANEL = 'E_'
axe = fig.add_axes([0.555, SY + 0.012, SW - 0.030, SH - 0.010])
OI = SC['oi']; tm = 1850 + np.arange(len(OI))/12
sel = tm >= 1996
oi_s = np.convolve(OI, np.ones(3)/3, 'same')[sel]; tt = tm[sel]
tag('E_fill', axe.fill_between(tt, 0, oi_s, where=oi_s > 0, color='#d0503a', lw=0, zorder=3))
tag('E_fill', axe.fill_between(tt, 0, oi_s, where=oi_s < 0, color='#3a78b5', lw=0, zorder=3))
for v_ in (0.5, -0.5): axe.axhline(v_, color='#777', lw=0.5, ls=(0, (3, 2)))
axe.axhline(0, color='#555', lw=0.5); axe.set_xlim(1996, 2027); axe.set_ylim(-1.8, 1.8)
axe.tick_params(labelsize=6.2, length=2); axe.set_ylabel('index, °C', fontsize=6.6)
for sp_ in ('top', 'right'): axe.spines[sp_].set_visible(False)
tag('E_frame', axe)
fig.text(0.531, SY+SH+0.020, "E. ORIENTAL OSCILLATION INDEX", fontsize=10, fontweight='bold', color=INK, va='bottom')
fig.text(0.531, SY+SH+0.006, "3-month mean sea-surface anomaly of the box, 1996–2026", fontsize=7.2, color='#555', va='bottom')
ph = {'warm event': 'a warm event (the Eurth "El Niño")', 'cold event': 'a cold event (the Eurth "La Niña")', 'neutral': 'neutral'}[DS['phase']]
fig.text(0.531, SY-0.030, f"Late 2026: index {DS['oi26_ond']:+.1f} °C, {ph}. The Oriental Ocean is narrower than the Pacific (93°\nagainst about 140° along the equator), so its oscillation is weaker than ENSO; events every 3–5 years.", fontsize=6.4, color='#444', va='top', linespacing=1.4)
mark('legend', fig)
# ---------- F. notable events ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. NOTABLE EVENTS OF 2026", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
for k_, ev in enumerate(DS['events']):
    fig.text(X1, y, f"{k_+1}", fontsize=6.8, fontweight='bold', color=INK, va='center')
    fig.text(X1 + 0.012, y, f"{ev['kind']}, {ev['where']}", fontsize=6.8, fontweight='bold', color=INK, va='center')
    fig.text(X1 + 0.110, y, f"{ev['when']}: {ev['text']}", fontsize=6.4, color='#333', va='center'); y -= 0.0095
y -= 0.003
fig.text(X1, y, "Model year: events drawn from the anomalies of the year (warmest and driest nations, wettest, coolest).", fontsize=6.0, color='#555', va='top')
mark('table', fig)
# ---------- G. tropical cyclones ----------
X2 = 0.360; y = 0.232
fig.text(X2, y, "G. TROPICAL CYCLONES OF 2026", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X2, X2+0.110, X2+0.140, X2+0.170, X2+0.200, X2+0.235]
for x_, t in zip(cx, ['Basin', 'Storms', 'Hurr.', 'Major', 'ACE', 'Normal ACE']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ == X2 else 'right')
y -= 0.005; fig.add_artist(plt.Line2D([X2, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for nm, c in DS['cyclones'].items():
    vals = [nm.replace(' basin', ''), f"{c['storms']}", f"{c['hurricanes']}", f"{c['major']}", f"{c['ace']:.0f}", f"{c['normal_ace']:.0f}"]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.5, color=INK, va='center', ha='left' if x_ == X2 else 'right')
    y -= 0.0088
y -= 0.004
fig.text(X2, y, "Strongest storms", fontsize=7.0, fontweight='bold', color=INK, va='center'); y -= 0.011
CAT = ['tropical storm', 'category 1', 'category 2', 'category 3', 'category 4', 'category 5']
for d in DS['storms'][:7]:
    lf = f"; landfall {d['landfall']}" if d['landfall'] else ''
    fig.text(X2, y, f"{d['term'].capitalize()} {d['name']}", fontsize=6.5, color=INK, va='center', fontweight='bold')
    fig.text(X2 + 0.085, y, f"{d['month']}, {CAT[d['cat']]}, {d['vmax_kmh']:.0f} km/h{lf}", fontsize=6.3, color='#333', va='center'); y -= 0.0086
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 12. State of the Climate\nin 2026", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. In the manner of the IOAA/IMS State of the\n"
         "Climate reports. A model year: the global series is a two-box energy-balance model (Held-Ono and others,\n"
         "2010) with an industrial history like the Earth's (greenhouse gases, aerosols, eruptions, the solar\n"
         "cycle); the maps add to the warming pattern the Oriental Oscillation and random weather (seed 2026).\n"
         "Tropical cyclones: one year of the model of Plates 10a–10b, named from the lists of Plate 10b (Greek\n"
         "letters when a list runs out). Normals 1991–2020 (Plates 1–2).")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Blundo, J., and Boieri, T., eds., 2024, State of the Climate in 2023: Bulletin of the Ionian\n   Meteorological Society, v. 105, no. 8, p. S1–S484.',
           'Held-Ono, I.M., and others, 2010, Probing the fast and slow components of global\n   warming by returning abruptly to preindustrial forcing: Journal of Climate of Ionio,\n   v. 23, p. 2418–2427.',
           'Bjerknes-Ito, J., 1969, Atmospheric teleconnections from the equatorial Oriental Ocean:\n   Monthly Weather Review of Ionio, v. 97, p. 163–172.',
           'WMO-Ionio, 2025, State of the Eurth Climate 2024: WMO-Ionio No. 1368.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 12", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa12_sheet')
fig.savefig('ioaa_plate12_state_of_climate_2026.png', dpi=200, facecolor='white')
plt.close(fig)
import gc
for key, img in (('temperature', imgA), ('precipitation', imgB)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = 150
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa12_{key}_overlay'); f2.savefig(f'ioaa_plate12_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('D_', 'oscillation')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa12_{key}_overlay'); f2.savefig(f'ioaa_plate12_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
