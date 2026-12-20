"""IOAA Climate Atlas of Eurth, Plate 8a: snow."""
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
SN = np.load('ioaa_snow.npz'); DS = json.load(open('ioaa_snow.json'))['stats']
PJAN = SN['pjan'].astype(np.float32); PJUL = SN['pjul'].astype(np.float32); DAYS = SN['days'].astype(np.float32)
MAXD = SN['maxd'].astype(np.float32); PERM = SN['perm']; ELA = SN['ela'].astype(np.float32); GLAC = SN['glac']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 8a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Snow and ice, sheet 1 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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
LF = cv2.resize(L8.astype(np.uint8), (4000, 2000), interpolation=cv2.INTER_NEAREST) > 0
def up(A, interp=cv2.INTER_LINEAR):
    return cv2.resize(A.astype(np.float32), (W8, H8), interpolation=interp)
SEA = np.array([206, 220, 234], np.uint8); BARE = np.array([244, 241, 232], np.uint8); PERMC = np.array([255, 255, 255], np.uint8)
def paint(F, bounds, cols, land, perm):
    i = np.digitize(F, bounds)
    img = np.where(land[..., None], np.asarray(cols, np.uint8)[i], SEA); img[land & perm] = PERMC
    return img
PB = [0.05, 0.25, 0.5, 0.75, 0.9]
PCOL = [BARE, (214, 230, 242), (168, 204, 230), (112, 166, 212), (58, 116, 184), (24, 64, 140)]
P8perm = up(PERM.astype(np.float32)) > 0.5
imgA = paint(up(PJAN), PB, PCOL, L8, P8perm); imgB = paint(up(PJUL), PB, PCOL, L8, P8perm)
DB = [1, 10, 30, 60, 120, 180, 240]
DCOL = [BARE, (226, 238, 246), (196, 222, 240), (156, 198, 228), (110, 160, 210), (70, 118, 186), (44, 78, 156), (30, 40, 110)]
imgC = paint(DAYS, DB, DCOL, LF, PERM)
MB = [1, 5, 15, 30, 60, 100, 200]
MCOL = [BARE, (236, 232, 246), (210, 204, 234), (178, 168, 218), (144, 128, 198), (110, 88, 172), (78, 52, 140), (50, 24, 98)]
imgD = paint(MAXD, MB, MCOL, LF, PERM)
EB = [500, 1500, 2500, 3500, 4500, 5500]
ECOL = [(64, 104, 150), (104, 150, 176), (150, 188, 186), (198, 214, 180), (232, 214, 160), (222, 172, 120), (188, 124, 84)]
imgE = paint(np.nan_to_num(ELA, nan=9e3), EB, ECOL, LF, PERM)
imgE[GLAC] = (250, 252, 255)
def leg(x, y, cols, labs, ncol, dx, fs=7.4, extra=None):
    items = list(zip(cols, labs)) + ([extra] if extra else [])
    for k, (c, t) in enumerate(items):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
PERMI = ((255, 255, 255), 'Permanent snow and ice')
# ---------- A, B. probability of snow cover ----------
def permline(ax, key):
    Pm = ndi.gaussian_filter(cv2.resize(PERM.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA), 0.7)
    tag(key+'perm', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, Pm, levels=[0.5], colors='#6f8293', linewidths=0.45, zorder=4))
for key, img, x_, ttl in (('A_', imgA, 0.030, "A. SNOW COVER IN JANUARY"), ('B_', imgB, 0.515, "B. SNOW COVER IN JULY")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax); permline(ax, key)
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, "probability of snow on the ground (2.5 cm or more) on a day of the month", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, PCOL + [PERMI[0]], ['Under 5 %', '5–25 %', '25–50 %', '50–75 %', '75–90 %', '90 % or more', PERMI[1]], 4, 0.118)
fig.text(0.515, 0.548, f"Land with snow on more than half of the days: January {DS['jan_nh']:.1f} million km² in the north and {DS['jan_sh']:.1f} in the south;\n"
         f"July {DS['jul_nh']:.1f} million km² in the north and {DS['jul_sh']:.1f} in the south (Earth, northern hemisphere: about 47 in January, 2–3 in July).",
         fontsize=7.4, color='#444', va='top', linespacing=1.45)
mark('legend', fig)
# ---------- C, D, E. small maps ----------
SW = 0.232; SH = SW*FW/FH/2; SY = 0.322
def small(x_, key, img, ttl, sub):
    global PANEL
    PANEL = key
    ax = fig.add_axes([x_, SY, SW, SH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax); permline(ax, key)
    ax.set_xticks([(l+180)/360*W for l in range(-180, 181, 90)])
    ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.2)
    ax.set_yticks([(90-l)/180*H for l in range(-90, 91, 45)])
    ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.2)
    fig.text(x_, SY+SH+0.020, ttl, fontsize=10, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SY+SH+0.006, sub, fontsize=7.2, color='#555', va='bottom')
    return ax
small(0.035, 'C_', imgC, "C. DAYS WITH SNOW ON THE GROUND", "mean days per year with 2.5 cm (1 inch) or more")
leg(0.035, SY-0.030, DCOL, ['None', '1–10', '10–30', '30–60', '60–120', '120–180', '180–240', '240 or more'], 4, 0.058, fs=6.8, extra=PERMI)
small(0.283, 'D_', imgD, "D. MEAN MAXIMUM SNOW DEPTH", "deepest settled snow of the winter, cm")
leg(0.283, SY-0.030, MCOL, ['Under 1', '1–5', '5–15', '15–30', '30–60', '60–100', '100–200', '200 or more'], 4, 0.058, fs=6.8, extra=PERMI)
ax = small(0.531, 'E_', imgE, "E. PERMANENT SNOW LINE", "height of the climatic snow line (equilibrium line), m")
FEAT = json.load(open('map_features_2026.json'))
for r in DS['ranges']:
    if r['ice_km2'] < 5000: continue
    q = [f for f in FEAT['mountain labels'] if f['name'].replace('▲', '').strip() == r['name']][0]
    tag('E_labels', ax.text(q['x']/8, q['y']/8, f"{r['ela']/1000:.1f}", fontsize=5.2, color=INK, ha='center', va='center', zorder=6,
                            path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
leg(0.531, SY-0.030, ECOL, ['Under 500', '500–1,500', '1,500–2,500', '2,500–3,500', '3,500–4,500', '4,500–5,500', '5,500 or more'], 4, 0.058, fs=6.8,
    extra=((250, 252, 255), 'Mountains above it'))
mark('legend', fig)
# ---------- F. mountain ranges ----------
X1 = 0.045; y = 0.250
fig.text(X1, y, "F. SNOW LINE IN THE MOUNTAIN RANGES", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.175, X1+0.225, X1+0.280, X1+0.345, X1+0.415]
hdr = ['Range (summit)', 'Latitude', 'Summit, m', 'Snow line, m', 'Snow and ice, km²', 'Snow days at summit']
for x_, t in zip(cx, hdr):
    fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.006; fig.add_artist(plt.Line2D([X1, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.0075
for r in DS['ranges']:
    nm = r['name'] + (f" ({r['summit'].replace('Mt ', 'Mt. ').replace('Mt.. ', 'Mt. ')})" if r.get('summit') and r['summit'] != r['name'] else '')
    la = f"{abs(r['lat']):.0f}° {'N' if r['lat'] > 0 else 'S'}"
    ice = f"{r['ice_km2']:,.0f}" if r['ice_km2'] >= 100 else '–'
    dd = 'all year' if r['days_peak'] >= 364 else f"{r['days_peak']:.0f}"
    vals = [nm, la, f"{r['peak']:,.0f}", f"{r['ela']:,.0f}", ice, dd]
    for x_, v in zip(cx, vals):
        fig.text(x_, y, v, fontsize=6.6, color=INK, va='center', ha='left' if x_ == X1 else 'right')
    y -= 0.0080
mark('table', fig)
# ---------- G. nations ----------
X2 = 0.545; y = 0.250
fig.text(X2, y, "G. NATIONS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
fig.text(X2, y, "Most days with snow on the ground", fontsize=7.0, fontweight='bold', color=INK, va='center')
fig.text(X2+0.150, y, "days", fontsize=7.0, fontweight='bold', color=INK, va='center', ha='right')
fig.text(X2+0.200, y, "depth, cm", fontsize=7.0, fontweight='bold', color=INK, va='center', ha='right')
y -= 0.006; fig.add_artist(plt.Line2D([X2, X2+0.200], [y, y], transform=fig.transFigure, color=INK, lw=0.6)); y -= 0.0075
for k, d in enumerate(DS['nations_days']):
    fig.text(X2, y, f"{k+1:>2}  {d['name']}", fontsize=6.8, color=INK, va='center')
    fig.text(X2+0.150, y, f"{d['days']:.0f}", fontsize=6.8, color=INK, va='center', ha='right')
    fig.text(X2+0.200, y, f"{d['depth']:.0f}", fontsize=6.8, color=INK, va='center', ha='right')
    y -= 0.0095
y -= 0.004
fig.text(X2, y, "National means over the land (days per year; mean\nmaximum depth). For a bulletin, snow days and depth\nat a place are read from maps C and D; heights\nabove the snow line keep snow all year.", fontsize=6.4, color='#444', va='top', linespacing=1.4)
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 8a. Snow\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Degree-day snowpack model on a 5 km grid:\n"
         "monthly temperatures of Plate 1 brought down to the true relief (6.5 °C per km) and the precipitation\n"
         "of Plate 2; snow falls on the days below +1 °C and melts by 3 mm of water per degree-day above 0 °C;\n"
         "9 model years, colder or warmer and wetter or drier by the year-to-year spread of the place (Plate 7b).\n"
         "Snow on the ground: 6 mm of water or more, about 2.5 cm (1 inch) of settled snow. Snow line: the height\n"
         "where the yearly snowfall equals the melt (equilibrium line), smoothed over about 60 km. Mean on the\n"
         f"land: {DS['days_land']:.0f} days with snow per year; snow falls on {DS['snow_any_pct']:.0f} % of the land; permanent snow and ice\n"
         f"cover {DS['perm_Mkm2']:.1f} million km² ({DS['perm_pct']:.1f} %), mountains above the snow line {DS['glac_km2']/1e6:.2f} million km².\n"
         "Ice caps (EF, Plate 5a) count as permanent snow and ice. Plate 8b (ice) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Hock-Ito, R., 2003, Temperature index melt modelling in mountain areas: Ionian Journal of\n   Hydrology, v. 282, p. 104–115.',
           'Robinson-Sato, D.A., Dewey, K.F., and Heim, R.R., 1993, Global snow cover monitoring, an\n   update: Bulletin of the Ionian Meteorological Society, v. 74, p. 1689–1696.',
           'Ohmura-Bassi, A., Kasser, P., and Funk, M., 1992, Climate at the equilibrium line of\n   glaciers: Journal of Glaciology of Ionio, v. 38, p. 397–411.',
           'IOAA National Centers for Environmental Information, 2021, Ionian Climate\n   Normals 1991–2020: snowfall and snow depth normals.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 8a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa8a_sheet')
fig.savefig('ioaa_plate8a_snow.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
ALPHA_LAND = lambda land, perm: np.where(land, 178, 0)
for key, img, land in (('january', imgA, L8), ('july', imgB, L8), ('days', cv2.resize(imgC, (W8, H8), interpolation=cv2.INTER_NEAREST), L8),
                       ('depth', cv2.resize(imgD, (W8, H8), interpolation=cv2.INTER_NEAREST), L8), ('snowline', cv2.resize(imgE, (W8, H8), interpolation=cv2.INTER_NEAREST), L8)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = np.where(land, 178, 0)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa8a_{key}_overlay'); f2.savefig(f'ioaa_plate8a_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
