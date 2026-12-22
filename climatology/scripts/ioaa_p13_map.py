"""IOAA Climate Atlas of Eurth, Plate 13: solar radiation and sunshine hours."""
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
SO = np.load('ioaa_solar.npz'); DS = json.load(open('ioaa_solar.json'))['stats']
import os
WBY = json.load(open('ioaa_windpower.json'))['stats']['by_nation'] if os.path.exists('ioaa_windpower.json') else {}   # wind: Plate 21
for d_ in DS['nations']: d_['wind_twh'] = WBY.get(d_['name'], {}).get('wind_twh', d_['wind_twh'])
GHI = SO['ghi']; SUN = SO['sun']; PVO = SO['pvout']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 13", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Solar radiation and sunshine", fontsize=9.5, color='#555', va='center', ha='right')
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
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
def ramp(F, bounds, cols, land, sea_fade=0.68):
    i = np.digitize(F, bounds); img = np.asarray(cols, np.uint8)[i]
    seac = np.array([226, 234, 243], np.float32)
    return np.where(land[..., None], img, (img.astype(np.float32)*(1 - sea_fade) + seac*sea_fade).astype(np.uint8)).astype(np.uint8)
GB = [800, 1000, 1200, 1400, 1600, 1800, 2000, 2200, 2400]
GCOL = [(48, 62, 120), (64, 96, 160), (86, 140, 190), (120, 182, 196), (170, 210, 170), (226, 226, 140), (246, 200, 90), (240, 150, 60), (222, 96, 48), (170, 40, 40)]
imgA = ramp(up(GHI), GB, GCOL, L8)
SB = [1000, 1500, 2000, 2500, 3000, 3500]
SCOL = [(70, 80, 110), (110, 120, 150), (160, 170, 180), (214, 210, 170), (244, 220, 120), (250, 180, 60), (236, 120, 40)]
imgB = ramp(up(SUN), SB, SCOL, L8)
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. GLOBAL HORIZONTAL IRRADIATION", "kWh per m² a year on a horizontal surface"),
                               ('B_', imgB, 0.515, "B. SUNSHINE HOURS", "hours of bright sunshine a year")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, GCOL, ['Under 800', '800–1,000', '1,000–1,200', '1,200–1,400', '1,400–1,600', '1,600–1,800', '1,800–2,000', '2,000–2,200', '2,200–2,400', '2,400 or more'], 5, 0.094)
leg(0.515, 0.548, SCOL, ['Under 1,000', '1,000–1,500', '1,500–2,000', '2,000–2,500', '2,500–3,000', '3,000–3,500', '3,500 or more'], 4, 0.118)
fig.text(0.030, 0.522, f"Land mean {DS['ghi_land']:,.0f} kWh/m², from {DS['ghi_min']:,.0f} to {DS['ghi_max']:,.0f}. Earth: about 2,600 in the sunniest deserts, 1,000 in London (Global Solar Atlas).", fontsize=6.6, color='#444', va='center')
fig.text(0.515, 0.522, f"Land mean {DS['sun_land']:,.0f} hours, from {DS['sun_min']:,.0f} to {DS['sun_max']:,.0f}. Earth: about 4,000 at Yuma (Arizona), 1,500 in London.", fontsize=6.6, color='#444', va='center')
mark('legend', fig)
# ---------- C, D, E ----------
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
PB = [800, 1000, 1200, 1400, 1600, 1800, 2000]
PCOL = [(60, 80, 140), (90, 130, 180), (140, 180, 190), (196, 214, 160), (240, 220, 120), (246, 178, 70), (226, 110, 50), (170, 44, 40)]
imgC = np.asarray(PCOL, np.uint8)[np.digitize(PVO, PB)]; imgC[~LANDF] = (226, 234, 243)
ax = small(0.035, 'C_', imgC, "C. PHOTOVOLTAIC OUTPUT", "kWh per kWp a year, panels at the best tilt (PVOUT)")
plt.rcParams['hatch.color'] = '#5a4a3a'; plt.rcParams['hatch.linewidth'] = 0.35
Su = cv2.resize(SO['suit'].astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
tag('C_suit', ax.contourf(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(Su.astype(np.float32), 1.0), levels=[0.5, 2], colors='none', hatches=['////'], zorder=4))
leg(0.035, SY-0.030, PCOL, ['Under 800', '800–1,000', '1,000–1,200', '1,200–1,400', '1,400–1,600', '1,600–1,800', '1,800–2,000', '2,000 or more'], 4, 0.058, fs=6.6)
fig.text(0.035, SY-0.058, "Hatched: open land suited to solar farms (deserts, grasslands, savannas, scrub, below 3,000 m).", fontsize=6.2, color='#444', va='top')
DB = [1, 2, 3, 4, 5, 6, 7]
DCOL = [(30, 30, 60), (60, 70, 130), (90, 120, 180), (130, 180, 200), (190, 220, 170), (240, 222, 120), (246, 170, 70), (214, 90, 48)]
for key, x_, ttl, k_ in (('D_', 0.283, "D. DAILY IRRADIATION, JUNE", 'ghid_jun'), ('E_', 0.531, "E. DAILY IRRADIATION, DECEMBER", 'ghid_dec')):
    img = np.asarray(DCOL, np.uint8)[np.digitize(SO[k_], DB)]
    img = np.where(LANDF[..., None], img, (img.astype(np.float32)*0.45 + np.array([226, 234, 243])*0.55).astype(np.uint8)).astype(np.uint8)
    small(x_, key, img, ttl, "kWh per m² a day on a horizontal surface")
leg(0.283, SY-0.030, DCOL, ['Under 1', '1–2', '2–3', '3–4', '4–5', '5–6', '6–7', '7 or more'], 4, 0.058, fs=6.6)
fig.text(0.531, SY-0.030, "Polar night: no sun in the dark season (black). Long summer days at high latitudes\ngive as much daily light in June (north) or December (south) as the tropics.", fontsize=6.4, color='#444', va='top', linespacing=1.4)
mark('legend', fig)
# ---------- F. nations ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. SOLAR POTENTIAL OF THE NATIONS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.120, X1+0.165, X1+0.210, X1+0.255, X1+0.300]
for x_, t in zip(cx, ['Nation', 'Irradiation', 'Sunshine', 'PVOUT', 'Potential', 'Wind']): fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.009
for x_, t in zip(cx, ['', 'kWh/m²', 'hours', 'kWh/kWp', 'TWh a year', 'TWh (21)']): fig.text(x_, y, t, fontsize=6.2, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['nations'][:12]:
    vals = [d['name'], f"{d['ghi']:,.0f}", f"{d['sun']:,.0f}", f"{d['pvout']:,.0f}", f"{d['twh']:,.0f}", f"{d['wind_twh']:,.0f}" if d['wind_twh'] else '–']
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.6, color=INK, va='center', ha='left' if x_ == X1 else 'right')
    y -= 0.0088
y -= 0.004
fig.text(X1, y, f"Potential: 1 % of the suited land at 50 MWp per km² ({DS['gwp']/1e3:,.1f} TWp on the planet, {DS['twh']:,.0f} TWh a year). Wind: Plate 21\n"
         "(land open to wind farms at 5 MW per km² and the sea to 200 km). Phase 1 energy sheets of the Ionian Geological Survey give the fossil and geothermal resources.",
         fontsize=6.2, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------- G. places ----------
X2 = 0.420; y = 0.232
fig.text(X2, y, "G. SUNNIEST AND DULLEST PLACES", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
MON = 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split()
for j, (t, lst) in enumerate((("Sunniest", DS['places_sun']), ("Dullest", DS['places_dull']))):
    x_ = X2 + j*0.170
    fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center')
    fig.text(x_+0.115, y, "hours", fontsize=6.4, color='#555', va='center', ha='right'); fig.text(x_+0.155, y, "best month", fontsize=6.4, color='#555', va='center', ha='right')
    yy_ = y - 0.012
    for d in lst[:10]:
        nm = f"{d['name']} ({d['nation']})" if d['nation'] else d['name']
        fig.text(x_, yy_, nm[:24], fontsize=6.5, color=INK, va='center')
        fig.text(x_+0.115, yy_, f"{d['sun']:,.0f}", fontsize=6.5, color=INK, va='center', ha='right')
        fig.text(x_+0.155, yy_, MON[d['best']], fontsize=6.5, color=INK, va='center', ha='right'); yy_ -= 0.0088
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 13. Solar radiation and\nsunshine hours", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Sunlight at the top of the atmosphere by\n"
         "month (FAO-56; solar constant 1,361 W/m², the orbit of the energy-balance model). Relative\n"
         "sunshine from the monthly rain and temperature (Plates 1-2): heavy warm showers leave sunny\n"
         "spells, frontal skies poleward of 30° are dull. Irradiation by Angström and Prescott, 0.25 + 0.50\n"
         "of the relative sunshine, plus 3.5 % per km of height. PVOUT: best tilt, performance ratio 0.83,\n"
         "less 0.35 % per degree of cell heat above 25 °C. Normals 1991–2020.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Allegri, R.G., Pereira-Ono, L.S., Raes, D., and Smith, M., 1998, Crop\n   evapotranspiration: FAO-Ionio Irrigation and Drainage Paper 56, 300 p.',
           'Prescott-Ono, J.A., 1940, Evaporation from a water surface in relation to solar\n   radiation: Transactions of the Ionian Society of Natural Sciences, v. 64, p.\n   114–118.',
           'Solargis-Ionio and Ionian Development Bank, 2019, Eurth Solar Atlas 2.0:\n   technical report, 39 p.',
           'Sengupta-Mori, M., and others, 2018, The National Solar Radiation Data Base (NSRDB):\n   Renewable and Sustainable Energy Reviews of Ionio, v. 89, p. 51–60.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 13", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa13_sheet')
fig.savefig('ioaa_plate13_solar.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
import gc
for key in ('irradiation', 'sunshine', 'pvout'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    if key == 'irradiation': img = imgA
    elif key == 'sunshine': img = imgB
    else: img = cv2.resize(imgC, (W8, H8), interpolation=cv2.INTER_NEAREST)
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = np.where(L8, 178, 0)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa13_{key}_overlay'); f2.savefig(f'ioaa_plate13_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
