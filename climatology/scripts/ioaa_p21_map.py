"""IOAA Climate Atlas of Eurth, Plate 21: wind energy."""
import numpy as np, json, cv2, gc
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import matplotlib.patheffects as pe
from scipy import ndimage as ndi
from ioaa_layers import tag, mark, export
PANEL = ''
plt.rcParams['font.family'] = 'Fira Sans'
INK = '#1a1a1a'; NAVY = '#0a3566'
WP = np.load('ioaa_windpower.npz'); DS = json.load(open('ioaa_windpower.json'))['stats']
V100 = WP['v100'].astype(np.float32); PD = WP['pd']; CF = WP['cf'].astype(np.float32); SEAS = WP['seas'].astype(np.float32)
H, W = 1000, 2000                                                    # drawing frame (as the other plates)
H8, W8 = 4000, 8000
L8 = np.load('lv_new.npy') >= 1
L4 = L8[::2, ::2]
LAND = L8[::4, ::4]
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
upn = lambda A: cv2.resize(A.astype(np.uint8), (W8, H8), interpolation=cv2.INTER_NEAREST)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 21", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Wind energy", fontsize=9.5, color='#555', va='center', ha='right')
mark('header', fig)
def frame(ax):
    ax.set_xlim(0, W); ax.set_ylim(H, 0)
    for lon in range(-180, 181, 30): tag(PANEL+'grid', ax.axvline((lon+180)/360*W, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
    for la in range(-90, 91, 30): tag(PANEL+'grid', ax.axhline((90-la)/180*H, color='#4a5a68', lw=0.3, alpha=0.4, zorder=3))
    ax.set_xticks([(l+180)/360*W for l in range(-180, 181, 60)])
    ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 60)], fontsize=7.5, color='#333')
    ax.set_yticks([(90-l)/180*H for l in range(-90, 91, 30)])
    ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=7.5, color='#333')
    ax.tick_params(length=3, width=0.5, color='#333', direction='out')
    for s_ in ax.spines.values(): s_.set_linewidth(0.9)
    tag(PANEL+'coast', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.4, zorder=4))
    tag(PANEL+'frame', ax)
SEAC = np.array([226, 234, 243], np.float32)
def ramp(F, bounds, cols, land, sea_fade=0.0):
    img = np.asarray(cols, np.uint8)[np.digitize(F, bounds)]
    if sea_fade: img = np.where(land[..., None], img, (img.astype(np.float32)*(1 - sea_fade) + SEAC*sea_fade).astype(np.uint8)).astype(np.uint8)
    return img
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k_, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k_ % ncol)*dx; yy_ = y - (k_ // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
# ---------------------------------------------------------------- A, B
VB = [3, 4, 5, 6, 7, 8, 9, 10, 11]
VCOL = [(232, 236, 240), (190, 214, 232), (128, 186, 214), (88, 170, 160), (130, 196, 110), (222, 222, 96), (246, 184, 64), (234, 120, 48), (204, 56, 56), (128, 32, 96)]
imgA = ramp(up(V100), VB, VCOL, L8, 0.22)
PB = [100, 200, 300, 400, 500, 700, 1000, 1500, 2000]
PCOL = [(236, 238, 242), (200, 220, 236), (150, 196, 224), (104, 166, 206), (110, 190, 160), (190, 218, 110), (246, 210, 84), (242, 150, 60), (214, 76, 52), (120, 30, 80)]
imgB = ramp(up(PD), PB, PCOL, L8, 0.22)
MW = 0.462; MH = MW*FW/FH/2
ON = WP['on']
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. MEAN WIND SPEED AT 100 METRES", "annual mean at hub height; black outline: land open to wind farms"),
                               ('B_', imgB, 0.515, "B. WIND POWER DENSITY AT 100 METRES", "W per m² of rotor, from the frequency of the speeds (Weibull)")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    if key == 'A_':
        Os = cv2.resize(ndi.binary_opening(ON, iterations=2).astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
        tag('A_potential', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(Os, 1.2), levels=[0.5], colors='#111', linewidths=0.45, zorder=5))
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, VCOL, ['Under 3 m/s', '3–4', '4–5', '5–6', '6–7', '7–8', '8–9', '9–10', '10–11', '11 or more'], 5, 0.094)
leg(0.515, 0.548, PCOL, ['Under 100', '100–200', '200–300', '300–400', '400–500', '500–700', '700–1,000', '1,000–1,500', '1,500–2,000', '2,000 or more'], 5, 0.094)
fig.text(0.030, 0.522, f"Land {DS['v100_land']:.1f} m/s, sea {DS['v100_sea']:.1f} m/s on average; highest annual mean on land {DS['v100_max_land']:.1f} m/s. Earth: 6–7 on land, 8–10 over the "
         "westerly oceans, 11–13 in Patagonia (Global Wind Atlas).", fontsize=6.6, color='#444', va='center')
fig.text(0.515, 0.522, f"Land mean {DS['pd_land']:,.0f} W/m². Weibull shape k: {DS['k_land']:.1f} on land, {DS['k_sea']:.1f} at sea (steadier); the same mean speed gives more power where gusts "
         "and lulls alternate.", fontsize=6.6, color='#444', va='center')
mark('legend', fig)
# ---------------------------------------------------------------- C, D, E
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
CB = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
CCOL = [(230, 232, 236), (196, 208, 222), (150, 182, 210), (110, 170, 176), (140, 196, 116), (220, 220, 100), (246, 178, 66), (226, 106, 50), (150, 36, 70)]
imgC = ramp(CF, CB, CCOL, L4)
ax = small(0.035, 'C_', imgC, "C. CAPACITY FACTOR", "share of the rated output a turbine delivers in a year, after losses")
plt.rcParams['hatch.color'] = '#333'; plt.rcParams['hatch.linewidth'] = 0.3
CLS = WP['cls']; Cs = cv2.resize(((CLS == 2) & ON).astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
tag('C_iec', ax.contourf(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(Cs, 1.0), levels=[0.5, 2], colors='none', hatches=['////'], zorder=4))
leg(0.035, SY-0.030, CCOL, ['Under 15 %', '15–20', '20–25', '25–30', '30–35', '35–40', '40–45', '45–50', '50 % or more'], 5, 0.046, fs=6.4)
fig.text(0.035, SY-0.058, "Turbines: IEC class III on land below 7.5 m/s, II to 8.5, I above (hatched, where land is open to\nwind farms); a 15 MW machine at sea. Cut-in 3, cut-out 25 m/s; losses 15 %.", fontsize=6.0, color='#444', va='top', linespacing=1.35)
# D offshore
OFFOK = WP['offok']; FIX = WP['fix']; FLO = WP['flo']
DPC = {'land': (236, 233, 224), 'sea': (232, 238, 244), 'near': (196, 204, 212), 'flo': (96, 160, 214), 'fix': (16, 84, 140)}
Dm = np.zeros(L4.shape + (3,), np.uint8); Dm[:] = DPC['sea']; Dm[L4] = DPC['land']
near = ~L4 & (ndi.distance_transform_edt(~L4) <= 20)
Dm[near & ~FIX & ~FLO] = DPC['near']; Dm[FLO] = DPC['flo']; Dm[FIX] = DPC['fix']
small(0.283, 'D_', Dm, "D. OFFSHORE WIND", "within 200 km of the coast, by foundation (depths from IGS SIM 2026–25)")
leg(0.283, SY-0.030, [DPC['fix'], DPC['flo'], DPC['near']], ['Fixed bottom (to 60 m)', 'Floating (60–1,000 m)', 'Excluded: too deep, calm,\nsea ice, reef or reserve'], 3, 0.078, fs=6.2)
fig.text(0.283, SY-0.058, f"Fixed {DS['fix_km2']/1e6:.1f} million km², floating {DS['flo_km2']/1e6:.1f} million km². Mean capacity factor\nat sea {DS['cf_off']*100:.0f} %, on land {DS['cf_on']*100:.0f} %.",
         fontsize=6.0, color='#444', va='top', linespacing=1.35)
# E seasonality
EB = [1/3, 0.8, 1.25, 3]
ECOL = [(178, 24, 43), (239, 138, 98), (240, 240, 236), (103, 169, 207), (33, 102, 172)]
imgE = ramp(SEAS, EB, ECOL, L4)
imgE = np.where(L4[..., None], imgE, (imgE.astype(np.float32)*0.45 + SEAC*0.55).astype(np.uint8)).astype(np.uint8)
small(0.531, 'E_', imgE, "E. WINDIEST SEASON", "power of the January wind over the power of the July wind")
leg(0.531, SY-0.030, ECOL[::-1], ['January 3 times or more', 'January windier', 'Even', 'July windier', 'July 3 times or more'], 3, 0.078, fs=6.2)
fig.text(0.531, SY-0.058, f"Winter is the windy season almost everywhere outside the monsoons: {DS['share_jan']*100:.0f} % of the land\nhas a windier January, {DS['share_jul']*100:.0f} % a windier July. Wind and sun fill each other's gaps.",
         fontsize=6.0, color='#444', va='top', linespacing=1.35)
mark('legend', fig)
# ---------------------------------------------------------------- F. nations
X1 = 0.035; y = 0.232
fig.text(X1, y, "F. WIND POTENTIAL OF THE NATIONS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.128, X1+0.163, X1+0.198, X1+0.233, X1+0.268, X1+0.306, X1+0.338, X1+0.378, X1+0.418]
hd = ['Nation', 'Wind', 'Onshore', 'Fixed', 'Floating', 'Energy', 'Capacity', 'Turbine', 'Per person', 'Solar']
un = ['', 'm/s at 100 m', 'GW', 'GW', 'GW', 'TWh a year', 'factor', 'class', 'MWh a year', 'TWh (13)']
for x_, t in zip(cx, hd): fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.009
for x_, t in zip(cx, un): fig.text(x_, y, t, fontsize=5.8, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
f0 = lambda v: '–' if v is None else f"{v:,.0f}"
for d in DS['nations'][:14]:
    vals = [d['name'], f"{d['v100']:.1f}", f0(d['on_gw']), f0(d['fix_gw']), f0(d['flo_gw']), f0(d['twh']),
            '–' if d['cf_on'] is None else f"{d['cf_on']*100:.0f} %", d['iec'] or '–', f0(d['mwh_cap']), f0(d['solar_twh'])]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.5, color=INK, va='center', ha='left' if x_ == X1 else 'right')
    y -= 0.0083
fig.add_artist(plt.Line2D([X1, cx[-1]], [y+0.004, y+0.004], transform=fig.transFigure, color=INK, lw=0.4)); y -= 0.002
for x_, v in zip(cx, ['Eurth', f"{DS['v100_land']:.1f}", f"{DS['on_tw']*1e3:,.0f}", f"{DS['fix_tw']*1e3:,.0f}", f"{DS['flo_tw']*1e3:,.0f}", f"{DS['twh']:,.0f}",
                      f"{DS['cf_on']*100:.0f} %", '', '', f"{DS['solar_twh']:,.0f}"]):
    fig.text(x_, y, v, fontsize=6.5, color=INK, fontweight='bold', va='center', ha='left' if x_ == X1 else 'right')
y -= 0.010
fig.text(X1, y, "Technical potential, not plans: land open to wind farms by its cover (15 % of open land, 10 % of crops, 3 % of forest) at 5 MW per km², 10 % of the\n"
         "fixed and 5 % of the floating sea area at 4 MW per km². Sea cells go to the nearest nation's coast. The Earth had about 1,100 GW of wind power installed\n"
         "at the end of 2024 (GWEC). Solar: Plate 13. Supersedes the first estimate of Plate 3c (one turbine and one speed law everywhere).",
         fontsize=5.9, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------------------------------------------------------------- G. places
X2 = 0.475; y = 0.232
fig.text(X2, y, "G. WINDIEST AND CALMEST PLACES", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
for j, (t, lst) in enumerate((("Windiest", DS['places_windy']), ("Calmest", DS['places_calm']))):
    x_ = X2 + j*0.152
    fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center')
    fig.text(x_+0.108, y, "m/s", fontsize=6.2, color='#555', va='center', ha='right'); fig.text(x_+0.140, y, "season", fontsize=6.2, color='#555', va='center', ha='right')
    yy_ = y - 0.012
    for d in lst[:10]:
        nm = f"{d['name']} ({d['nation']})" if d['nation'] else d['name']
        fig.text(x_, yy_, nm[:27], fontsize=6.4, color=INK, va='center')
        fig.text(x_+0.108, yy_, f"{d['v100']:.1f}", fontsize=6.4, color=INK, va='center', ha='right')
        fig.text(x_+0.140, yy_, d['season'], fontsize=6.4, color=INK, va='center', ha='right'); yy_ -= 0.0085
fig.text(X2, y - 0.012 - 10*0.0085 - 0.004, "Mapped towns, wind at 100 m. Season: January or July when its wind carries a quarter more power, else even.",
         fontsize=5.9, color='#444', va='top')
mark('profile', fig)
# ---------------------------------------------------------------- title block
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 21. Wind energy\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Surface winds of Plate 3b raised to\n"
         "100 m by a power law, its exponent from the land cover of IGS SIM 2026–30 (0.11 at sea and on\n"
         "ice, 0.25 over forest); ridges speed the wind up and valleys slow it (exposure, as the Global\n"
         "Wind Atlas). Speeds follow a Weibull law, shape 1.5 to 3.2 by regime; air density from height.\n"
         "Capacity factor from the power curve of the turbine class each site needs. Exclusions: ice,\n"
         "towns, wetlands, protected areas and reefs (Plate 6), ground above 3,000 m, winter sea ice.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Davis-Ono, N.N., and others, 2023, The Global Wind Atlas: a high-resolution dataset of\n   climatologies and associated web-based application: Bulletin of the Ionian\n   Meteorological Society, v. 104, p. E1507–E1525.',
           'Justus-Mori, C.G., Hargraves, W.R., and Yalcin, A., 1976, Nationwide assessment of\n   potential output from wind-powered generators: Journal of Applied Meteorology of\n   Ionio, v. 15, p. 673–678.',
           'Musial-Lindqvist, W., and others, 2016, Offshore wind energy resource assessment:\n   Ionian Renewable Energy Laboratory Technical Report 6A20-66599, 88 p.',
           'Ionian Electrotechnical Commission, 2019, Wind energy generation systems, part 1:\n   design requirements (IEC 61400-1), 4th edition.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 21", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa21_sheet')
fig.savefig('ioaa_plate21_wind_energy.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------------------------------------------------------------- overlays (70 %)
for key in ('speed', 'power', 'capacity', 'offshore'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8)
    if key == 'speed': rg[..., :3] = ramp(up(V100), VB, VCOL, L8); rg[..., 3] = 178
    elif key == 'power': rg[..., :3] = ramp(up(PD), PB, PCOL, L8); rg[..., 3] = 178
    elif key == 'capacity': rg[..., :3] = ramp(up(CF), CB, CCOL, L8); rg[..., 3] = 178
    else:
        cls = upn(np.where(FIX, 2, np.where(FLO, 1, 0)))
        rg[cls == 1, :3] = DPC['flo']; rg[cls == 2, :3] = DPC['fix']; rg[..., 3] = np.where(cls > 0, 178, 0)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa21_{key}_overlay'); f2.savefig(f'ioaa_plate21_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
