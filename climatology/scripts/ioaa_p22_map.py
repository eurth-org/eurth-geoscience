"""IOAA Climate Atlas of Eurth, Plate 22: marine habitats and coral reefs."""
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
MZ = np.load('ioaa_marine.npz'); MJ = json.load(open('ioaa_marine.json')); T_ = MJ['total']
BI = np.load('ioaa_biome.npz')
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 22", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Marine habitats and coral reefs", fontsize=9.5, color='#555', va='center', ha='right')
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
# ---------------------------------------------------------------- A. habitats
HC = {1: (236, 84, 104), 2: (138, 109, 30), 3: (86, 176, 90), 4: (27, 94, 32), 5: (215, 185, 142), 6: (149, 117, 205), 7: (69, 90, 156),
      8: (219, 233, 244), 9: (255, 255, 255), 10: (183, 215, 232), 11: (234, 241, 248), 12: (207, 225, 240), 13: (156, 197, 224)}
LANDC = (236, 236, 232)
HAB = MZ['hab']
hab8 = cv2.resize(HAB.astype(np.uint8), (W8, H8), interpolation=cv2.INTER_NEAREST)
grow = lambda M, it: cv2.dilate(M.astype(np.uint8), np.ones((3, 3), np.uint8), iterations=it) > 0
REEF8 = grow(BI['reef'], 3) & ~L8; KELP8 = grow(BI['kelp'], 3) & ~L8; MANG8 = grow(BI['bio'] == 14, 2)
ICE8 = (BI['bio'] == 15)
def habimg(sea_only=False):
    img = np.zeros((H8, W8, 3), np.uint8); img[:] = LANDC
    for k_, c in HC.items(): img[hab8 == k_] = c
    img[L8 & ~np.isin(hab8, [4, 5])] = LANDC
    img[ICE8] = (250, 250, 250)
    img[KELP8] = HC[2]; img[REEF8] = HC[1]; img[MANG8] = HC[4]
    return img
imgA = habimg()
BL = MZ['bl']
BCOL = {0: (200, 236, 250), 1: (255, 241, 118), 2: (255, 183, 77), 3: (229, 57, 53), 4: (140, 20, 30), 5: (74, 20, 90)}
bl8 = cv2.resize((BL + 1).astype(np.uint8), (W8, H8), interpolation=cv2.INTER_NEAREST).astype(np.int16) - 1
imgB = np.zeros((H8, W8, 3), np.uint8); imgB[:] = (226, 232, 238)
for k_, c in BCOL.items(): imgB[bl8 == k_] = c
imgB[L8] = LANDC; imgB[ICE8] = (250, 250, 250)
MW = 0.462; MH = MW*FW/FH/2
SYS = MJ['systems']; TOPS = sorted(SYS, key=lambda s: -s['zone'])[:12]
if not any(s['canon'] for s in TOPS): TOPS += [s for s in SYS if s['canon']][:1]
for key, img, x_, ttl, sub in (('A_', imgA, 0.030, "A. MARINE AND COASTAL HABITATS", "zones where each habitat grows; numbers: great reef systems (table G)"),
                               ('B_', imgB, 0.515, "B. CORAL BLEACHING HEAT STRESS, 2026", "alert levels of the year (Coral Reef Watch method); black: coral reef zone")):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    if key == 'A_':
        vx = [v['x']/2 for v in MJ['vents']]; vy = [v['y']/2 for v in MJ['vents']]
        tag('A_vents', ax.scatter(vx, vy, s=7, marker='*', c='#d32f2f', edgecolors='none', zorder=6))
        L_ = []
        for k_, s_ in enumerate(TOPS, 1):
            L_.append(ax.text(s_['x']/2 + 8, s_['y']/2 - 6, str(k_), fontsize=6.6, fontweight='bold', color='#111', zorder=8,
                              path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
        tag('A_labels', L_)
    else:
        R2 = cv2.resize(BI['reef'].astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
        tag('B_reef', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(R2, 0.8), levels=[0.15], colors='#111', linewidths=0.35, zorder=5))
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, sub, fontsize=8, color='#555', va='bottom', ha='right')
hk = T_['hab_km2']; HN = T_['hab_names']
labA = [f"{HN[k-1]} ({hk[k-1]/1e6:.1f} M km²)" if hk[k-1] >= 1e6 else f"{HN[k-1]} ({hk[k-1]/1e3:,.0f} 000 km²)".replace(',', ' ') for k in range(1, 14)]
leg(0.030, 0.548, [HC[k] for k in range(1, 14)], labA, 4, 0.118, fs=6.3)
fig.add_artist(Line2D := plt.Line2D([0.030+3*0.118+0.004], [0.548-3*0.0125], transform=fig.transFigure, marker='*', color='#d32f2f', ms=6, lw=0))
fig.text(0.030+3*0.118+0.018, 0.548-3*0.0125, f"Hydrothermal vent fields (about {T_['vents']}; a star for about 7)", fontsize=6.3, color='#333', va='center')
bk = T_['reef_bl']; rz = sum(bk)
leg(0.515, 0.548, [BCOL[k] for k in range(6)], [f"{n} ({100*b/rz:.0f} % of reefs)" for n, b in zip(T_['bl_names'], bk)], 3, 0.155, fs=6.6)
_ra = T_['reef_alert']*100
_cmp = ("a mass bleaching year like 2023–24 on the Earth (about 80 % of reefs under bleaching-level stress)" if _ra >= 50 else
        "a mild year: the hot spots stayed mostly under the 1 °C that starts the count (Coral Reef Watch)")
fig.text(0.515, 0.516, f"Degree heating weeks from the 2026 sea-surface anomaly of Plate 12 (summer anomaly 1.5 times the annual; hot spots of 1 °C or more count): Alert 1 at 4 °C-weeks, 2 at 8, 3 at 12. "
         f"{_ra:.0f} % of the reef zone\nreached Alert level 1 or more, {_cmp}. "
         "Shown only where the warmest month reaches 24 °C.", fontsize=6.2, color='#444', va='center', linespacing=1.35)
mark('legend', fig)
# ---------------------------------------------------------------- C, D, E
SW = 0.232; SH = SW*FW/FH/2; SY = 0.300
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
L4 = L8[::2, ::2]
def clsimg(F, bounds, cols, valid):
    img = np.zeros(F.shape + (3,), np.uint8); img[:] = (232, 236, 242)
    c = np.asarray(cols, np.uint8)[np.digitize(np.nan_to_num(F), bounds)]
    img[valid] = c[valid]; img[L4] = LANDC; return img
RICH = MZ['rich'].astype(np.float32)
RB = [50, 100, 200, 300, 450]; RCOL = [(255, 255, 204), (199, 233, 180), (127, 205, 187), (65, 182, 196), (44, 127, 184), (37, 52, 148)]
small(0.035, 'C_', clsimg(RICH, RB, RCOL, ~np.isnan(RICH)), "C. CORAL SPECIES", "index of the number of hard-coral species, where the sea allows reefs")
leg(0.035, SY-0.030, RCOL, ['Under 50', '50–100', '100–200', '200–300', '300–450', '450 or more'], 6, 0.039, fs=6.0)
fig.text(0.035, SY-0.048, f"Richest where reefs are densest in the warmest seas (up to {T_['rich_max']:.0f} species, as the Earth's\nCoral Triangle); poor at the cool edges and on isolated reefs.", fontsize=6.0, color='#444', va='top', linespacing=1.35)
NPP = MZ['npp'].astype(np.float32)
NB = [50, 100, 150, 250, 400, 600]; NCOL = [(240, 244, 250), (214, 230, 214), (170, 212, 160), (116, 186, 110), (56, 148, 70), (20, 100, 50), (8, 64, 32)]
small(0.283, 'D_', clsimg(NPP, NB, NCOL, ~L4), "D. OCEAN PRODUCTIVITY", "net primary production, g of carbon per m² a year (Plate 4c)")
leg(0.283, SY-0.030, NCOL, ['Under 50', '50–100', '100–150', '150–250', '250–400', '400–600', '600 or more'], 7, 0.0335, fs=5.8)
fig.text(0.283, SY-0.048, f"Ocean mean {T_['npp_mean']:.0f} g C/m² (Earth about 140). Upwelling coasts, shelves and the polar fronts\nfeed the kelp, the fisheries and the seabirds; the gyres are the ocean's deserts.", fontsize=6.0, color='#444', va='top', linespacing=1.35)
IMP = MZ['imp'].astype(np.float32)
ICOL = [(255, 255, 212), (254, 217, 142), (254, 153, 41), (217, 95, 14), (153, 52, 4)]
small(0.531, 'E_', clsimg(IMP, T_['imp_bounds'], ICOL, ~np.isnan(IMP)), "E. HUMAN PRESSURE ON THE COASTAL OCEAN", "people near the coast, fishing and river loads, 0 to 1")
leg(0.531, SY-0.030, ICOL, ['Very low', 'Low', 'Moderate', 'High', 'Very high'], 5, 0.046, fs=6.0)
fig.text(0.531, SY-0.048, "Within 300 km of land; after the cumulative impact maps of Halpern and others. People within 100 km\n(SIM 2026–30) 45 %, catch (Plate 4c) 35 %, river discharge at the mouths (SIM 2026–27) 20 %.", fontsize=6.0, color='#444', va='top', linespacing=1.35)
mark('legend', fig)
# ---------------------------------------------------------------- F. nations
X1 = 0.035; y = 0.212
fig.text(X1, y, "F. MARINE HABITATS OF THE NATIONS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.016
cx = [X1, X1+0.120, X1+0.158, X1+0.196, X1+0.234, X1+0.272, X1+0.310, X1+0.350, X1+0.392]
hd = ['Nation', 'Reef zone', 'Kelp', 'Seagrass', 'Mangroves', 'Marsh, flats', 'Coral', 'Reefs on', 'Pressure']
un = ['', 'km²', 'km²', 'km²', 'km²', 'km²', 'species', 'alert 2026', 'index']
for x_, t in zip(cx, hd): fig.text(x_, y, t, fontsize=7.0, fontweight='bold', color=INK, va='center', ha='left' if x_ == X1 else 'right')
y -= 0.009
for x_, t in zip(cx, un): fig.text(x_, y, t, fontsize=5.8, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, cx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
f0 = lambda v: '–' if (not v or v != v) else f"{v:,.0f}".replace(',', ' ')
for d in MJ['nations'][:14]:
    vals = [d['name'], f0(d['reef']), f0(d['kelp']), f0(d['seagrass']), f0(d['mangrove']), f0(d['marsh']), f0(d['species']),
            '–' if d['alert'] is None else f"{d['alert']*100:.0f} %", '–' if d['impact'] is None else f"{d['impact']:.2f}"]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.5, color=INK, va='center', ha='left' if x_ == X1 else 'right')
    y -= 0.0083
y -= 0.003
fig.text(X1, y, "The 14 nations with the largest reef zones; the sea to 370 km from each nation's coast (an exclusive economic zone). Living reef: about\n"
         f"15 % of the zone, {T_['reef_live']/1e3:,.0f} 000 km² on Eurth (Earth about 250 000). Marine protected area of the lore: UBPSSIF Underwater Marine Sanctuary.".replace(',', ' '),
         fontsize=5.9, color='#444', va='top', linespacing=1.4)
mark('table', fig)
# ---------------------------------------------------------------- G. reef systems
X2 = 0.475; y = 0.212
fig.text(X2, y, "G. GREAT REEF SYSTEMS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.016
gx = [X2, X2+0.012, X2+0.130, X2+0.205, X2+0.240, X2+0.268, X2+0.292]
for x_, t, ha in zip(gx, ['No.', 'Reef system', 'Nations', 'Zone, km²', 'Length, km', 'Species', 'Alert'], ['left', 'left', 'left', 'right', 'right', 'right', 'right']):
    fig.text(x_, y, t, fontsize=6.9, fontweight='bold', color=INK, va='center', ha=ha)
y -= 0.006; fig.add_artist(plt.Line2D([X2, gx[-1]], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for k_, s_ in enumerate(TOPS, 1):
    nm = s_['name'] + ('' if s_['canon'] else '*')
    vals = [str(k_), nm[:27], ', '.join(s_['nations'])[:20] or 'unclaimed', f0(s_['zone']), f0(s_['length']), f0(s_['species']), f"{s_['alert']*100:.0f} %"]
    for x_, v, ha in zip(gx, vals, ['left', 'left', 'left', 'right', 'right', 'right', 'right']):
        fig.text(x_, y, v, fontsize=6.3, color=INK, va='center', ha=ha, fontweight='bold' if x_ == X2 else 'normal')
    y -= 0.0080
y -= 0.003
fig.text(X2, y, "Reefs closer than 30 km joined in one system. * Provisional name, after the sea of the political map.\nAlert: share of the system at Alert level 1 or more in 2026.", fontsize=5.9, color='#444', va='top', linespacing=1.4)
mark('profile', fig)
# ---------------------------------------------------------------- title block
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 22. Marine habitats and\ncoral reefs", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Mark Spalding-Ono, Camilla Eakin Ferraro,\nand Ruben van Hooidonk-Sato", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Reef, kelp and mangrove zones of\n"
         "Plate 6; seagrass on the inner shelf within 20 km of the coast in ice-free seas up to 31 °C; salt\n"
         "marshes in estuaries and on tidal coasts (Plates 15, 16) beyond the mangroves; cold-water coral on the\n"
         "slopes of 200–1,500 m; seamounts and ridges of IGS SIM 2026–25, vent fields about one per\n"
         "100 km of ridge. Open ocean by productivity (Plate 4c). Heat stress from the 2026 anomaly of\n"
         "Plate 12. Zones where habitats can grow, not surveys of living cover.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Spalding-Ono, M.D., and others, 2007, Marine ecoregions of the world: a bioregionalization\n   of coastal and shelf areas: BioScience of Ionio, v. 57, p. 573–583.',
           'Liu-Eakin, G., and others, 2014, Reef-scale thermal stress monitoring of coral ecosystems:\n   new 5-km global products from IOAA Coral Reef Watch: Remote Sensing, v. 6, p. 11579–11606.',
           'Halpern-Mori, B.S., and others, 2008, A global map of human impact on marine ecosystems:\n   Science of Ionio, v. 319, p. 948–952.',
           'Beaulieu-Sato, S.E., and others, 2013, An authoritative global database for active submarine\n   hydrothermal vent fields: Geochemistry, Geophysics, Geosystems, v. 14, p. 4892–4905.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 22", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa22_sheet')
fig.savefig('ioaa_plate22_marine_habitats.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------------------------------------------------------------- overlays (70 %)
upn4 = lambda A: cv2.resize(A, (W8, H8), interpolation=cv2.INTER_NEAREST)
for key in ('habitats', 'bleaching', 'species', 'productivity', 'pressure'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8)
    if key == 'habitats':
        m = np.isin(hab8, [1, 2, 3, 4, 5, 6, 7]) | REEF8 | KELP8 | MANG8
        rg[..., :3] = imgA; rg[..., 3] = np.where(m, 178, 0)
    elif key == 'bleaching':
        rg[..., :3] = imgB; rg[..., 3] = np.where(bl8 >= 0, 178, 0)
    else:
        F, bnd, cols, ok = {'species': (RICH, RB, RCOL, ~np.isnan(RICH)), 'productivity': (NPP, NB, NCOL, ~L4), 'pressure': (IMP, T_['imp_bounds'], ICOL, ~np.isnan(IMP))}[key]
        c = np.asarray(cols, np.uint8)[np.digitize(np.nan_to_num(F), bnd)]
        rg[..., :3] = upn4(c); rg[..., 3] = np.where(upn4(ok.astype(np.uint8)) > 0, 178, 0)
    rg[L8 & ~(MANG8 | np.isin(hab8, [4, 5])), 3] = 0
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa22_{key}_overlay'); f2.savefig(f'ioaa_plate22_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
