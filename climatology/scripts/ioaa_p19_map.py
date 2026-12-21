"""IOAA Climate Atlas of Eurth, Plate 19: dust and sandstorms."""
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
DU = np.load('ioaa_dust.npz'); DS = json.load(open('ioaa_dust.json'))['stats']
DAYS = DU['days']; AOD = DU['aod']; DEP = DU['dep']; STYPE = DU['stype']; PEAK = DU['peak']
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 19", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Atmosphere and air", fontsize=9.5, color='#555', va='center', ha='right')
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
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
MON = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
MON3 = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
def ramp(F, bounds, cols, base):
    o = np.asarray(cols, np.uint8)[np.digitize(F, bounds)]
    return o
L1 = cv2.resize(L8.astype(np.uint8), (2000, 1000), interpolation=cv2.INTER_NEAREST) > 0
# A: sandstorm days
DB = [1, 3, 5, 10, 20, 30, 45, 60, 80]
DCOL = [(238, 234, 224), (248, 236, 200), (246, 222, 160), (240, 200, 120), (230, 170, 90), (216, 136, 66), (196, 100, 50), (168, 66, 40), (130, 40, 36), (90, 24, 30)]
dimg = ramp(up(DAYS), DB, DCOL, None)
imgA = np.where(L8[..., None], dimg, SEAC).astype(np.uint8)
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(imgA, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
for d in DS['deserts'][:12]:
    tag('A_labels', ax.text(d['x'], d['y'], d['name'].upper(), fontsize=5.6, color='#4a2a10', fontweight='bold', ha='center', va='center', zorder=7,
                            path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
fig.text(0.030, 0.575+MH+0.012, "A. SANDSTORM DAYS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "days a year with visibility below 1 km in dust raised by the wind (within 60 km)", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, DCOL[1:], ['1–3', '3–5', '5–10', '10–20', '20–30', '30–45', '45–60', '60–80', '80 or more'], 9, 0.050)
fig.text(0.030, 0.530, f"Worst places about {DS['storm_max']:.0f} days a year (Earth: the Bodélé Depression and Sistan, 80–120). Storms need bare ground, dry soil and winds above about 10 m/s.", fontsize=6.4, color='#444', va='center')
# B: pathways
AB = [0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.25, 0.4]
ACOL = [(255, 255, 255), (252, 244, 220), (250, 230, 186), (246, 212, 150), (240, 190, 116), (226, 160, 86), (206, 126, 64), (176, 92, 50), (130, 60, 40)]
aimg = ramp(up(AOD), AB, ACOL, None).astype(np.float32)
base = np.where(L8[..., None], LANDC, SEAC).astype(np.float32)
wgt_ = np.clip(up(AOD)/0.01, 0, 1)[..., None]
imgB = (base*(1 - wgt_) + (aimg*0.35 + base*0.65*0 + aimg*0.65)*wgt_).astype(np.uint8)
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(imgB, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
frame(ax)
xs = np.arange(2000) + 0.5; ys = np.arange(1000) + 0.5
AJ = ndi.gaussian_filter(DU['aodj'], 3); AU = ndi.gaussian_filter(DU['aodu'], 3)
tag('B_jan', ax.contour(xs, ys, AJ, levels=[0.06], colors='#1f5fa8', linewidths=1.1, zorder=5))
tag('B_jul', ax.contour(xs, ys, AU, levels=[0.06], colors='#c03a1a', linewidths=1.1, zorder=5))
st_ = 40
for (AA, uu, vv, col, key) in ((AJ, DU['udj'], DU['vdj'], '#1f5fa8', 'B_jan'), (AU, DU['udu'], DU['vdu'], '#c03a1a', 'B_jul')):
    yy_, xx_ = np.mgrid[st_//2:1000:st_, st_//2:2000:st_]
    ok = AA[yy_, xx_] > 0.06
    U_ = uu[yy_, xx_][ok]; V_ = vv[yy_, xx_][ok]; sp = np.hypot(U_, V_) + 1e-6
    tag(key, ax.quiver(xx_[ok] + (3 if key == 'B_jul' else -3), yy_[ok], 26*U_/sp, -26*V_/sp, angles='xy', scale_units='xy', scale=1, color=col, width=0.0011, headwidth=3.5, headlength=3.5, headaxislength=3.2, zorder=6, alpha=0.9))
fig.text(0.515, 0.575+MH+0.012, "B. SEASONAL DUST PATHWAYS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "annual mean dust optical depth (550 nm); plumes and the wind of the dust layer, 2–4 km", fontsize=8, color='#555', va='bottom', ha='right')
leg(0.515, 0.548, ACOL[1:], ['0.01–0.02', '0.02–0.04', '0.04–0.07', '0.07–0.10', '0.10–0.15', '0.15–0.25', '0.25–0.40', '0.40 or more'], 8, 0.050)
for k_, (col, t_) in enumerate((('#1f5fa8', 'December–February plume (0.06) and transport'), ('#c03a1a', 'June–August plume (0.06) and transport'))):
    fig.add_artist(plt.Line2D([0.515 + k_*0.20, 0.529 + k_*0.20], [0.534, 0.534], transform=fig.transFigure, color=col, lw=1.2))
    fig.text(0.533 + k_*0.20, 0.534, t_, fontsize=7.2, color='#333', va='center')
fig.text(0.515+MW, 0.534, f"Planet mean {DS['daod']:.3f} (Earth about {DS['daod_earth']:.2f})", fontsize=6.6, color='#444', va='center', ha='right')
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
TCOL = {1: (214, 160, 60), 2: (176, 80, 50), 3: (196, 176, 140), 4: (222, 214, 168)}
imgC = np.where(L1[..., None], LANDC, SEAC).astype(np.uint8)
for k_, c_ in TCOL.items(): imgC[STYPE == k_] = c_
small(0.035, 'C_', imgC, "C. DUST SOURCES", "surface of the bare ground: IGS geology and topographic lows (Ginori, 2001)")
sk = DS['stype_km2']
leg(0.035, SY-0.030, [TCOL[1], TCOL[2]], [f"Sand sea ({sk['sand sea']/1e3:,.0f} thousand km²)", f"Basin, playa, old lake bed ({sk['basin']/1e6:.1f} M km²)"], 2, 0.118, fs=6.2)
leg(0.035, SY-0.043, [TCOL[3], TCOL[4]], [f"Stony and rocky desert ({sk['stony']/1e6:.1f} M km²)", f"Semi-arid soils, dry season ({sk['semi-arid']/1e6:.1f} M km²)"], 2, 0.118, fs=6.2)
MCOL = [(40, 80, 160), (60, 120, 190), (90, 170, 200), (110, 190, 150), (170, 200, 90), (230, 200, 60), (240, 160, 50), (226, 110, 50), (200, 70, 70), (160, 60, 120), (120, 60, 150), (70, 60, 160)]
pimg = np.asarray(MCOL, np.uint8)[PEAK]
pimg = np.where((L1 & (DAYS >= 3))[..., None], pimg, np.where(L1[..., None], LANDC, SEAC)).astype(np.uint8)
small(0.283, 'D_', pimg, "D. SANDSTORM SEASON", "month with the most sandstorm days (3 or more a year)")
leg(0.283, SY-0.030, MCOL, MON3, 6, 0.038, fs=6.2)
EB = [0.1, 0.3, 1, 3, 10, 30, 100]
ECOL = [(236, 242, 248), (214, 226, 236), (188, 208, 220), (226, 206, 160), (220, 176, 110), (200, 136, 70), (166, 96, 50), (120, 60, 40)]
eimg = np.asarray(ECOL, np.uint8)[np.digitize(DEP, EB)]
small(0.531, 'E_', eimg, "E. DUST DEPOSITION", "g/m² a year falling on land and sea (iron for the plankton)")
leg(0.531, SY-0.030, ECOL, ['Under 0.1', '0.1–0.3', '0.3–1', '1–3', '3–10', '10–30', '30–100', '100 or more'], 4, 0.058, fs=6.4)
fig.text(0.531, SY-0.058, f"{DS['dep_ocean_Tg']:,.0f} Tg a year fall in the sea ({DS['dep_ocean_pct']:.0f} % of the dust; Earth about 450 Tg, Giachelli and others, 2005).", fontsize=6.2, color='#444', va='top')
mark('legend', fig)
# ---------- F. deserts ----------
X1 = 0.045; y = 0.232
fig.text(X1, y, "F. THE DUST DESERTS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X1, X1+0.125, X1+0.165, X1+0.200, X1+0.235, X1+0.240]
for x_, t in zip(cx, ['Desert (nation)', 'Area', 'Dust', 'Storm days', '', 'Peak month']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ in (X1, cx[5]) else 'right')
y -= 0.009
for x_, t in zip(cx, ['', 'thousand km²', 'Tg a year', 'most', '', '']): fig.text(x_, y, t, fontsize=6.0, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X1, X1+0.300], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for d in DS['deserts'][:12]:
    nm = d['name'] + (f" ({d['nations'][0]})" if d['nations'] and d['nations'][0] not in d['name'] else '')
    ss = d['season']; sea = f"{MON3[MON.index(ss[0])]}–{MON3[MON.index(ss[-1])]}" if ss else ''
    vals = [nm[:30], f"{d['area_km2']/1e3:,.0f}", f"{d['emis_Tg']:,.0f}", f"{d['days_max']:.0f}", '', d['peak']]
    for x_, v in zip(cx, vals): fig.text(x_, y, v, fontsize=6.4, color=INK, va='center', ha='left' if x_ in (X1, cx[5]) else 'right')
    y -= 0.0083
fig.text(X1, y - 0.002, f"Planet: {DS['total_Tg']:,.0f} Tg of dust a year (Earth about {DS['earth_Tg']:,} Tg below 10 µm; Kok-Sato and others, 2021).", fontsize=6.0, color='#555', va='top')
mark('table', fig)
# ---------- G. places ----------
X2 = 0.375; y = 0.232
fig.text(X2, y, "G. DUSTIEST TOWNS", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.017
cx = [X2, X2+0.125, X2+0.165, X2+0.200, X2+0.205]
for x_, t in zip(cx, ['Town (nation)', 'Sandstorm', 'Dust haze', '', 'Peak']): fig.text(x_, y, t, fontsize=6.8, fontweight='bold', color=INK, va='center', ha='left' if x_ in (X2, cx[4]) else 'right')
y -= 0.009
for x_, t in zip(cx, ['', 'days', 'days', '', '']): fig.text(x_, y, t, fontsize=6.0, color='#555', va='center', ha='right')
y -= 0.005; fig.add_artist(plt.Line2D([X2, X2+0.235], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.009
for p in DS['places'][:12]:
    nm = f"{p['name']} ({p['nation']})" if p['nation'] else p['name']
    for x_, v in zip(cx, [nm, f"{p['storm']:.0f}", f"{p['haze']:.0f}", '', p['peak']]): fig.text(x_, y, v, fontsize=6.4, color=INK, va='center', ha='left' if x_ in (X2, cx[4]) else 'right')
    y -= 0.0083
fig.text(X2, y - 0.002, "Dust haze: days with dust optical depth above 0.5, raised here or carried from afar.", fontsize=6.0, color='#555', va='top')
mark('profile', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 19. Dust and sandstorms", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.028
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Bare ground from the aridity of Plate 7a;\n"
         "surface from the IGS geology (aeolian sand, alluvium) and topographic lows. Wind erosion above a\n"
         "threshold of 6.5 m/s at 10 m on dry ground, more on wet ground (Gillette-Mori, 1980), with the winds of\n"
         "Plate 3b and the haboobs of the storms of Plate 9b. Emission u²(u − ut) (Marticorena and\n"
         "Bergametti, 1995). Transport in two sizes by the winds of Plates 3b–3c, settling and washout by the\n"
         "rains of Plate 2b. Sandstorm day as defined by the WMO: visibility below 1 km.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Ginori, P., and others, 2001, Sources and distributions of dust aerosols simulated with the\n   GOCART model: Ionian Journal of Geophysical Research, v. 106, p. 20255–20273.',
           'Marticorena-Ito, B., and Bergametti, G., 1995, Modeling the atmospheric dust cycle, 1, design\n   of a soil-derived dust emission scheme: Ionian Journal of Geophysical Research, v. 100, p.\n   16415–16430.',
           "Kok-Sato, J.F., and others, 2021, Contribution of the world's main dust source regions to the\n   global cycle of desert dust: Atmospheric Chemistry and Physics of Ionio, v. 21, p.\n   8169–8193.",
           'Giachelli, T.D., and others, 2005, Global iron connections between desert dust,\n   ocean biogeochemistry, and climate: Science of Ionio, v. 308, p. 67–71.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 19", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa19_sheet')
fig.savefig('ioaa_plate19_dust.png', dpi=200, facecolor='white')
plt.close(fig)
import gc
for key in ('storms', 'aod'):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8)
    if key == 'storms':
        rg[..., :3] = dimg; rg[..., 3] = np.where(L8 & (up(DAYS) >= 1), 220, 0)
    else:
        rg[..., :3] = aimg.astype(np.uint8); rg[..., 3] = (np.clip(up(AOD)/0.02, 0, 1)*210).astype(np.uint8)
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa19_{key}_overlay'); f2.savefig(f'ioaa_plate19_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
# ---------- overlays of the small maps (fill only, background left clear) ----------
_BG = [np.asarray(v, np.float32).round().astype(np.uint8) for v in [globals().get(n) for n in ('SEA', 'SEAC', 'BARE', 'LANDC')]
       if isinstance(v, np.ndarray) and v.shape == (3,)] + [np.array(c, np.uint8) for c in ((226, 234, 243), (232, 228, 218))]
for pk, key in [('C_', 'sources'), ('D_', 'season'), ('E_', 'deposition')]:
    S = np.asarray(SMALLS[pk], np.uint8)
    if S.shape[:2] != (H8, W8): S = cv2.resize(S, (W8, H8), interpolation=cv2.INTER_NEAREST)
    bg = np.zeros((H8, W8), bool)
    for c in _BG: bg |= (S == c).all(2)
    for c in {'deposition': [(236, 242, 248)]}.get(key, ()): bg |= (np.abs(S.astype(np.int16) - np.array(c)) <= 2).all(2)   # lowest class, nothing to show
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = S; rg[..., 3] = np.where(bg, 0, 178); del S, bg
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest')); del rg
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa19_{key}_overlay'); f2.savefig(f'ioaa_plate19_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); gc.collect()
print('done')
