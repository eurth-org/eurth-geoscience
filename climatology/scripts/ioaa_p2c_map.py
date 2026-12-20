"""IOAA Climate Atlas of Eurth, Plate 2c: groundwater recharge (1991-2020 normals)."""
import numpy as np, os, json, cv2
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
RD = np.load('ioaa_recharge.npz'); RJ = json.load(open('ioaa_recharge.json')); RST = RJ['stats']
REC, RUN = RD['rec'].astype(np.float32), RD['run'].astype(np.float32); PA = REC
def _o(f): return f if os.path.exists(f) else '../' + f
import os
H, W = PA.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_R = np.array([0, 2, 5, 20, 50, 100, 200, 300, 500, 3000])
CM_R = ListedColormap(['#fff5eb', '#fee6ce', '#fdd0a2', '#c6dbef', '#9ecae1', '#6baed6', '#3182bd', '#08519c', '#08306b'])
NM_R = BoundaryNorm(LEV_R, CM_R.N)
LEV_T = [0, 500, 2000, 5000, 10000, 1e9]
TN = ['< 500 years', '500–2000 years', '2000–5000 years', '5000–10 000 years', '> 10 000 years (fossil)']
TC = ['#1a9850', '#91cf60', '#fee08b', '#fc8d59', '#b2182b']
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 2c", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Precipitation, sheet 3 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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










lat = 90 - (np.arange(H)+0.5)*180/H
def ll(la, lo): return f"{abs(la):.0f}°{'N' if la > 0 else 'S'}, {abs(lo):.0f}°{'W' if lo < 0 else 'E'}"
SYS = cv2.resize(np.load(_o('hydro_sys.npy')).astype(np.int32), (W, H), interpolation=cv2.INTER_NEAREST)
SY = RJ['systems']; TOP = SY[:12]
seaimg = np.zeros((H, W, 4), np.float32); seaimg[~LAND] = (0.93, 0.95, 0.97, 1)
# ---------- A. recharge ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(np.where(LAND, REC, np.nan), extent=(0, W, H, 0), cmap=CM_R, norm=NM_R, interpolation='nearest', zorder=1))
tag('A_sea', ax.imshow(seaimg, extent=(0, W, H, 0), interpolation='nearest', zorder=1.5))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. MEAN ANNUAL GROUNDWATER RECHARGE", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "water reaching the aquifers each year (mm, equal to litres per square metre)", fontsize=8, color='#555', va='bottom', ha='right')
# ---------- B. aquifer systems ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
rg = np.zeros((H, W, 4), np.float32); rg[LAND] = (0.89, 0.87, 0.83, 1); rg[~LAND] = (0.93, 0.95, 0.97, 1)
for s_ in SY:
    m = SYS == s_['id']
    if s_['renewal_yr'] is None: continue
    k = int(np.digitize(s_['renewal_yr'], LEV_T[1:-1]))
    rg[m, :3] = np.array([int(TC[k][i:i+2], 16) for i in (1, 3, 5)])/255.0
tag('B_fill', ax.imshow(rg, extent=(0, W, H, 0), interpolation='nearest', zorder=1))
tag('B_sys', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, (SYS > 0).astype(float), levels=[0.5], colors='#333', linewidths=0.4, zorder=3))
frame(ax)
def sysnum(ax, fs=6.0):
    out = []
    for k, s_ in enumerate(TOP, 1):
        m = SYS == s_['id']; ii, jj = np.nonzero(m)
        if len(ii) == 0: continue
        out.append(ax.text(np.median(jj), np.median(ii), str(k), fontsize=fs, fontweight='bold', color='white', ha='center', va='center', zorder=9,
                           bbox=dict(boxstyle='circle,pad=0.18', fc='#08306b', ec='white', lw=0.6)))
    return out
tag('B_num', sysnum(ax))
fig.text(0.515, 0.575+MH+0.012, "B. RENEWAL OF THE AQUIFER SYSTEMS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "major aquifer systems of SIM 2026–16 by renewal time (stored groundwater / recharge); numbers: Table D", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.030, 0.535, 0.36, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_R, cmap=CM_R), cax=cax, orientation='horizontal', ticks=LEV_R[:-1], spacing='uniform')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Groundwater recharge (mm per year)", transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
lx, ly = 0.515, 0.548
for k, (t, c) in enumerate(zip(TN, TC)):
    xx_ = lx + (k % 3)*0.15; yy_ = ly - (k // 3)*0.014
    fig.add_artist(Rectangle((xx_, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=c, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.02, yy_, t, fontsize=8, color='#333', va='center')
mark('legend', fig)
# ---------- C. water balance by latitude ----------
fig.text(0.045, 0.455, "C. WATER BALANCE OF THE LAND BY LATITUDE", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Zonal means over land (mm per year)", fontsize=8, color='#555')
PR = fig.add_axes([0.045, 0.15, 0.27, 0.28])
Z = RJ['zonal']; zl_ = np.array(Z['lat']); nn = lambda a: np.array([np.nan if v is None else v for v in a], float)
PR.plot(nn(Z['P']), zl_, color='#084081', lw=1.8, label='precipitation')
PR.plot(nn(Z['AET']), zl_, color='#41ab5d', lw=1.4, label='actual evapotranspiration')
PR.plot(nn(Z['RUN']), zl_, color='#8c6bb1', lw=1.2, label='runoff')
PR.plot(nn(Z['REC']), zl_, color='#e6550d', lw=1.8, label='groundwater recharge')
PR.set_ylim(-60, 90); PR.set_xlim(0, 2200); PR.set_yticks(range(-60, 91, 30))
PR.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-60, 91, 30)], fontsize=8)
PR.tick_params(labelsize=8); PR.grid(color='#ddd', lw=0.5); PR.set_xlabel("mm per year", fontsize=8.5)
PR.legend(fontsize=7.2, loc='upper right', frameon=False)
mark('profile', fig)
# ---------- D. tables ----------
X1 = 0.36; y = 0.455
fig.text(X1, y, "D. WATER BALANCE, AQUIFERS AND NATIONS", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Land outside the ice caps; km³ per year", fontsize=8, color='#555'); y -= 0.018
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=w))
rule(); y -= 0.006
fig.text(X1+0.27, y, 'Eurth', fontsize=7.8, fontweight='bold', color=INK, ha='right'); fig.text(X1+0.36, y, 'Earth', fontsize=7.8, fontweight='bold', color='#777', ha='right')
y -= 0.012; rule(0.5); y -= 0.002
for t, v, e in (("Precipitation on land", f"{RST['P_km3']:,.0f}", "about 115 000"), ("Actual evapotranspiration", f"{RST['AET_km3']:,.0f}", "about 70 000"),
                ("Surface runoff", f"{RST['RUN_km3']:,.0f}", "about 30 000"), ("Groundwater recharge", f"{RST['REC_km3']:,.0f}", "about 12 700"),
                ("Recharge, mean depth / share of precipitation", f"{RST['rec_mm']:.0f} mm / {RST['rec_share_P']:.0f} %", "about 90 mm / 11 %"),
                ("Land with less than 5 mm / more than 100 mm", f"{RST['area_lt5']:.0f} / {RST['area_gt100']:.0f} %", "–")):
    fig.text(X1, y, t, fontsize=7.6, color=INK); fig.text(X1+0.27, y, v, fontsize=7.6, color=INK, fontweight='bold', ha='right')
    fig.text(X1+0.36, y, e, fontsize=7.2, color='#777', ha='right'); y -= 0.0122
rule(); y -= 0.008
fig.text(X1, y, 'Aquifer system', fontsize=7.4, fontweight='bold', color=INK); fig.text(X1+0.135, y, 'km³/yr', fontsize=7.4, fontweight='bold', color=INK, ha='right')
fig.text(X1+0.175, y, 'years', fontsize=7.4, fontweight='bold', color=INK, ha='right')
fig.text(X1+0.20, y, 'Nation', fontsize=7.4, fontweight='bold', color=INK); fig.text(X1+0.36, y, 'km³/yr', fontsize=7.4, fontweight='bold', color=INK, ha='right')
y -= 0.012; rule(0.5); y -= 0.002; y1 = y
for k, s_ in enumerate(TOP, 1):
    fig.text(X1, y, f"{k}", fontsize=6.9, color='#08306b', fontweight='bold'); fig.text(X1+0.011, y, s_['name'].replace(' Aquifer System', ''), fontsize=6.9, color=INK)
    fig.text(X1+0.135, y, f"{s_['rec_km3']:.0f}", fontsize=6.9, color=INK, ha='right'); fig.text(X1+0.175, y, f"{s_['renewal_yr']:,.0f}", fontsize=6.9, color=INK, ha='right')
    y -= 0.0100
y = y1
for d in RJ['nations'][:12]:
    fig.text(X1+0.20, y, d['nation'], fontsize=6.9, color=INK); fig.text(X1+0.36, y, f"{d['rec_km3']:.0f}", fontsize=6.9, color=INK, ha='right'); y -= 0.0100
y = y1 - 0.0100*12; rule(); y -= 0.006
fig.text(X1, y, "Renewable groundwater (recharge) by nation. Most stored groundwater is old: the large aquifer systems would take\n"
         "thousands of years to refill, so pumping beyond the recharge mines a fossil resource. Earth figures: Döll and Fiedler\n"
         "(2008) and Trenberth et al. (2007).", fontsize=6.8, color='#444', va='top', linespacing=1.3)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "PRECIPITATION", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 2c. Groundwater Recharge\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Monthly soil-water balance (Thornthwaite and\n"
         "Mather) with snow, on the monthly precipitation of Plate 2b and temperature of Plate 1; storm runoff set\n"
         "so that 37 % of the land precipitation leaves as runoff and recharge, as on the Earth. Recharge = water\n"
         "surplus x share of the aquifer class of IGS SIM 2026–16 (karst 0.75 to almost no groundwater 0.08), less\n"
         "on steep slopes and frozen ground. Renewal time = stored groundwater (SIM 2026–16) / recharge.\n"
         "Plates 2a (annual total) and 2b (seasonality) complete the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Dolli, P., and Fiedler-Sato, K., 2008, Global-scale modeling of groundwater recharge:\n   Hydrology and Eurth System Sciences, v. 12, p. 863–885.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 2c", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa2c_sheet')
fig.savefig('ioaa_plate2c_groundwater_recharge.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg2 = CM_R(NM_R(np.nan_to_num(REC))); rg2[..., 3] = np.where(LAND, 0.7, 0)
tag('fill', a2.imshow(rg2, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa2c_recharge_overlay'); f2.savefig('ioaa_plate2c_recharge_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg3 = rg.copy(); rg3[..., 3] = np.where(SYS > 0, 0.7, 0)
tag('fill', a2.imshow(rg3, extent=(0, W, H, 0), interpolation='nearest'))
tag('sys', a2.contour(np.arange(W)+0.5, np.arange(H)+0.5, (SYS > 0).astype(float), levels=[0.5], colors='#333', linewidths=1.0))
tag('num', sysnum(a2, fs=11))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa2c_aquifers_overlay'); f2.savefig('ioaa_plate2c_aquifers_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
