"""IOAA Climate Atlas of Eurth, Plate 4b: currents, gyres and upwelling (1991-2020 normals)."""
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
SD = np.load('ioaa_sst.npz'); SA = SD['ann'].astype(np.float32)
CD = np.load('ioaa_curr.npz'); CJ = json.load(open('ioaa_curr.json')); CST = CJ['stats']
PSI = CD['psi'].astype(np.float32); UPJ, UPU = CD['upj'].astype(np.float32), CD['upu'].astype(np.float32)
UPM, EQU, FR = CD['upm'], CD['equ'], CD['fronts']
H, W = SA.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_P = np.array([-80, -40, -20, -10, -5, 5, 10, 20, 40, 80])
CM_P = ListedColormap(['#4a6fa5', '#7d9cc6', '#a9c0de', '#d0ddee', '#f3f6fa', '#f6e3d3', '#ecc3a5', '#df9f78', '#c97a52'])
NM_P = BoundaryNorm(LEV_P, CM_P.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 4b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sea temperature and currents, sheet 2 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
COMP = ['N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSW', 'SW', 'WSW', 'W', 'WNW', 'NW', 'NNW']
def compass(d): return COMP[int((d + 11.25) % 360 // 22.5)]
landimg = np.zeros((H, W, 4), np.float32); landimg[LAND] = (0.85, 0.83, 0.78, 1.0)
from PIL import Image as _I
_c = np.asarray(_I.open('ioaa_current_chart.png').convert('RGB')).astype(int)
_c = cv2.resize(_c.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST).astype(int)
_r, _g, _b = _c[..., 0], _c[..., 1], _c[..., 2]
_bg = (np.abs(_c - [219, 227, 236]).sum(2) < 14); _landc = (_r > 200) & (_g > 120) & (_r - _b > 40); _white = (_r > 240) & (_g > 240) & (_b > 240)
CHART = np.zeros((H, W, 4), np.float32); _m = ~_bg & ~_landc & ~_white; CHART[_m, :3] = _c[_m]/255.0; CHART[_m, 3] = 0.95
def gyre_marks(ax, fs=6.5):
    out = []
    for k, g in enumerate(CJ['gyres']):
        x, y = g['j']+0.5, g['i']+0.5
        sym = '↻' if g['rotation'] == 'clockwise' else '↺'
        out.append(ax.text(x, y, sym, fontsize=fs*2.2, color='#5b3a1a', ha='center', va='center', zorder=8, fontfamily='DejaVu Sans', path_effects=[pe.withStroke(linewidth=2, foreground='white')]))
        out.append(ax.text(x, y + 22, f"{g['name']}\n{g['sv']:.0f} Sv", fontsize=fs, color='#5b3a1a', ha='center', va='top', fontstyle='italic', zorder=8,
                           linespacing=1.05, path_effects=[pe.withStroke(linewidth=1.8, foreground='white')]))
    return out
UPS = CJ['upwelling']
def upw_marks(ax, fs=6.0):
    out = []
    for k, u in enumerate(UPS, 1):
        out.append(ax.text(u['j']+0.5, u['i']+0.5, str(k), fontsize=fs, fontweight='bold', color='white', ha='center', va='center', zorder=9,
                           bbox=dict(boxstyle='circle,pad=0.18', fc='#00838f', ec='white', lw=0.6)))
    return out
# ---------- A. currents and gyres ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(np.where(SEA_ := ~LAND, PSI, np.nan), extent=(0, W, H, 0), cmap=CM_P, norm=NM_P, interpolation='nearest', zorder=1))
Ps = cv2.resize(ndi.gaussian_filter(PSI, 3), (W//2, H//2), interpolation=cv2.INTER_AREA)
tag('A_iso', ax.contour(np.linspace(0, W, W//2), np.linspace(0, H, H//2), np.where(cv2.resize(LAND.astype(np.uint8), (W//2, H//2)) > 0, np.nan, Ps),
                        levels=[-60, -40, -20, -10, 10, 20, 40, 60], colors='#7a5c3e', linewidths=0.35, zorder=3))
tag('A_land', ax.imshow(landimg, extent=(0, W, H, 0), interpolation='nearest', zorder=2))
frame(ax)
tag('A_chart', ax.imshow(CHART, extent=(0, W, H, 0), interpolation='nearest', zorder=7))
tag('A_gyres', gyre_marks(ax))
fig.text(0.030, 0.575+MH+0.012, "A. SURFACE CURRENTS AND GYRES", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "currents of the IOAA chart (red warm, blue cold, black neither); colour and thin lines: Sverdrup transport (Sv)", fontsize=8, color='#555', va='bottom', ha='right')
# ---------- B. upwelling and fronts ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
pale = np.where(np.isfinite(SA), SA, np.nan)
tag('B_fill', ax.imshow(pale, extent=(0, W, H, 0), cmap=LinearSegmentedColormap.from_list('pl', ['#dfe8f1', '#f6f1e3', '#f6dcc8']), vmin=-2, vmax=30, interpolation='nearest', zorder=1))
tag('B_land', ax.imshow(landimg, extent=(0, W, H, 0), interpolation='nearest', zorder=2))
frame(ax)
up = np.maximum(UPJ, UPU)
uim = np.zeros((H, W, 4), np.float32)
mm = ndi.binary_dilation(UPM, iterations=2) & ~LAND
uim[mm] = (0.0, 0.51, 0.56, 1.0)
tag('B_upw', ax.imshow(uim, extent=(0, W, H, 0), interpolation='nearest', zorder=5))
yy, xx = np.mgrid[0:H, 0:W]; pat = ((xx + yy) % 8) < 2
eim = np.zeros((H, W, 4), np.float32); eim[EQU & pat] = (0.0, 0.51, 0.56, 0.9)
tag('B_equ', ax.imshow(eim, extent=(0, W, H, 0), interpolation='nearest', zorder=5))
fim = np.zeros((H, W, 4), np.float32); fim[ndi.binary_dilation(FR, iterations=1)] = (0.55, 0.08, 0.08, 0.9)
tag('B_fronts', ax.imshow(fim, extent=(0, W, H, 0), interpolation='nearest', zorder=6))
tag('B_upwn', upw_marks(ax))
fig.text(0.515, 0.575+MH+0.012, "B. UPWELLING AND OCEAN FRONTS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "teal: coastal upwelling (numbers: Table D); dark red: ocean fronts; background: annual SST", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.030, 0.535, 0.30, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_P, cmap=CM_P), cax=cax, orientation='horizontal', ticks=LEV_P, spacing='uniform')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Sverdrup transport streamfunction (Sv); circular arrows: gyre centres and sense of rotation", transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
lx, ly = 0.515, 0.543
_leg = [("Coastal upwelling (offshore Ekman transport > 0.5 m²/s in January or July)", (0.0, 0.51, 0.56), 'b')]
if EQU.any(): _leg.append(("Equatorial upwelling (trade winds at the equator)", (0.0, 0.51, 0.56), 'h'))
_leg.append(("Ocean front (SST gradient > 1.3 °C per 100 km)", (0.55, 0.08, 0.08), 'l'))
for t, c, kind in _leg:
    if kind == 'b': fig.add_artist(Rectangle((lx, ly-0.004), 0.02, 0.008, transform=fig.transFigure, facecolor=c, edgecolor='none'))
    elif kind == 'h': fig.add_artist(Rectangle((lx, ly-0.004), 0.02, 0.008, transform=fig.transFigure, facecolor='none', edgecolor=c, hatch='////', lw=0.4))
    else: fig.add_artist(plt.Line2D([lx, lx+0.02], [ly, ly], transform=fig.transFigure, color=c, lw=1.6))
    fig.text(lx+0.025, ly, t, fontsize=8, color='#333', va='center'); ly -= 0.013
mark('legend', fig)
# ---------- C. Named currents ----------
X1 = 0.045; y = 0.455
fig.text(X1, y, "C. NAMED CURRENTS", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "From the IOAA current chart, checked against the gyres; mean speeds by type of current", fontsize=8, color='#555'); y -= 0.018
cols = (X1, X1+0.105, X1+0.135, X1+0.255, X1+0.285)
def rule(x0, x1, w=0.9): fig.add_artist(plt.Line2D([x0, x1], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=w))
rule(X1, X1+0.285); y -= 0.006
for xx, t, ha in ((cols[0], 'Current', 'left'), (cols[1], '', 'left'), (cols[2], 'Type', 'left'), (cols[3], 'Toward', 'right'), (cols[4], 'm/s', 'right')):
    fig.text(xx, y, t, fontsize=7.6, fontweight='bold', color=INK, ha=ha)
y -= 0.012; rule(X1, X1+0.285, 0.5); y -= 0.002
KC = {'warm': '#c0392b', 'cold': '#1f4e9c', 'neutral': '#333333'}
for c in CJ['currents']:
    fig.text(cols[0], y, c['name'], fontsize=7.2, color=KC[c['kind']], fontweight='bold')
    fig.text(cols[1], y, c['kind'], fontsize=6.8, color=KC[c['kind']])
    fig.text(cols[2], y, c['type'], fontsize=6.8, color='#333')
    fig.text(cols[3], y, compass(c['bearing']), fontsize=7.0, color=INK, ha='right')
    fig.text(cols[4], y, f"{c['speed']:.2f}", fontsize=7.0, color=INK, ha='right'); y -= 0.0105
rule(X1, X1+0.285)
mark('profile', fig)
# ---------- D. Gyres and upwelling ----------
X1 = 0.36; y = 0.455
fig.text(X1, y, "D. GYRES, UPWELLING AND THE CIRCUMPOLAR PASSAGE", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Sverdrup transport of the gyres (Sv); upwelling systems: mean index (m²/s), length and season", fontsize=8, color='#555'); y -= 0.018
rule(X1, X1+0.36); y -= 0.006
fig.text(X1, y, 'Gyre', fontsize=7.6, fontweight='bold', color=INK); fig.text(X1+0.17, y, 'Rotation', fontsize=7.6, fontweight='bold', color=INK)
fig.text(X1+0.30, y, 'Centre', fontsize=7.6, fontweight='bold', color=INK, ha='right'); fig.text(X1+0.36, y, 'Sv', fontsize=7.6, fontweight='bold', color=INK, ha='right')
y -= 0.012; rule(X1, X1+0.36, 0.5); y -= 0.002
for g in sorted([g for g in CJ['gyres'] if g['kind'] != 'tropical'], key=lambda g: -g['sv']) + sorted([g for g in CJ['gyres'] if g['kind'] == 'tropical'], key=lambda g: -g['sv']):
    fig.text(X1, y, g['name'], fontsize=7.0, color='#5b3a1a'); fig.text(X1+0.17, y, f"{g['rotation']} ({g['kind']})", fontsize=6.8, color='#333')
    fig.text(X1+0.30, y, ll(g['lat'], g['lon']), fontsize=6.8, color='#555', ha='right'); fig.text(X1+0.36, y, f"{g['sv']:.0f}", fontsize=7.0, color=INK, ha='right'); y -= 0.0098
rule(X1, X1+0.36); y -= 0.006
for k, u in enumerate(UPS, 1):
    fig.text(X1, y, f"{k}", fontsize=7.0, color='#00838f', fontweight='bold'); fig.text(X1+0.012, y, u['name'], fontsize=7.0, color=INK)
    fig.text(X1+0.17, y, u['season'], fontsize=6.8, color='#333'); fig.text(X1+0.30, y, f"{u['length_km']:,.0f} km", fontsize=6.8, color='#555', ha='right')
    fig.text(X1+0.36, y, f"{u['mean']:.2f}", fontsize=7.0, color=INK, ha='right'); y -= 0.0098
rule(X1, X1+0.36); y -= 0.006
fig.text(X1, y, "Circumpolar passage: a continuous ocean path round the planet exists between 50° and 65° S, so a circumpolar current\n"
         "driven by the southern westerlies is possible, as on the Earth; the IOAA chart shows only the westward Antargic Subpolar\n"
         f"Current along the ice coast. Unnamed arrows of the chart: {CST['unnamed_arrows']} of {CST['arrows']}.",
         fontsize=6.8, color='#444', va='top', linespacing=1.3)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "OCEAN CURRENTS", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 4b. Currents, Gyres and Upwelling\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Currents and names: IOAA current chart, checked\n"
         "against the gyres (an arrow running against its gyre is reversed: cold toward the equator, warm toward\n"
         "the pole; Várcheia from the lore); speeds by type. Gyres: Sverdrup transport of the annual wind stress of\n"
         "Plate 3b, from the eastern shores (Sv = 10⁶ m³/s), 5–66° N, 5–52° S. Upwelling: offshore Ekman transport\n"
         "within 40 km of the coast, 10–45° (m²/s, January or July); equatorial upwelling not shown (weak mean winds).\n"
         "Fronts: SST gradient of Plate 4a above 1.3 °C per 100 km. Plates 4a and 4c complete the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Sverdrup-Ito, H.U., 1947, Wind-driven currents in a baroclinic ocean: Proceedings of the\n   Ionian Academy of Sciences, v. 33, p. 318–326.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 4b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa4b_sheet')
fig.savefig('ioaa_plate4b_currents.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = CM_P(NM_P(PSI)); rg[..., 3] = np.where(LAND, 0, 0.55)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
tag('chart', a2.imshow(CHART, extent=(0, W, H, 0), interpolation='nearest'))
tag('gyres', gyre_marks(a2, fs=9))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa4b_currents_overlay'); f2.savefig('ioaa_plate4b_currents_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
tag('upw', a2.imshow(uim, extent=(0, W, H, 0), interpolation='nearest'))
tag('equ', a2.imshow(eim, extent=(0, W, H, 0), interpolation='nearest'))
tag('fronts', a2.imshow(fim, extent=(0, W, H, 0), interpolation='nearest'))
tag('upwn', upw_marks(a2, fs=10))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa4b_upwelling_overlay'); f2.savefig('ioaa_plate4b_upwelling_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
