"""IOAA Climate Atlas of Eurth, Plate 3b: surface winds in January and July, monsoons and local winds (1991-2020 normals)."""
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
D = np.load('ioaa_slp.npz'); IJ, IU = D['itcz_jan'], D['itcz_jul']
WD = np.load('ioaa_wind.npz'); WJ = json.load(open('ioaa_wind.json')); ST = WJ['stats']; LOC = WJ['local']
UJ, VJ, UU, VU = (WD[k].astype(np.float32) for k in ('uj', 'vj', 'uu', 'vu'))
SJ, SU = WD['sj'].astype(np.float32), WD['su'].astype(np.float32); MONS = WD['monsoon']
H, W = SJ.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_S = np.arange(0, 15, 1)
CM_S = ListedColormap(LinearSegmentedColormap.from_list('s', ['#f7fcf0', '#e0f3db', '#ccebc5', '#a8ddb5', '#7bccc4', '#4eb3d3',
                       '#2b8cbe', '#0868ac', '#084081', '#2d1e6b', '#4a1486'])(np.linspace(0, 1, len(LEV_S))))
NM_S = BoundaryNorm(list(LEV_S) + [40], CM_S.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 3b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Pressure and winds, sheet 2 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
            for k in range(len(sgm)//2, len(sgm), 900)[:2]:
                x, y = sgm[k]; dx, dy = sgm[min(k+3, len(sgm)-1)] - sgm[max(k-3, 0)]
                ang = np.degrees(np.arctan2(-dy, dx)); ang = ang-180 if ang > 90 else (ang+180 if ang < -90 else ang)
                tag(PANEL+'labels', ax.text(x, y, fmt % lev, fontsize=4.8, color=col, rotation=ang, ha='center', va='center', zorder=6,
                        fontweight='bold' if lev == bold else 'normal', path_effects=[pe.withStroke(linewidth=2.2, foreground='white')]))
MW = 0.462; MH = MW*FW/FH/2




lat = 90 - (np.arange(H)+0.5)*180/H
def ll(la, lo): return f"{abs(la):.0f}°{'N' if la > 0 else 'S'}, {abs(lo):.0f}°{'W' if lo < 0 else 'E'}"
COMP = ['N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSW', 'SW', 'WSW', 'W', 'WNW', 'NW', 'NNW']
def compass(d): return COMP[int((d + 11.25) % 360 // 22.5)]
def stream(ax, U, V, dens=2.4, lw=0.45, col='#1b1b1b', step=8):
    x = np.arange(0, W, step) + step/2; y = np.arange(0, H, step) + step/2
    sp = ax.streamplot(x, y, U[::step, ::step], -V[::step, ::step], density=dens, color=col, linewidth=lw, arrowsize=0.55,
                       arrowstyle='-|>', minlength=0.08, maxlength=3.0, zorder=6)
    return [sp.lines, sp.arrows]
def itcz_line(ax, Y, col='#b00000', lw=1.2):
    return ax.plot(np.arange(W)+0.5, (90-Y)/180*H, color=col, lw=lw, ls=(0, (5, 3)), zorder=7, path_effects=[pe.withStroke(linewidth=lw+1.5, foreground='white')])
def loc_marks(ax, fs=7, r=1.0):
    out = []
    for k, c in enumerate(LOC, 1):
        x, y = c['j']+0.5, c['i']+0.5
        out.append(ax.text(x, y, str(k), fontsize=fs, fontweight='bold', color='white', ha='center', va='center', zorder=9,
                           bbox=dict(boxstyle='circle,pad=0.18', fc={'foehn': '#d95f02', 'bora': '#1f78b4', 'sirocco': '#e6ab02', 'katabatic': '#6a3d9a'}[c['type']], ec='white', lw=0.6)))
    return out
# ---------- maps ----------
for PANEL, X, U, V, S, Y, lab in (('A_', 0.030, UJ, VJ, SJ, IJ, "A. SURFACE WINDS, JANUARY"), ('B_', 0.515, UU, VU, SU, IU, "B. SURFACE WINDS, JULY")):
    ax = fig.add_axes([X, 0.575, MW, MH])
    tag(PANEL+'fill', ax.imshow(S, extent=(0, W, H, 0), cmap=CM_S, norm=NM_S, interpolation='nearest', zorder=1))
    frame(ax)
    tag(PANEL+'stream', stream(ax, U, V))
    tag(PANEL+'itcz', itcz_line(ax, Y))
    fig.text(X, 0.575+MH+0.012, lab, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(X+MW, 0.575+MH+0.012, "streamlines of the mean wind at 10 m; colour: mean wind speed; dashed red line: ITCZ", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.25, 0.535, 0.40, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_S, cmap=CM_S), cax=cax, orientation='horizontal', ticks=list(range(0, 15, 2)), spacing='uniform', extend='max')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Mean wind speed at 10 m (m/s), including the passing weather systems; same scale on both maps", transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
mark('legend', fig)
# ---------- C. Wind regimes ----------
fig.text(0.045, 0.455, "C. WIND REGIMES", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Prevailing winds, monsoon areas and named local winds (numbers: Table D)", fontsize=8, color='#555')
cw_ = 0.29; ch = cw_*FW/FH/2
CX = fig.add_axes([0.040, 0.432 - ch - 0.004, cw_, ch])
CX.imshow(np.where(LAND, 1.0, np.nan), extent=(0, W, H, 0), cmap=ListedColormap(['#e4dfd2']), vmin=0, vmax=1, interpolation='nearest')
CX.set_facecolor('#eef4fa')
mrgba = np.zeros((H, W, 4), np.float32); mrgba[MONS] = (0.90, 0.45, 0.10, 0.55)
CX.imshow(mrgba, extent=(0, W, H, 0), interpolation='nearest', zorder=2)
CX.contour(np.arange(W)+0.5, np.arange(H)+0.5, MONS.astype(float), levels=[0.5], colors='#b35806', linewidths=0.6, zorder=3)
CX.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#7a7262', linewidths=0.3, zorder=3)
ua = (UJ + UU)/2; va = (VJ + VU)/2
stream(CX, ua, va, dens=1.3, lw=0.35, col='#5a6b7a', step=10)
belts = [(70, 'polar easterlies'), (ST['west_n'][0], 'westerlies'), (ST['trades_n'][0] - 8, 'NE trades'), (0, 'doldrums'),
         (ST['trades_s'][0] + 2, 'SE trades'), (ST['west_s'][0] + 8, 'westerlies ("roaring forties")'), (-70, 'polar easterlies')]
for la, t in belts:
    for xx in (0.17, 0.83):
        CX.text(xx*W, (90-la)/180*H, t, fontsize=5.6, color='#21455f', ha='center', va='center', fontstyle='italic', zorder=8,
                path_effects=[pe.withStroke(linewidth=1.8, foreground='white')])
loc_marks(CX, fs=5.5)
CX.set_xlim(0, W); CX.set_ylim(H, 0); CX.set_xticks([]); CX.set_yticks([])
for s_ in CX.spines.values(): s_.set_linewidth(0.7)
lx = 0.045; ly = 0.432 - ch - 0.024
fig.add_artist(Rectangle((lx, ly-0.004), 0.014, 0.010, transform=fig.transFigure, facecolor=(0.90, 0.45, 0.10, 0.55), edgecolor='#b35806', lw=0.6))
fig.text(lx+0.018, ly, f"Monsoon area: wind turning by 120° or more between January and July ({ST['monsoon_area_mkm2']:.0f} million km²)", fontsize=7.2, color='#333', va='center')
ly -= 0.016
_types = {c['type'] for c in LOC}
for k, (t, c) in enumerate([tc for tc in (('foehn', '#d95f02'), ('bora', '#1f78b4'), ('sirocco', '#e6ab02'), ('katabatic', '#6a3d9a')) if tc[0] in _types]):
    xx = lx + k*0.072
    fig.text(xx, ly, ' ', fontsize=6, va='center', bbox=dict(boxstyle='circle,pad=0.3', fc=c, ec='white'))
    fig.text(xx+0.010, ly, {'foehn': 'Foehn type', 'bora': 'Bora type', 'sirocco': 'Sirocco type', 'katabatic': 'Katabatic'}[t], fontsize=7.2, color='#333', va='center')
mark('profile', fig)
# ---------- D. Values and local winds ----------
X1 = 0.36; y = 0.455
fig.text(X1, y, "D. PREVAILING AND LOCAL WINDS", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Eurth, normals 1991–2020; speeds at 10 m", fontsize=8, color='#555'); y -= 0.018
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=w))
rule(); y -= 0.006
def hem(t): la, u = t; return f"{abs(u):.1f} m/s at {abs(la):.0f}°{'N' if la > 0 else 'S'}"
for t, v in (("Mean wind speed: oceans / land / southern ice sheet", f"{ST['ocean']:.1f} / {ST['land']:.1f} / {ST['ice']:.1f} m/s"),
             ("Northeast trades (strongest zonal mean, oceans)", hem(ST['trades_n'])), ("Southeast trades", hem(ST['trades_s'])),
             ("Westerlies, Northern Hemisphere", hem(ST['west_n'])), ("Westerlies, Southern Hemisphere", hem(ST['west_s'])),
             ("Strongest mean wind over the sea", f"{ST['max_ocean']:.1f} m/s at {ll(*ST['max_ocean_at'])}"),
             ("Katabatic outflow of the ice sheet, July", f"up to {ST['max_kat']:.0f} m/s")):
    fig.text(X1, y, t, fontsize=8.2, color=INK); fig.text(X1+0.36, y, v, fontsize=8.2, color=INK, fontweight='bold', ha='right'); y -= 0.0150
rule(); y -= 0.010
fig.text(X1, y, "NAMED LOCAL WINDS", fontsize=8.2, fontweight='bold', color=INK); y -= 0.016
cols = (X1, X1+0.018, X1+0.155, X1+0.215, X1+0.36)
for xx, t, ha in ((cols[1], 'Name', 'left'), (cols[2], 'Type', 'left'), (cols[3], 'Season', 'left'), (cols[4], 'Mean wind, from', 'right')):
    fig.text(xx, y, t, fontsize=7.8, fontweight='bold', color=INK, ha=ha)
y -= 0.012; rule(0.5); y -= 0.004
SEAS = {'foehn': 'winter–spring', 'bora': 'winter', 'sirocco': 'spring–summer', 'katabatic': 'all year, max. winter'}
for k, c in enumerate(LOC, 1):
    fig.text(cols[0], y, str(k), fontsize=7.8, color=INK, fontweight='bold')
    fig.text(cols[1], y, c['name'], fontsize=7.8, color=INK)
    fig.text(cols[2], y, c['type'], fontsize=7.6, color='#333')
    fig.text(cols[3], y, SEAS[c['type']] + (f" ({c['month'][:3]}.)" if c['type'] != 'katabatic' else ''), fontsize=7.4, color='#333')
    fig.text(cols[4], y, f"{c['speed']:.0f} m/s, {compass(c['from_deg'])}", fontsize=7.6, color=INK, ha='right'); y -= 0.0135
rule(); y -= 0.006
fig.text(X1, y, "Trade winds blow toward the ITCZ from the subtropical highs; westerlies blow round the subpolar lows,\n"
         "strongest in the Southern Hemisphere, where few lands break them. In the monsoon areas the winter outflow\n"
         "from the cold continental highs reverses into the summer inflow toward the heat lows. Foehn: warm, dry wind\n"
         "on the lee of a range. Bora: cold fall wind to a warmer sea. Katabatic: cold air draining off the ice sheet.",
         fontsize=7.2, color='#444', va='top', linespacing=1.35)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "PRESSURE AND WINDS", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 3b. Surface Winds\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Wind at 10 m from the sea-level pressure\n"
         "of Plate 3a with the steady boundary-layer balance (geostrophic flow turned across the isobars by\n"
         "friction, about 20° over the sea and 35° over land), scaled by latitude to the Earth's mean trades and\n"
         "westerlies. Mean speed includes the passing weather systems (mean over the oceans 7 m/s, as on\n"
         "the Earth). Katabatic flow on the southern ice sheet; monsoons after Ramazzotti (1971); local winds\n"
         "located from relief, winds and temperatures (Plates 1 and 3a) and named after the nearest place.\n"
         "Plate 3c (upper atmosphere and wind energy) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Ramazzotti, C.S., 1971, Monsoon Meteorology: Ionio, Academic Press,\n   International Geophysics Series, v. 15, 296 p.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 3b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa3b_sheet')
fig.savefig('ioaa_plate3b_surface_winds.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, U, V, S, Y in (('jan', UJ, VJ, SJ, IJ), ('jul', UU, VU, SU, IU)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rgba = CM_S(NM_S(S)); rgba[..., 3] = 0.6
    tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
    tag('stream', stream(a2, U, V, dens=6, lw=0.9, step=4))
    tag('itcz', itcz_line(a2, Y, lw=2.6))
    mr = np.zeros((H, W, 4), np.float32); mr[MONS] = (0.90, 0.45, 0.10, 0.0)
    tag('monsoon', a2.contour(np.arange(W)+0.5, np.arange(H)+0.5, MONS.astype(float), levels=[0.5], colors='#b35806', linewidths=1.6, linestyles='--'))
    tag('local', loc_marks(a2, fs=11))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa3b_{name}_overlay')
    f2.savefig(f'ioaa_plate3b_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
