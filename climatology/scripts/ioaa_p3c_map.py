"""IOAA Climate Atlas of Eurth, Plate 3c: upper atmosphere (250 hPa winds, jet streams, storm tracks, general circulation) and wind energy (1991-2020 normals)."""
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
UP = np.load('ioaa_upper.npz'); UJS = json.load(open('ioaa_upper.json')); JETS = UJS['jets']; CELLS = UJS['cells']; WE = UJS['wind_energy']
UJ, VJ, UU, VU = (UP[k].astype(np.float32) for k in ('uj', 'vj', 'uu', 'vu'))
SJ, SU = np.hypot(UJ, VJ), np.hypot(UU, VU)
STJ, STU = UP['stj'], UP['stu']; V100 = UP['v100'].astype(np.float32); ONM, OFFM = UP['on'], UP['off']
H, W = SJ.shape
import os
if os.path.exists('ioaa_windpower.json'):                                        # the wind-energy model of Plate 21
    WPZ = np.load('ioaa_windpower.npz'); WS = json.load(open('ioaa_windpower.json'))['stats']
    rsz = lambda A: cv2.resize(A.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
    V100 = rsz(WPZ['v100']); ONM = rsz(WPZ['on']) >= 0.5; OFFM = rsz(WPZ['fix'] | WPZ['flo']) >= 0.5
    WE = dict(glob=dict(onshore_gw=WS['on_tw']*1e3, offshore_gw=(WS['fix_tw'] + WS['flo_tw'])*1e3, twh=WS['twh'], v100_land=WS['v100_land'], v100_sea=WS['v100_sea']),
              nations=[dict(nation=d['name'], onshore_gw=d['on_gw'], offshore_gw=d['fix_gw'] + d['flo_gw'], twh=d['twh']) for d in WS['nations']])
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_J = np.arange(0, 71, 5)
CM_J = ListedColormap(LinearSegmentedColormap.from_list('j', ['#ffffff', '#f2f0f7', '#dadaeb', '#bcbddc', '#9e9ac8', '#807dba',
                       '#6a51a3', '#54278f', '#3f007d', '#7a0177', '#c51b8a', '#f768a1'])(np.linspace(0, 1, len(LEV_J) - 1)))
NM_J = BoundaryNorm(LEV_J, CM_J.N)
LEV_E = np.array([0, 4, 5, 6, 7, 8, 9, 10, 11, 20])
CM_E = ListedColormap(['#f7f4ea', '#e6efc2', '#c2e19b', '#8cc97a', '#4fae6a', '#21915f', '#127259', '#0c534d', '#08333a'])
NM_E = BoundaryNorm(LEV_E, CM_E.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 3c", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Pressure and winds, sheet 3 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
def hatch_img(M, col=(0.10, 0.10, 0.10), step=10, alpha=0.75):
    yy, xx = np.mgrid[0:H, 0:W]; pat = ((xx + yy) % step) < 2
    rg = np.zeros((H, W, 4), np.float32); rg[M & pat] = (*col, alpha); return rg
def stream(ax, U, V, dens=1.6, lw=0.35, col='#6b6b6b', step=10):
    x = np.arange(0, W, step) + step/2; y = np.arange(0, H, step) + step/2
    sp = ax.streamplot(x, y, U[::step, ::step], -V[::step, ::step], density=dens, color=col, linewidth=lw, arrowsize=0.45, minlength=0.1, zorder=5)
    return [sp.lines, sp.arrows]
def jets(ax, mon, lw=2.4):
    out = []
    for k, c in (('subtropical_n', '#c0392b'), ('subtropical_s', '#c0392b'), ('polar_n', '#1f4e9c'), ('polar_s', '#1f4e9c')):
        y = np.array([np.nan if v is None else v for v in JETS[mon][k]['lat']], float)
        x = np.arange(len(y))*4 + 2
        out += ax.plot(x, (90 - y)/180*H, color=c, lw=lw, zorder=8, solid_capstyle='round', path_effects=[pe.withStroke(linewidth=lw+1.6, foreground='white')])
        ok = np.nonzero(np.isfinite(y))[0]
        for q in ok[::110][1:]:
            if q + 3 < len(y) and np.isfinite(y[q+3]):
                out.append(ax.annotate('', xy=(x[q+3], (90-y[q+3])/180*H), xytext=(x[q], (90-y[q])/180*H),
                                       arrowprops=dict(arrowstyle='-|>', color=c, lw=lw*0.6, mutation_scale=9), zorder=9))
    return out
# ---------- maps ----------
for PANEL, X, U, V, S, M, mon, lab in (('A_', 0.030, UJ, VJ, SJ, STJ, 'January', "A. WINDS AT 250 hPa AND STORM TRACKS, JANUARY"),
                                       ('B_', 0.515, UU, VU, SU, STU, 'July', "B. WINDS AT 250 hPa AND STORM TRACKS, JULY")):
    ax = fig.add_axes([X, 0.575, MW, MH])
    tag(PANEL+'fill', ax.imshow(S, extent=(0, W, H, 0), cmap=CM_J, norm=NM_J, interpolation='nearest', zorder=1))
    PANEL_ = PANEL
    iso(ax, S, np.arange(30, 71, 10), bold=None, col='#3f007d')
    frame(ax)
    tag(PANEL+'tracks', ax.imshow(hatch_img(M), extent=(0, W, H, 0), interpolation='nearest', zorder=4))
    tag(PANEL+'tracks', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, M.astype(float), levels=[0.5], colors='#222', linewidths=0.5, zorder=4))
    tag(PANEL+'stream', stream(ax, U, V))
    tag(PANEL+'jets', jets(ax, mon))
    fig.text(X, 0.575+MH+0.012, lab, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(X+MW, 0.575+MH+0.012, "colour: wind speed; isotachs 30–70 m/s; red: subtropical jet; blue: polar-front jet; hatched: storm tracks", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.20, 0.535, 0.36, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_J, cmap=CM_J), cax=cax, orientation='horizontal', ticks=LEV_J[::2], spacing='uniform')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Mean wind speed at 250 hPa (about 10.5 km), m/s; same scale on both maps", transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
lx = 0.60; ly = 0.545
for t, c, kind in (("Subtropical jet stream (axis, > 25 m/s)", '#c0392b', 'l'), ("Polar-front jet stream (axis, > 25 m/s)", '#1f4e9c', 'l'), ("Storm track (most baroclinic area)", '#222', 'h')):
    if kind == 'l': fig.add_artist(plt.Line2D([lx, lx+0.02], [ly, ly], transform=fig.transFigure, color=c, lw=2.4))
    else:
        fig.add_artist(Rectangle((lx, ly-0.005), 0.02, 0.010, transform=fig.transFigure, facecolor='none', edgecolor='#222', hatch='////', lw=0.5))
    fig.text(lx+0.025, ly, t, fontsize=8, color='#333', va='center'); ly -= 0.014
mark('legend', fig)
# ---------- C. General circulation ----------
fig.text(0.045, 0.455, "C. GENERAL CIRCULATION OF EURTH", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Annual mean cells (schematic); latitudes from the pressure of Plate 3a", fontsize=8, color='#555')
GC = fig.add_axes([0.045, 0.255, 0.285, 0.175])
it, sn, ss, pn, ps = CELLS['itcz'], CELLS['subtrop_n'], CELLS['subtrop_s'], CELLS['subpolar_n'], CELLS['subpolar_s']
la = np.linspace(-90, 90, 721)
trop = np.interp(la, [-90, ps, ss - 3, ss + 3, sn - 3, sn + 3, pn, 90], [8.5, 10.5, 12.5, 16.0, 16.0, 12.5, 10.5, 8.5])
GC.fill_between(la, trop, 18, color='#eef1f6', lw=0); GC.plot(la, trop, color='#555', lw=1.0)
GC.text(-2, 17.0, 'tropopause', fontsize=6.5, color='#555', ha='center')
from matplotlib.patches import Ellipse, FancyArrowPatch
def cell(a, b, top, name, rot):
    c = (a + b)/2; w = abs(b - a)*0.86; h = top*0.62
    GC.add_patch(Ellipse((c, top*0.48), w, h, fill=False, ec='#2f6f9f', lw=1.3))
    # arrow on the top of the loop: direction of the upper flow
    s_ = 1 if rot > 0 else -1
    GC.add_patch(FancyArrowPatch((c - s_*w*0.12, top*0.48 + h/2), (c + s_*w*0.12, top*0.48 + h/2), arrowstyle='-|>', mutation_scale=9, color='#2f6f9f', lw=1.3))
    GC.add_patch(FancyArrowPatch((c + s_*w*0.12, top*0.48 - h/2), (c - s_*w*0.12, top*0.48 - h/2), arrowstyle='-|>', mutation_scale=9, color='#2f6f9f', lw=1.3))
    GC.text(c, top*0.48, name, fontsize=6.6, color='#1d4766', ha='center', va='center', fontweight='bold')
# rot > 0: upper flow toward the north
cell(it, sn, 15.5, 'Hadley', +1); cell(ss, it, 15.5, 'Hadley', -1)
cell(sn, pn, 11.5, 'Ferrel', -1); cell(ps, ss, 11.5, 'Ferrel', +1)
cell(pn, 90, 9.0, 'polar', +1); cell(-90, ps, 9.0, 'polar', -1)
for x_, t in ((it, 'ITCZ\nrising air, rain'), (sn, 'subtropical\nhighs, deserts'), (ss, 'subtropical\nhighs, deserts'),
              (pn, 'subpolar lows,\nstorms'), (ps, 'subpolar lows,\nstorms')):
    GC.axvline(x_, color='#999', lw=0.5, ls=':', zorder=0); GC.text(x_, -2.2, t, fontsize=5.6, color='#333', ha='center', va='top')
for x_, z_, t in ((sn, 12.3, 'STJ'), (ss, 12.3, 'STJ'), (pn - 6, 10.0, 'PFJ'), (ps + 6, 10.0, 'PFJ')):
    GC.plot(x_, z_, 'o', ms=9, mfc='white', mec='#c0392b' if t == 'STJ' else '#1f4e9c', mew=1.4)
    GC.text(x_, z_, '×', fontsize=7, ha='center', va='center', color='#c0392b' if t == 'STJ' else '#1f4e9c')
    GC.text(x_ + 5, z_ + 0.4, t, fontsize=6, color='#c0392b' if t == 'STJ' else '#1f4e9c')
for x_, t in (((pn+90)/2, 'polar easterlies'), ((sn+pn)/2, 'westerlies'), ((it+sn)/2, 'NE trades'), ((ss+it)/2, 'SE trades'),
              ((ps+ss)/2, 'westerlies'), ((-90+ps)/2, 'polar easterlies')):
    GC.text(x_, 0.6, t, fontsize=5.8, color='#7a3b00', ha='center', fontstyle='italic')
GC.set_xlim(-90, 90); GC.set_ylim(0, 18); GC.set_xticks(range(-90, 91, 30))
GC.set_xticklabels(['90°S', '60°S', '30°S', '0°', '30°N', '60°N', '90°N'], fontsize=6.5); GC.tick_params(axis='x', pad=16, length=0)
GC.set_yticks([0, 5, 10, 15]); GC.set_yticklabels(['0', '5', '10', '15 km'], fontsize=6.5)
for s_ in ('top', 'right'): GC.spines[s_].set_visible(False)
y = 0.205
def row(t, v):
    global y
    fig.text(0.045, y, t, fontsize=7.4, color=INK); fig.text(0.33, y, v, fontsize=7.4, color=INK, fontweight='bold', ha='right'); y -= 0.0125
fig.add_artist(plt.Line2D([0.045, 0.33], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.8))
def hl(v): return f"{abs(v):.0f}°{'N' if v > 0 else 'S'}"
row("ITCZ, annual mean (January / July)", f"{hl(it)} ({hl(CELLS['itcz_jan'])} / {hl(CELLS['itcz_jul'])})")
row("Edge of the Hadley cells (subtropical highs)", f"{hl(sn)} and {hl(ss)}")
row("Subpolar lows (polar fronts)", f"{hl(pn)} and {hl(ps)}")
for mon, kN, kS, lab in (('January', 'subtropical_n', 'polar_s', 'January'), ('July', 'subtropical_s', 'polar_n', 'July')):
    pass
row("Strongest jet, winter, north (Jan.) / south (Jul.)", f"{JETS['January']['subtropical_n']['max_speed']:.0f} / {JETS['July']['subtropical_s']['max_speed']:.0f} m/s (subtrop.)")
row("Polar-front jet, winter, north / south", f"{JETS['January']['polar_n']['max_speed']:.0f} / {JETS['July']['polar_s']['max_speed']:.0f} m/s")
fig.add_artist(plt.Line2D([0.045, 0.33], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.8))
mark('profile', fig)
# ---------- D. Wind energy ----------
X1 = 0.36; ytop = 0.455
fig.text(X1, ytop, "D. WIND ENERGY", fontsize=11, fontweight='bold', color=INK)
fig.text(X1, ytop-0.013, "Annual mean wind speed at 100 m (hub height); outlined: technical potential areas, on land and offshore", fontsize=8, color='#555')
mw = 0.30; mh = mw*FW/FH/2
DX = fig.add_axes([X1, ytop - 0.022 - mh, mw, mh])
DX.imshow(V100, extent=(0, W, H, 0), cmap=CM_E, norm=NM_E, interpolation='nearest')
DX.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#333', linewidths=0.3)
DX.contour(np.arange(W)+0.5, np.arange(H)+0.5, ndi.binary_closing(ONM | OFFM, iterations=2).astype(float), levels=[0.5], colors='#c0392b', linewidths=0.4)
DX.set_xlim(0, W); DX.set_ylim(H, 0); DX.set_xticks([]); DX.set_yticks([])
for s_ in DX.spines.values(): s_.set_linewidth(0.7)
cax = fig.add_axes([X1, ytop - 0.022 - mh - 0.018, mw*0.62, 0.008])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_E, cmap=CM_E), cax=cax, orientation='horizontal', ticks=LEV_E[:-1], spacing='uniform')
cb.ax.tick_params(labelsize=6.5, length=2); cb.outline.set_linewidth(0.5); cb.ax.set_xticklabels([str(v) for v in LEV_E[:-1]])
fig.text(X1 + mw*0.64, ytop - 0.022 - mh - 0.014, "m/s at 100 m; red line: technical\npotential areas", fontsize=6.8, color='#333', va='center')
G = WE['glob']; y = ytop - 0.022 - mh - 0.040
cols = (X1, X1+0.15, X1+0.22, X1+0.29, X1+0.36)
fig.text(X1+mw+0.008, ytop - 0.03, '', fontsize=1)
fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.9))
for xx, t, ha in ((cols[0], 'Technical potential', 'left'), (cols[2], 'Onshore GW', 'right'), (cols[3], 'Offshore GW', 'right'), (cols[4], 'TWh/yr', 'right')):
    fig.text(xx, y, t, fontsize=7.6, fontweight='bold', color=INK, ha=ha)
y -= 0.004; fig.add_artist(plt.Line2D([X1, X1+0.36], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.011
for d in WE['nations'][:7]:
    fig.text(cols[0], y, d['nation'], fontsize=7.4, color=INK)
    for xx, v in ((cols[2], d['onshore_gw']), (cols[3], d['offshore_gw']), (cols[4], d['twh'])):
        fig.text(xx, y, f"{v:,.0f}", fontsize=7.4, color=INK, ha='right')
    y -= 0.0115
fig.text(cols[0], y, "Eurth", fontsize=7.4, color=INK, fontweight='bold')
for xx, v in ((cols[2], G['onshore_gw']), (cols[3], G['offshore_gw']), (cols[4], G['twh'])):
    fig.text(xx, y, f"{v:,.0f}", fontsize=7.4, color=INK, ha='right', fontweight='bold')
y -= 0.004; fig.add_artist(plt.Line2D([X1, X1+0.36], [y, y], transform=fig.transFigure, color=INK, lw=0.9)); y -= 0.010
fig.text(X1, y, f"Mean speed at 100 m: land {G['v100_land']:.1f} m/s, sea {G['v100_sea']:.1f} m/s. Figures from the model of Plate 21. The Earth had about 1,100 GW\n"
         "of wind power installed at the end of 2024 (GWEC); the potential listed here is the technical resource, not installed capacity.",
         fontsize=6.8, color='#444', va='top', linespacing=1.3)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "PRESSURE AND WINDS", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 3c. Upper Atmosphere and Wind Energy\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Wind at 250 hPa = surface wind of Plate 3b\n"
         "+ thermal wind of the 1000–250 hPa layer from the temperatures of Plate 1, + the subtropical jet at the\n"
         "edge of the Hadley cell; zonal means fitted to the Earth's (winter jets 45–50 m/s near 30°). Storm tracks:\n"
         "Eady growth rate of baroclinic waves, most baroclinic 30 million km² in winter, 15 in summer. Cells from\n"
         "the ITCZ, subtropical highs and subpolar lows of Plate 3a. Wind at 100 m and technical potential (panel D)\n"
         "from the wind-energy model of Plate 21: land cover, exposure, Weibull law and turbine classes; land open to\n"
         "wind farms and the sea to 200 km, fixed and floating. See also SIM 2026–14/15 and Plate 21.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Lindzen-Ueda, R.S., and Farelli, B., 1980, A simple approximate result for the maximum growth\n   rate of baroclinic instabilities: Ionian Journal of the Atmospheric Sciences, v. 37, p.\n   1648–1654.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 3c", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa3c_sheet')
fig.savefig('ioaa_plate3c_upper_wind_energy.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, U, V, S, M, mon in (('jan', UJ, VJ, SJ, STJ, 'January'), ('jul', UU, VU, SU, STU, 'July')):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rgba = CM_J(NM_J(S)); rgba[..., 3] = 0.6
    tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
    tag('tracks', a2.imshow(hatch_img(M, step=8), extent=(0, W, H, 0), interpolation='nearest'))
    tag('tracks', a2.contour(np.arange(W)+0.5, np.arange(H)+0.5, M.astype(float), levels=[0.5], colors='#222', linewidths=1.0))
    tag('stream', stream(a2, U, V, dens=4, lw=0.8, step=5))
    tag('jets', jets(a2, mon, lw=5))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa3c_{name}_overlay')
    f2.savefig(f'ioaa_plate3c_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rgba = CM_E(NM_E(V100)); rgba[..., 3] = 0.7
tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
tag('potential', a2.contour(np.arange(W)+0.5, np.arange(H)+0.5, ndi.binary_closing(ONM | OFFM, iterations=2).astype(float), levels=[0.5], colors='#c0392b', linewidths=1.2))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa3c_wind100_overlay')
f2.savefig('ioaa_plate3c_wind100_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
