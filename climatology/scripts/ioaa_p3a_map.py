"""IOAA Climate Atlas of Eurth, Plate 3a: mean sea-level pressure in January and July, centres of action, ITCZ (1991-2020 normals)."""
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
D = np.load('ioaa_slp.npz'); PJ = D['jan'].astype(np.float32); PU = D['jul'].astype(np.float32); HI = D['high']
IJ, IU = D['itcz_jan'], D['itcz_jul']
CEN = json.load(open('ioaa_slp_centres.json'))
H, W = PJ.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_P = np.arange(976, 1041, 4)
CM_P = ListedColormap(LinearSegmentedColormap.from_list('p', ['#08306b', '#2166ac', '#4393c3', '#92c5de', '#d1e5f0', '#f7f7f7',
                       '#fddbc7', '#f4a582', '#d6604d', '#b2182b', '#67001f'])(np.linspace(0, 1, len(LEV_P) - 1)))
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 3a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Pressure and winds, sheet 1 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
grey = np.zeros((H, W, 4), np.float32); grey[HI] = (0.62, 0.62, 0.62, 1.0)
def itcz_line(ax, Y, col, lw=1.6, ls=(0, (6, 3))):
    x = np.arange(W) + 0.5; y = (90 - Y)/180*H
    return ax.plot(x, y, color=col, lw=lw, ls=ls, zorder=7, path_effects=[pe.withStroke(linewidth=lw+1.8, foreground='white')])
def centres(ax, mon, fs=6.0):
    out = []
    for c in CEN:
        if c['month'] != mon: continue
        x, y = c['j'] + 0.5, c['i'] + 0.5; colr = '#8b0000' if c['kind'] == 'High' else '#0b3c8c'
        out.append(ax.text(x, y, 'H' if c['kind'] == 'High' else 'L', fontsize=13, fontweight='bold', color=colr, ha='center', va='center', zorder=8,
                           path_effects=[pe.withStroke(linewidth=2.4, foreground='white')]))
        out.append(ax.text(x, y + 26, f"{c['name']}\n{c['p']:.0f}", fontsize=fs, color=colr, ha='center', va='top', zorder=8, linespacing=1.05,
                           fontweight='bold', path_effects=[pe.withStroke(linewidth=2.0, foreground='white')]))
    return out
# ---------- maps ----------
for PANEL, X, P, Y, mon, lab in (('A_', 0.030, PJ, IJ, 'January', "A. MEAN SEA-LEVEL PRESSURE, JANUARY"),
                                 ('B_', 0.515, PU, IU, 'July', "B. MEAN SEA-LEVEL PRESSURE, JULY")):
    ax = fig.add_axes([X, 0.575, MW, MH])
    tag(PANEL+'fill', ax.imshow(P, extent=(0, W, H, 0), cmap=CM_P, norm=NM_P, interpolation='nearest', zorder=1))
    tag(PANEL+'mask', ax.imshow(grey, extent=(0, W, H, 0), interpolation='nearest', zorder=2))
    iso(ax, P, LEV_P, bold=1012); frame(ax)
    tag(PANEL+'itcz', itcz_line(ax, Y, '#b00000'))
    tag(PANEL+'centres', centres(ax, mon))
    fig.text(X, 0.575+MH+0.012, lab, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(X+MW, 0.575+MH+0.012, "isobars every 4 hPa, 1012 hPa in bold; H, L centres of action (hPa); dashed red line: ITCZ", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.20, 0.535, 0.45, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_P, cmap=CM_P), cax=cax, orientation='horizontal', ticks=LEV_P[::2], spacing='uniform')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Mean sea-level pressure (hPa); same scale on both maps", transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
fig.add_artist(Rectangle((0.69, 0.531), 0.018, 0.016, transform=fig.transFigure, facecolor='#9e9e9e', edgecolor='#555', lw=0.5))
fig.text(0.711, 0.539, "Ground above 1500 m: reduction to sea level not meaningful", fontsize=8, color='#333', va='center')
fig.add_artist(plt.Line2D([0.69, 0.708], [0.522, 0.522], transform=fig.transFigure, color='#b00000', lw=1.6, ls=(0, (6, 3))))
fig.text(0.711, 0.522, "Intertropical Convergence Zone (ITCZ) of the month", fontsize=8, color='#333', va='center')
mark('legend', fig)
# ---------- C. ITCZ in January and July ----------
fig.text(0.045, 0.455, "C. INTERTROPICAL CONVERGENCE ZONE", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Mean position in January and July; shaded: seasonal migration (monsoon belt)", fontsize=8, color='#555')
cw = 0.27; ch = cw*FW/FH/2
CX = fig.add_axes([0.045, 0.435 - ch - 0.004, cw, ch])
CX.imshow(np.where(LAND, 1.0, np.nan), extent=(0, W, H, 0), cmap=ListedColormap(['#d9d4c7']), vmin=0, vmax=1, interpolation='nearest')
CX.set_facecolor('#eef4fa')
x = np.arange(W) + 0.5
CX.fill_between(x, (90 - IJ)/180*H, (90 - IU)/180*H, color='#f4a582', alpha=0.45, lw=0)
CX.plot(x, (90 - IJ)/180*H, color='#2166ac', lw=1.6, label='January')
CX.plot(x, (90 - IU)/180*H, color='#b2182b', lw=1.6, label='July')
CX.set_xlim(0, W); CX.set_ylim(H*0.72, H*0.28)
CX.set_yticks([(90-l)/180*H for l in (-30, -15, 0, 15, 30)]); CX.set_yticklabels(['30°S', '15°S', '0°', '15°N', '30°N'], fontsize=7)
CX.set_xticks([(l+180)/360*W for l in range(-180, 181, 60)])
CX.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 60)], fontsize=7)
CX.axhline(H/2, color='#555', lw=0.5, ls=':')
CX.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#5c5546', linewidths=0.35)
CX.legend(fontsize=7, loc='lower left', frameon=True, framealpha=0.9)
CX.set_aspect('auto')
# zonal-mean pressure
ZP = fig.add_axes([0.045, 0.085, cw, 0.125])
ZP.plot(lat, PJ.mean(1), color='#2166ac', lw=1.6, label='January'); ZP.plot(lat, PU.mean(1), color='#b2182b', lw=1.6, label='July')
ZP.set_xlim(-90, 90); ZP.set_xticks(range(-90, 91, 30)); ZP.set_xticklabels(['90°S', '60°S', '30°S', '0°', '30°N', '60°N', '90°N'], fontsize=7)
ZP.tick_params(labelsize=7); ZP.grid(color='#ddd', lw=0.5); ZP.set_ylabel('hPa', fontsize=7.5); ZP.axhline(1011, color='#777', lw=0.6, ls=':')
ZP.legend(fontsize=7, loc='lower center', frameon=False, ncol=2)
fig.text(0.045, 0.218, "Zonal mean sea-level pressure (dotted: global mean, 1011 hPa)", fontsize=8, color='#555')
mark('profile', fig)
# ---------- D. Centres of action ----------
X1 = 0.36; y = 0.455
fig.text(X1, y, "D. CENTRES OF ACTION", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Mean sea-level pressure at the centre (hPa); bold: month in which it is a closed centre", fontsize=8, color='#555'); y -= 0.018
cols = (X1, X1+0.135, X1+0.235, X1+0.275, X1+0.36)
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=w))
rule(); y -= 0.006
for xx, t, ha in ((cols[0], 'Name', 'left'), (cols[1], 'Type', 'left'), (cols[2]+0.01, 'Jan.', 'right'), (cols[3]+0.01, 'Jul.', 'right'), (cols[4], 'Position', 'right')):
    fig.text(xx, y, t, fontsize=8.2, fontweight='bold', color=INK, ha=ha)
y -= 0.012; rule(0.5); y -= 0.006
G = {}
for c in CEN: G.setdefault(c['name'], []).append(c)
order = sorted(G.items(), key=lambda kv: (kv[1][0]['kind'] != 'High', -kv[1][0]['lat']))
for nm, cs in order:
    c0 = min(cs, key=lambda c: c['p']) if cs[0]['kind'] == 'Low' else max(cs, key=lambda c: c['p'])
    i, j = c0['i'], c0['j']; mons = {c['month'] for c in cs}
    vj = [c['p'] for c in cs if c['month'] == 'January']; vu = [c['p'] for c in cs if c['month'] == 'July']
    vj = vj[0] if vj else PJ[i, j]; vu = vu[0] if vu else PU[i, j]
    colr = '#8b0000' if c0['kind'] == 'High' else '#0b3c8c'
    fig.text(cols[0], y, nm, fontsize=7.8, color=colr, fontweight='bold')
    fig.text(cols[1], y, f"{c0['kind'].lower()}, {c0['season']}", fontsize=7.2, color='#333')
    fig.text(cols[2]+0.01, y, f"{vj:.0f}", fontsize=7.8, color=INK, ha='right', fontweight='bold' if 'January' in mons else 'normal')
    fig.text(cols[3]+0.01, y, f"{vu:.0f}", fontsize=7.8, color=INK, ha='right', fontweight='bold' if 'July' in mons else 'normal')
    fig.text(cols[4], y, ll(c0['lat'], c0['lon']), fontsize=7.4, color='#555', ha='right'); y -= 0.0128
rule(); y -= 0.006
fig.text(X1, y, "Names follow the nearest sea or land, as for the Earth's Azores High or Siberian High. In January cold\n"
         "anticyclones cover the interiors of the northern continents and the subpolar lows deepen over the northern\n"
         "seas; in July the continents turn into heat lows and the subtropical highs of the oceans strengthen.\n"
         "The Antargis Circumpolar Trough surrounds the southern ice sheet all year. The ITCZ follows the sun:\n"
         f"mean latitude {abs(IJ.mean()):.1f}°{'S' if IJ.mean() < 0 else 'N'} in January and {abs(IU.mean()):.1f}°{'N' if IU.mean() > 0 else 'S'} in July, up to {IU.max():.0f}°N over the heat lows of the northern continents.",
         fontsize=7.2, color='#444', va='top', linespacing=1.35)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "PRESSURE AND WINDS", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 3a. Sea-Level Pressure and the ITCZ\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Diagnostic pressure model: zonal-mean\n"
         "sea-level pressure of the Earth for the month (Hadley, Ferrel and polar cells), plus a thermal term\n"
         "from the large-scale temperature anomalies of Plate 1 reduced to sea level (cold continents in winter\n"
         "build highs, hot continents in summer heat lows) and the oceanic subtropical highs and subpolar lows.\n"
         "Global mean 1011 hPa. Over ground above 1500 m the reduction to sea level is not meaningful (grey).\n"
         "ITCZ: trough of lowest pressure within 22° of the equator, away from desert heat lows.\n"
         "Plates 3b (surface winds) and 3c (upper atmosphere and wind energy) complete the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Hoskins-Ueda, B.J., and Caroli, D.J., 1981, The steady linear response of a spherical\n   atmosphere to thermal and orographic forcing: Ionian Journal of the Atmospheric\n   Sciences, v. 38, p. 1179–1196.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 3a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa3a_sheet')
fig.savefig('ioaa_plate3a_pressure_itcz.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, P, Y, mon in (('jan', PJ, IJ, 'January'), ('jul', PU, IU, 'July')):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rgba = CM_P(NM_P(P)); rgba[..., 3] = 0.7; rgba[HI] = (0.62, 0.62, 0.62, 0.55)
    tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
    Fs = ndi.gaussian_filter(P, 1.5); xx, yy = np.arange(W)+0.5, np.arange(H)+0.5
    cs = a2.contour(xx, yy, Fs, levels=LEV_P, colors='#262626', linewidths=0.7, alpha=0.85); tag('iso', cs)
    tag('labels', a2.clabel(cs, fmt='%d', fontsize=7, inline=True))
    tag('bold', a2.contour(xx, yy, Fs, levels=[1012], colors='#262626', linewidths=1.5))
    tag('itcz', itcz_line(a2, Y, '#b00000', lw=3.0))
    tag('centres', centres(a2, mon, fs=8))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa3a_{name}_overlay')
    f2.savefig(f'ioaa_plate3a_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
