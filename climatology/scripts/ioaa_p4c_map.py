"""IOAA Climate Atlas of Eurth, Plate 4c: deep circulation, salinity and fisheries (1991-2020 normals)."""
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
DD = np.load('ioaa_deep.npz'); DJ = json.load(open('ioaa_deep.json')); DST = DJ['stats']
DEP, SSS, NPP = DD['depth'].astype(np.float32), DD['sss'].astype(np.float32), DD['npp'].astype(np.float32)
H, W = SA.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_S = np.array([30, 32, 33, 33.5, 34, 34.5, 35, 35.5, 36, 36.5, 37, 38, 41])
CM_S = ListedColormap(LinearSegmentedColormap.from_list('s', ['#2c7fb8', '#7fcdbb', '#edf8b1', '#fed976', '#fd8d3c', '#e31a1c', '#800026'])(np.linspace(0, 1, len(LEV_S) - 1)))
NM_S = BoundaryNorm(LEV_S, CM_S.N)
LEV_D = np.array([0, 200, 1000, 2000, 3000, 4000, 5000, 6000])
CM_D = ListedColormap(['#e8f1f8', '#c6dbef', '#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c'])
NM_D = BoundaryNorm(LEV_D, CM_D.N)
LEV_N = np.array([0, 50, 100, 150, 250, 400, 2000])
CM_N = ListedColormap(['#f3f0e6', '#d9ead3', '#a8d5a2', '#69b36b', '#2e8b57', '#0f5132'])
NM_N = BoundaryNorm(LEV_N, CM_N.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 4c", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sea temperature and currents, sheet 3 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
landimg = np.zeros((H, W, 4), np.float32); landimg[LAND] = (0.85, 0.83, 0.78, 1.0)
_, (_iy, _ix) = ndi.distance_transform_edt(~np.isfinite(SSS), return_indices=True)
def filled(F): return F[_iy, _ix]
def sources(ax, fs=6.5, ms=9):
    out = []
    for k, s_ in enumerate(DJ['sources'], 1):
        c = '#5e2a84' if s_['kind'] == 'bottom' else '#08306b'
        out += ax.plot(s_['j'], s_['i'], marker='o', ms=ms, mfc=c, mec='white', mew=1.0, zorder=9)
        out.append(ax.text(s_['j'], s_['i'], chr(64 + k), fontsize=fs, color='white', ha='center', va='center', fontweight='bold', zorder=10))
    return out
def paths(ax, lw=1.6):
    out = []
    for p in DJ['paths']:
        P = np.array(p['path'], float); y, x = P[:, 0], P[:, 1]
        br = np.nonzero(np.abs(np.diff(x)) > W/2)[0] + 1
        for seg in np.split(np.arange(len(x)), br):
            if len(seg) < 3: continue
            xs, ys = ndi.gaussian_filter1d(x[seg], 2), ndi.gaussian_filter1d(y[seg], 2)
            out += ax.plot(xs, ys, color='#08306b', lw=lw, ls=(0, (4, 2)), zorder=8, path_effects=[pe.withStroke(linewidth=lw+1.4, foreground='white')])
            if len(seg) > 12:
                q = len(seg)//2
                out.append(ax.annotate('', xy=(xs[q+3], ys[q+3]), xytext=(xs[q], ys[q]), arrowprops=dict(arrowstyle='-|>', color='#08306b', lw=lw*0.7, mutation_scale=10), zorder=9))
    return out
def grounds(ax, fs=6.0):
    out = []
    for k, g in enumerate(DJ['grounds'], 1):
        out.append(ax.text(g['j'], g['i'], str(k), fontsize=fs, fontweight='bold', color='white', ha='center', va='center', zorder=9,
                           bbox=dict(boxstyle='round,pad=0.2', fc='#d35400', ec='white', lw=0.6)))
    return out
# ---------- A. salinity ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(SSS, extent=(0, W, H, 0), cmap=CM_S, norm=NM_S, interpolation='nearest', zorder=1))
iso(ax, filled(SSS), [32, 33, 34, 35, 36, 37, 38], bold=35)
tag('A_land', ax.imshow(landimg, extent=(0, W, H, 0), interpolation='nearest', zorder=5.8))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. SEA SURFACE SALINITY", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "annual mean, practical salinity units (g/kg); isohalines every 1, 35 in bold", fontsize=8, color='#555', va='bottom', ha='right')
# ---------- B. deep circulation ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(np.where(LAND, np.nan, DEP), extent=(0, W, H, 0), cmap=CM_D, norm=NM_D, interpolation='nearest', zorder=1))
tag('B_land', ax.imshow(landimg, extent=(0, W, H, 0), interpolation='nearest', zorder=2))
frame(ax)
tag('B_paths', paths(ax)); tag('B_sources', sources(ax))
fig.text(0.515, 0.575+MH+0.012, "B. DEEP CIRCULATION", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "sources of deep and bottom water (letters: Table D); dashed: deep western boundary currents (schematic); colour: depth of the ocean", fontsize=8, color='#555', va='bottom', ha='right')
def cbar(x0, cmap, norm, label, ticks, w, labels=None):
    cax = fig.add_axes([x0, 0.535, w, 0.011])
    cb = plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal', ticks=ticks, spacing='uniform')
    cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
    if labels: cb.ax.set_xticklabels(labels)
    cax.text(0.5, -2.6, label, transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
cbar(0.030, CM_S, NM_S, "Sea surface salinity", LEV_S[:-1], 0.30, [f"{v:g}" for v in LEV_S[:-1]])
cbar(0.515, CM_D, NM_D, "Depth of the ocean (m)", LEV_D[:-1], 0.24)
lx, ly = 0.78, 0.548
for t, c, kind in (("Source of bottom water (freezing shelf)", '#5e2a84', 'o'), ("Source of deep water (open-ocean convection)", '#08306b', 'o'),
                   ("Deep western boundary current", '#08306b', 'l')):
    if kind == 'o': fig.add_artist(plt.Line2D([lx+0.008], [ly], transform=fig.transFigure, marker='o', ms=8, mfc=c, mec='white', ls=''))
    else: fig.add_artist(plt.Line2D([lx, lx+0.018], [ly, ly], transform=fig.transFigure, color=c, lw=1.6, ls=(0, (4, 2))))
    fig.text(lx+0.023, ly, t, fontsize=8, color='#333', va='center'); ly -= 0.013
mark('legend', fig)
# ---------- C. fisheries ----------
fig.text(0.045, 0.455, "C. PRIMARY PRODUCTION AND FISHING GROUNDS", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Index of primary production (g C/m²/yr); numbers: main fishing grounds (Table D)", fontsize=8, color='#555')
cw_ = 0.285; ch = cw_*FW/FH/2
CX = fig.add_axes([0.045, 0.432 - ch, cw_, ch])
CX.imshow(NPP, extent=(0, W, H, 0), cmap=CM_N, norm=NM_N, interpolation='nearest')
CX.imshow(landimg, extent=(0, W, H, 0), interpolation='nearest')
CX.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#5c5546', linewidths=0.3)
grounds(CX, fs=5.5)
CX.set_xlim(0, W); CX.set_ylim(H, 0); CX.set_xticks([]); CX.set_yticks([])
for s_ in CX.spines.values(): s_.set_linewidth(0.7)
cax = fig.add_axes([0.045, 0.432 - ch - 0.020, cw_*0.75, 0.008])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_N, cmap=CM_N), cax=cax, orientation='horizontal', ticks=LEV_N[:-1], spacing='uniform')
cb.ax.tick_params(labelsize=6.5, length=2); cb.outline.set_linewidth(0.5)
fig.text(0.045 + cw_*0.77, 0.432 - ch - 0.016, "g C/m²/yr", fontsize=7, color='#333', va='center')
y = 0.432 - ch - 0.042
fig.add_artist(plt.Line2D([0.045, 0.33], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.8))
for t, v in (("Mean depth of the ocean / shelves (< 200 m)", f"{DST['mean_depth']:,.0f} m / {DST['shelf_mkm2']:.0f} million km²"),
             ("Sea surface salinity: mean / lowest open sea / highest", f"{DST['sss_mean']:.1f} / {DST['sss_open_min']:.1f} / {DST['sss_max']:.1f}"),
             ("Marine catch (scaled to the Earth, FAO-Ionio 2022)", f"{DST['catch_mt']:.1f} Mt/yr"),
             ("of which outside national zones", f"{DST['high_seas_mt']:.1f} Mt ({100 - DST['catch_in_zones_pct']:.0f} %)")):
    fig.text(0.045, y, t, fontsize=7.3, color=INK); fig.text(0.33, y, v, fontsize=7.3, color=INK, fontweight='bold', ha='right'); y -= 0.0122
fig.add_artist(plt.Line2D([0.045, 0.33], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.8))
mark('profile', fig)
# ---------- D. tables ----------
X1 = 0.36; y = 0.455
fig.text(X1, y, "D. WATER MASSES AND FISHERIES", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Sources of deep water (winter surface values); main fishing grounds and catch by nation", fontsize=8, color='#555'); y -= 0.018
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=w))
rule(); y -= 0.006
hd = ((X1, 'Source', 'left'), (X1+0.17, 'Position', 'left'), (X1+0.255, 'σ', 'right'), (X1+0.29, 'S', 'right'), (X1+0.32, 'T °C', 'right'), (X1+0.36, '10⁶ km²', 'right'))
for xx, t, ha in hd: fig.text(xx, y, t, fontsize=7.4, fontweight='bold', color=INK, ha=ha)
y -= 0.012; rule(0.5); y -= 0.002
for k, s_ in enumerate(DJ['sources'], 1):
    c = '#5e2a84' if s_['kind'] == 'bottom' else '#08306b'
    fig.text(X1, y, f"{chr(64+k)}  {s_['name']}", fontsize=7.0, color=c, fontweight='bold')
    fig.text(X1+0.17, y, ll(s_['lat'], s_['lon']), fontsize=6.8, color='#555')
    for xx, v in ((X1+0.255, f"{s_['sigma']:.2f}"), (X1+0.29, f"{s_['sss']:.1f}"), (X1+0.32, f"{s_['sst']:.1f}"), (X1+0.36, f"{s_['area_km2']/1e6:.2f}")):
        fig.text(xx, y, v, fontsize=7.0, color=INK, ha='right')
    y -= 0.0102
rule(); y -= 0.008
y0 = y
fig.text(X1, y, 'Fishing ground', fontsize=7.4, fontweight='bold', color=INK); fig.text(X1+0.17, y, 'Mt/yr', fontsize=7.4, fontweight='bold', color=INK, ha='right')
fig.text(X1+0.19, y, 'Nation', fontsize=7.4, fontweight='bold', color=INK); fig.text(X1+0.36, y, 'Mt/yr', fontsize=7.4, fontweight='bold', color=INK, ha='right')
y -= 0.012; rule(0.5); y -= 0.002; y1 = y
for k, g in enumerate(DJ['grounds'], 1):
    fig.text(X1, y, f"{k}", fontsize=7.0, color='#d35400', fontweight='bold'); fig.text(X1+0.012, y, f"{g['name']} ({g['type']})", fontsize=6.9, color=INK)
    fig.text(X1+0.17, y, f"{g['catch_mt']:.1f}", fontsize=7.0, color=INK, ha='right'); y -= 0.0102
y = y1
for d in DJ['nations'][:10]:
    fig.text(X1+0.19, y, d['nation'], fontsize=6.9, color=INK); fig.text(X1+0.36, y, f"{d['catch_mt']:.2f}", fontsize=7.0, color=INK, ha='right'); y -= 0.0102
y = min(y, y1 - 0.0102*len(DJ['grounds'])); rule(); y -= 0.006
fig.text(X1, y, "Dense water sinks where the sea is coldest and saltiest in winter and spreads toward the other hemisphere along\n"
         "the western sides of the deep basins. Fisheries follow production: upwelling coasts, wide shelves and fronts.\n"
         "Catch by national zone (370 km); unclaimed coasts and the high seas are outside the national zones.",
         fontsize=6.8, color='#444', va='top', linespacing=1.3)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "THE DEEP OCEAN", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 4c. Deep Circulation, Salinity and Fisheries\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Depth from the age of the ocean floor\n"
         "(SIM 2026–5; Stellini and Seki, 1992) and shelves on continental crust. Salinity: evaporation under the\n"
         "subtropical highs, rain of the ITCZ and storm tracks, river water, ice melt, warm currents and enclosed\n"
         "seas (Plates 3–4); mean 34.7 as on the Earth. Deep water where the winter surface density exceeds\n"
         "1027.75 kg/m³ over deep water, and on freezing shelves (brine); pathways along the western sides of\n"
         "the basins below 3000 m. Production index and catch scaled to the Earth (140 g C/m²/yr; 79.7 Mt, FAO).")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['FAO-Ionio, 2024, The State of World Fisheries and Aquaculture 2024: Ionio, Food and\n   Agriculture Organization of Ionio, 264 p.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 4c", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa4c_sheet')
fig.savefig('ioaa_plate4c_deep_salinity_fisheries.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = CM_S(NM_S(np.nan_to_num(SSS, nan=34))); rg[..., 3] = np.where(LAND, 0, 0.7)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
Fs = ndi.gaussian_filter(filled(SSS), 1.5); Fm = np.where(LAND, np.nan, Fs); xx, yy = np.arange(W)+0.5, np.arange(H)+0.5
cs = a2.contour(xx, yy, Fm, levels=[32, 33, 34, 35, 36, 37, 38], colors='#262626', linewidths=0.6, alpha=0.8); tag('iso', cs)
tag('labels', a2.clabel(cs, fmt='%g', fontsize=7, inline=True))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa4c_salinity_overlay'); f2.savefig('ioaa_plate4c_salinity_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = CM_D(NM_D(np.nan_to_num(DEP))); rg[..., 3] = np.where(LAND, 0, 0.6)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
tag('paths', paths(a2, lw=3.5)); tag('sources', sources(a2, fs=11, ms=18))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa4c_deep_overlay'); f2.savefig('ioaa_plate4c_deep_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg = CM_N(NM_N(np.nan_to_num(NPP))); rg[..., 3] = np.where(LAND, 0, 0.7)
tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
tag('grounds', grounds(a2, fs=11))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa4c_fisheries_overlay'); f2.savefig('ioaa_plate4c_fisheries_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
