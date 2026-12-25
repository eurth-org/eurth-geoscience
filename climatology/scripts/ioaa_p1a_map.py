"""IOAA Climate Atlas of Eurth, Plate 1a: annual mean temperature and annual range (1991-2020 normals)."""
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
T = np.load('ioaa_t.npz'); Z = json.load(open('ioaa_t_zonal.json')); S = Z['stats']
ANN = T['ann'].astype(np.float32); RNG = (T['warm'] - T['cold']).astype(np.float32)
H, W = ANN.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_T = np.arange(-60, 41, 5)
tc = ['#2b0a3d', '#3d1460', '#4a2386', '#3a3fa6', '#2e5cbf', '#3b7fd1', '#5aa0dd', '#86bfe6', '#b5dbef', '#dceff6',
      '#f6f2c4', '#fbe08d', '#fbc35c', '#f6a03e', '#ee7a2f', '#de5326', '#c6311f', '#a3171c', '#7c0b1d', '#560720']
CM_T = ListedColormap(tc); NM_T = BoundaryNorm(LEV_T, CM_T.N)
LEV_R = np.arange(0, 61, 5)
CM_R = ListedColormap(['#f7fbf3', '#e3f1d6', '#c7e6b4', '#a3d494', '#7cc07f', '#58a873', '#3c8e6c', '#2b7466',
                       '#215b5f', '#1c4357', '#1a2d4b', '#14193a']); NM_R = BoundaryNorm(LEV_R, CM_R.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 1a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Temperature, sheet 1 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
# (a) annual mean
PANEL = 'A_'
axA = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', axA.imshow(ANN, extent=(0, W, H, 0), cmap=CM_T, norm=NM_T, interpolation='nearest', zorder=1))
iso(axA, ANN, np.arange(-60, 41, 5), bold=0)
frame(axA)
fig.text(0.030, 0.575+MH+0.012, "A. ANNUAL MEAN TEMPERATURE", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "isotherms every 5 °C; 0 °C in bold", fontsize=8, color='#555', va='bottom', ha='right')
# (b) annual range
PANEL = 'B_'
axB = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', axB.imshow(RNG, extent=(0, W, H, 0), cmap=CM_R, norm=NM_R, interpolation='nearest', zorder=1))
iso(axB, RNG, np.arange(5, 61, 5), bold=20, col='#1b1b1b')
frame(axB)
fig.text(0.515, 0.575+MH+0.012, "B. ANNUAL RANGE (CONTINENTALITY)", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "warmest minus coldest month; lines every 5 °C, 20 °C in bold", fontsize=8, color='#555', va='bottom', ha='right')
# colour bars
def cbar(x0, cmap, norm, levels, label, ticks):
    cax = fig.add_axes([x0, 0.535, MW, 0.011])
    cb = plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal', ticks=ticks, spacing='uniform')
    cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
    cax.text(0.5, -2.6, label, transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
cbar(0.030, CM_T, NM_T, LEV_T, "Annual mean surface air temperature (°C), at the height of the land surface", LEV_T[::2])
cbar(0.515, CM_R, NM_R, LEV_R, "Mean temperature of the warmest month minus that of the coldest month (°C)", LEV_R)
mark('legend', fig)
# ---------- latitude profile ----------
PR = fig.add_axes([0.045, 0.085, 0.27, 0.35])
lat = np.array(Z['lat']); ze = np.array(Z['eurth']); zl = np.array([np.nan if v is None else v for v in Z['eurth_land']])
PR.plot(Z['earth_obs'], Z['lat_obs'], color='#8a8a8a', lw=1.6, ls='--', label='Earth, observed zonal mean (1991–2020)')
PR.plot(ze, lat, color='#c6311f', lw=2.0, label='Eurth, zonal mean (land and sea)')
PR.plot(zl, lat, color='#7c0b1d', lw=0.9, alpha=0.8, label='Eurth, land only')
PR.set_ylim(-90, 90); PR.set_xlim(-60, 35); PR.set_yticks(range(-90, 91, 30))
PR.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8)
PR.tick_params(labelsize=8); PR.grid(color='#ddd', lw=0.5); PR.axvline(0, color='#555', lw=0.6)
PR.set_xlabel("Annual mean temperature (°C)", fontsize=8.5)
PR.legend(fontsize=7.4, loc='lower right', frameon=False)
fig.text(0.045, 0.455, "C. TEMPERATURE BY LATITUDE", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Zonal means of the annual mean, Eurth and Earth", fontsize=8, color='#555')
mark('profile', fig)
# ---------- planetary values ----------
X1 = 0.36; y = 0.455
fig.text(X1, y, "D. PLANETARY VALUES", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Mean surface air temperature (°C)", fontsize=8, color='#555'); y -= 0.018
fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=0.9))
for x, t in [(X1, ''), (X1+0.22, 'Eurth'), (X1+0.30, 'Earth')]:
    fig.text(x, y, t, fontsize=8.5, fontweight='bold', color=INK, ha='right' if t else 'left')
y -= 0.006; fig.add_artist(plt.Line2D([X1, X1+0.36], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.013
E = S['earth']
ROWS = [("Global mean, 1991–2020", S['ebm_glob'], E['glob']), ("Land", S['land'], E['land']), ("Ocean", S['ocean'], E['ocean']),
        ("Northern Hemisphere", S['nh'], E['nh']), ("Southern Hemisphere", S['sh'], E['sh']),
        ("Global mean, January", S['jan'], 12.4), ("Global mean, July", S['jul'], 16.2),
        ("Pre-industrial (1850–1900)", S['pre'], 13.50), ("Year 2025", S['y2025'], 14.97)]
for t, a, b in ROWS:
    fig.text(X1, y, t, fontsize=8.6, color=INK); fig.text(X1+0.22, y, f"{a:.1f}", fontsize=8.6, color='#c6311f', fontweight='bold', ha='right')
    fig.text(X1+0.30, y, f"{b:.1f}", fontsize=8.6, color='#555', ha='right'); y -= 0.0165
fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.9)); y -= 0.006
_im = np.unravel_index(np.argmin(np.where(LAND, ANN, 99)), ANN.shape)
_where = 'summits of the high northern mountains' if _im[0] < H/2 else 'top of the southern ice sheet'
fig.text(X1, y, f"Eurth extremes of the annual mean: {S['max_ann']:.1f} °C (warmest place) and {S['min_ann']:.1f} °C ({_where});\n"
         f"largest annual range {S['max_range']:.0f} °C, in the continental interiors of high northern latitudes.\n"
         f"Eurth is about {S['ebm_glob'] - E['glob']:.1f} °C warmer than the Earth: more land in the tropics and subtropics and a smaller southern ice sheet.\n"
         "Earth: observed values (Copernicus/C3S and NOAA, 1991–2020).", fontsize=7.4, color='#444', va='top', linespacing=1.35)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "TEMPERATURE", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 1a. Annual Mean and Annual Range\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ('Equirectangular projection; sphere of radius 6 371 km. Temperatures from a seasonal energy-balance\n'
         "model (2° grid) fitted to Eurth's normals, run on Eurth's geography at the 1991–2020 mean CO₂ (375 ppm);\n"
         'Eurth value = observed Earth + model difference. Downscaled to 10 km (land–sea contrast, 6.5 °C/km on\n'
         'the relief); seasons amplified inland and on coasts downwind of continents. Then, as in atlases built\n'
         'from station data, made consistent with the Köppen map of Eurth (smooth corrections, then cell by cell).\n'
         'Plates 1b (January and July) and 1c (extremes) complete the temperature set.')
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['North-Ito, G.R., Cahalan, R.F., and Coakley, J.A., 1981, Energy balance climate models:\n   Reviews of Geophysics and Space Physics, v. 19, p. 91–121.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 1a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa1a_sheet')
fig.savefig('ioaa_plate1a_temperature_annual.png', dpi=200, facecolor='white')
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, F, cm, nm, lev, bold in (('ann', ANN, CM_T, NM_T, np.arange(-60, 41, 5), 0), ('range', RNG, CM_R, NM_R, np.arange(5, 61, 5), 20)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rgba = cm(nm(F)); rgba[..., 3] = 0.7
    tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
    Fs = cv2.resize(ndi.gaussian_filter(F, 2.5), (W//2, H//2), interpolation=cv2.INTER_AREA)
    cs = a2.contour(np.linspace(0, W, W//2), np.linspace(0, H, H//2), Fs, levels=lev, colors='#262626', linewidths=0.6, alpha=0.8); tag('iso', cs)
    tag('labels', a2.clabel(cs, fmt='%d', fontsize=7, inline=True))
    a2.contour(np.linspace(0, W, W//2), np.linspace(0, H, H//2), Fs, levels=[bold], colors='#262626', linewidths=1.4)
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('bold', f2)
    export(f2, f'layers_ioaa1a_{name}_overlay')
    f2.savefig(f'ioaa_plate1a_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
