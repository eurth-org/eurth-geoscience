"""IOAA Climate Atlas of Eurth, Plate 1c: temperature extremes (mean daily maximum of the warmest month, mean daily minimum of the coldest month) (1991-2020 normals)."""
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
TW = T['warm'].astype(np.float32); TC = T['cold'].astype(np.float32)
H, W = TW.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_T = np.arange(-90, 56, 5)
tc = ['#2b0a3d', '#3d1460', '#4a2386', '#3a3fa6', '#2e5cbf', '#3b7fd1', '#5aa0dd', '#86bfe6', '#b5dbef', '#dceff6',
      '#f6f2c4', '#fbe08d', '#fbc35c', '#f6a03e', '#ee7a2f', '#de5326', '#c6311f', '#a3171c', '#7c0b1d', '#560720']
_cold = LinearSegmentedColormap.from_list('c', ['#0d0414', '#1c0729'] + tc[:10])(np.linspace(0, 1, 18))
_warm = LinearSegmentedColormap.from_list('w', tc[10:] + ['#3a0412', '#1f0208'])(np.linspace(0, 1, 11))
CM_T = ListedColormap(np.vstack([_cold, _warm])); NM_T = BoundaryNorm(LEV_T, CM_T.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 1c", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Temperature, sheet 3 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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


# ---------- diurnal range and extremes ----------
K = cv2.resize(np.load('cls2.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
ELV = np.load('ioaa_elev.npy').astype(np.float32); ELV = np.where(LAND, ELV, 0)
DTRC = {'Af': 8, 'Am': 8.5, 'Aw/As': 11, 'BWh': 16, 'BSh': 14, 'BWk': 16, 'BSk': 13, 'Cfa': 9, 'Cfb': 8, 'Cfc': 6,
        'Csa': 12, 'Csb': 11, 'Csc': 9, 'Cwa': 10, 'Cwb': 12, 'Cwc': 11, 'Dfa': 11, 'Dfb': 10, 'Dfc': 9, 'Dfd': 9,
        'Dsa': 13, 'Dsb': 12, 'Dsc': 11, 'Dsd': 11, 'Dwa': 11, 'Dwb': 11, 'Dwc': 10, 'Dwd': 10, 'ET': 7, 'EF': 9}
exec(open('classes.py').read())
lut = np.full(64, 1.5, np.float32)
for c in C: lut[IDX[c[0]]] = DTRC[c[0]]
D0 = np.where(LAND & (K >= 0), lut[np.clip(K, 0, 63)], 10.0).astype(np.float32)
dsea = ndi.distance_transform_edt(LAND)*10.0                                   # km
coast = 1 - np.exp(-dsea/60.0)
D0 = 1.5 + (D0 - 1.5)*coast + np.where(LAND, 0.8*np.minimum(ELV, 4000)/1000, 0)
D0 = np.where(LAND, D0, 1.5).astype(np.float32)
latc = 90 - (np.arange(H)+0.5)*180/H; alat = np.abs(latc)[:, None]*np.ones((1, W))
night = np.clip((alat - 60)/20, 0, 1)                                          # polar night in the coldest month
DW = D0*(1 + 0.1*(K >= 3)*(K <= 6))                                            # dry summers: clearer skies
DC = D0*(1 - 0.55*night)
TMAX = TW + DW/2; TMIN = TC - DC/2
cont = np.where(LAND, coast, 0.15)
E_HOT = np.where(LAND, 4.0 + 3.0*coast + 3.0*np.exp(-((alat-45)/18)**2)*coast, 2.5)
E_COLD = 4.0 + np.where(LAND, 22.0*np.exp(-((alat-55)/20)**2)*coast + 10.0*night, 3.0)
AMAX = TMAX + E_HOT; AMIN = TMIN - E_COLD
# ---------- statistics ----------
wgt = np.cos(np.radians(latc))[:, None]*np.ones((1, W)); L = LAND.astype(float)
def mean(F, m): w = wgt*m; return float((F*w).sum()/w.sum())
def frac(cond): return 100*float((wgt*L*cond).sum()/(wgt*L).sum())
def ll(i, j): return f"{abs(latc[i]):.0f}°{'N' if latc[i] > 0 else 'S'}, {abs(-180+(j+0.5)*360/W):.0f}°{'W' if j < W/2 else 'E'}"
def arg(F, f): return np.unravel_index(f(np.where(LAND, F, np.nan)), F.shape)
NH = (latc > 0)[:, None]*np.ones((1, W))
EX = {'tmax': arg(TMAX, np.nanargmax), 'tmin': arg(TMIN, np.nanargmin), 'amax': arg(AMAX, np.nanargmax), 'amin': arg(AMIN, np.nanargmin)}
ST = {'tmax_land': mean(TMAX, L), 'tmin_land': mean(TMIN, L), 'dtr_land': mean(D0, L), 'dtr_ocean': mean(D0, 1-L),
      'f40': frac(TMAX >= 40), 'f35': frac(TMAX >= 35), 'ffrost': frac(TMIN < 0), 'f_nofrost': frac(TMIN >= 0), 'f40c': frac(TMIN <= -40)}
json.dump({'stats': ST, 'extremes': {k: [float({'tmax': TMAX, 'tmin': TMIN, 'amax': AMAX, 'amin': AMIN}[k][v]), ll(*v)] for k, v in EX.items()}},
          open('ioaa_p1c_stats.json', 'w'), indent=1)
print({k: round(v, 1) for k, v in ST.items()}); print({k: (round(float({'tmax': TMAX, 'tmin': TMIN, 'amax': AMAX, 'amin': AMIN}[k][v]), 1), ll(*v)) for k, v in EX.items()})
np.savez_compressed('ioaa_t_ext.npz', tmax=TMAX.astype(np.float16), tmin=TMIN.astype(np.float16), amax=AMAX.astype(np.float16), amin=AMIN.astype(np.float16))
# ---------- maps ----------
for PANEL, X, F, lab, sub in (('A_', 0.030, TMAX, "A. MEAN DAILY MAXIMUM OF THE WARMEST MONTH", "July in most of the north, January in most of the south"),
                              ('B_', 0.515, TMIN, "B. MEAN DAILY MINIMUM OF THE COLDEST MONTH", "January in most of the north, July in most of the south")):
    ax = fig.add_axes([X, 0.575, MW, MH])
    tag(PANEL+'fill', ax.imshow(F, extent=(0, W, H, 0), cmap=CM_T, norm=NM_T, interpolation='nearest', zorder=1))
    iso(ax, F, np.arange(-90, 56, 5), bold=40 if PANEL == 'A_' else 0); frame(ax)
    fig.text(X, 0.575+MH+0.012, lab, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(X+MW, 0.575+MH+0.012, sub+"; isotherms every 5 °C, " + ("40 °C" if PANEL == 'A_' else "0 °C") + " in bold", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.20, 0.535, 0.60, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_T, cmap=CM_T), cax=cax, orientation='horizontal', ticks=LEV_T[::2], spacing='uniform')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Surface air temperature (°C), at the height of the land surface; same scale on both maps",
         transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
mark('legend', fig)
# ---------- latitude profile ----------
PR = fig.add_axes([0.045, 0.135, 0.27, 0.30])
import warnings; warnings.filterwarnings('ignore')
BW = 20                                                   # 2-degree latitude bands
bl, bm = [], {k: [] for k in ('mx', 'mn', 'hi', 'lo', 'ahi', 'alo')}
for r0 in range(0, H, BW):
    m = LAND[r0:r0+BW]
    if m.sum() < 200: continue
    bl.append(latc[r0:r0+BW].mean())
    a_, b_, A_, B_ = TMAX[r0:r0+BW][m], TMIN[r0:r0+BW][m], AMAX[r0:r0+BW][m], AMIN[r0:r0+BW][m]
    bm['mx'].append(a_.mean()); bm['mn'].append(b_.mean()); bm['hi'].append(np.percentile(a_, 99.5)); bm['lo'].append(np.percentile(b_, 0.5))
    bm['ahi'].append(np.percentile(A_, 99.9)); bm['alo'].append(np.percentile(B_, 0.1))
bl = np.array(bl); bm = {k: np.array(v) for k, v in bm.items()}
PR.fill_betweenx(bl, bm['alo'], bm['ahi'], color='#eee4e0', lw=0, label='Range of the estimated absolute extremes')
PR.plot(bm['hi'], bl, color='#7c0b1d', lw=1.0, label='Highest mean daily maximum')
PR.plot(bm['mx'], bl, color='#c6311f', lw=2.0, label='Mean daily maximum, warmest month')
PR.plot(bm['mn'], bl, color='#2e5cbf', lw=2.0, label='Mean daily minimum, coldest month')
PR.plot(bm['lo'], bl, color='#3d1460', lw=1.0, label='Lowest mean daily minimum')
PR.set_ylim(-90, 90); PR.set_xlim(-110, 65); PR.set_yticks(range(-90, 91, 30))
PR.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8)
PR.tick_params(labelsize=8); PR.grid(color='#ddd', lw=0.5); PR.axvline(0, color='#555', lw=0.6)
PR.set_xlabel("Temperature (°C), land only", fontsize=8.5)
PR.legend(fontsize=7.2, loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False)
fig.text(0.045, 0.455, "C. EXTREMES BY LATITUDE", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Land areas, by 2° latitude band; highest and lowest values are the 99.5th and 0.5th percentiles", fontsize=8, color='#555')
mark('profile', fig)
# ---------- planetary values ----------
X1 = 0.36; y = 0.455; c1 = X1+0.20
fig.text(X1, y, "D. PLANETARY VALUES", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Eurth, normals 1991–2020; land areas unless stated", fontsize=8, color='#555'); y -= 0.018
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=w))
rule()
y -= 0.006
for t, v in (("Mean daily maximum of the warmest month", f"{ST['tmax_land']:.1f} °C"), ("Mean daily minimum of the coldest month", f"{ST['tmin_land']:.1f} °C"),
             ("Mean diurnal range, land / ocean", f"{ST['dtr_land']:.1f} / {ST['dtr_ocean']:.1f} °C"),
             ("Land with warmest-month maximum ≥ 35 °C", f"{ST['f35']:.0f} %"), ("Land with warmest-month maximum ≥ 40 °C", f"{ST['f40']:.0f} %"),
             ("Land free of frost in the coldest month (minimum ≥ 0 °C)", f"{ST['f_nofrost']:.0f} %"),
             ("Land with coldest-month minimum ≤ −40 °C", f"{ST['f40c']:.0f} %")):
    fig.text(X1, y, t, fontsize=8.6, color=INK); fig.text(X1+0.30, y, v, fontsize=8.6, color=INK, fontweight='bold', ha='right'); y -= 0.0165
rule(); y -= 0.010
fig.text(X1, y, "EXTREME PLACES", fontsize=8.2, fontweight='bold', color=INK); y -= 0.016
for t, key, F, colr in (("Highest mean daily maximum", 'tmax', TMAX, '#c6311f'), ("Lowest mean daily minimum", 'tmin', TMIN, '#2e5cbf'),
                        ("Estimated absolute maximum", 'amax', AMAX, '#7c0b1d'), ("Estimated absolute minimum", 'amin', AMIN, '#3d1460')):
    i, j = EX[key]
    fig.text(X1, y, t, fontsize=8.6, color=INK); fig.text(c1, y, f"{F[i, j]:.1f}", fontsize=8.6, color=colr, fontweight='bold', ha='right')
    fig.text(c1+0.012, y, ll(i, j), fontsize=8.0, color='#555'); y -= 0.0165
rule(); y -= 0.006
fig.text(X1, y, "The hottest days occur in the subtropical deserts of the northern continents, where dry air and clear skies give\n"
         "the largest diurnal ranges. The coldest nights occur on the southern ice sheet in the polar night and on the ice\n"
         "caps of the high northern mountains. Near the sea the diurnal range falls to a few degrees; the ocean surface\n"
         "never exceeds about 33 °C. Absolute extremes are estimates of the record values over the normal period.", fontsize=7.4, color='#444', va='top', linespacing=1.35)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "TEMPERATURE", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 1c. Extremes\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Monthly means from the seasonal\n"
         "energy-balance model of Plates 1a and 1b. Daily maximum and minimum = monthly mean ± half the\n"
         "mean diurnal range, estimated from the Köppen climate class (dry climates 13–16 °C, humid tropics\n"
         "8 °C, oceans 1.5 °C), reduced near the sea, increased with altitude and reduced in the polar night.\n"
         "Absolute extremes are estimated from the mean extremes and the day-to-day variability observed\n"
         "on the Earth in each climate. Plates 1a (annual mean and range) and 1b (January and July)\n"
         "complete the temperature set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ["North-Ito, G.R., Cahalan, R.F., and Coakley, J.A., 1981, Energy balance climate models:\n   Reviews of Geophysics and Space Physics, v. 19, p. 91–121.",
           "IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.",
           "WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p."]:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0155
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 1c", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa1c_sheet')
fig.savefig('ioaa_plate1c_temperature_extremes.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, F, bold in (('tmax', TMAX, 40), ('tmin', TMIN, 0)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rgba = CM_T(NM_T(F)); rgba[..., 3] = 0.7
    tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
    Fs = cv2.resize(ndi.gaussian_filter(F, 2.5), (W//2, H//2), interpolation=cv2.INTER_AREA)
    xx, yy = np.linspace(0, W, W//2), np.linspace(0, H, H//2)
    cs = a2.contour(xx, yy, Fs, levels=np.arange(-90, 56, 5), colors='#262626', linewidths=0.6, alpha=0.8); tag('iso', cs)
    tag('labels', a2.clabel(cs, fmt='%d', fontsize=7, inline=True))
    a2.contour(xx, yy, Fs, levels=[bold], colors='#262626', linewidths=1.4)
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('bold', f2)
    export(f2, f'layers_ioaa1c_{name}_overlay')
    f2.savefig(f'ioaa_plate1c_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
