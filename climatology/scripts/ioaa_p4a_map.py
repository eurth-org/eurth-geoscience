"""IOAA Climate Atlas of Eurth, Plate 4a: sea surface temperature (annual mean, February, August, anomaly from the latitude mean) (1991-2020 normals)."""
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
SD = np.load('ioaa_sst.npz'); SJS = json.load(open('ioaa_sst.json')); ST = SJS['stats']
SA, SF, SG, AN = (SD[k].astype(np.float32) for k in ('ann', 'feb', 'aug', 'anom'))
H, W = SA.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_T = np.arange(-2, 33, 2)
tc = ['#2b0a3d', '#3a3fa6', '#2e5cbf', '#3b7fd1', '#5aa0dd', '#86bfe6', '#b5dbef', '#dceff6', '#f6f2c4', '#fbe08d',
      '#fbc35c', '#f6a03e', '#ee7a2f', '#de5326', '#c6311f', '#a3171c', '#7c0b1d']
CM_T = ListedColormap(tc); NM_T = BoundaryNorm(LEV_T, CM_T.N)
LEV_A = np.arange(-7.5, 8, 1)                 # fourth review X4: a band centred on zero, so the zero line is no band edge
CM_A = ListedColormap(LinearSegmentedColormap.from_list('a', ['#053061', '#2166ac', '#4393c3', '#92c5de', '#d1e5f0', '#f7f7f7',
                       '#fddbc7', '#f4a582', '#d6604d', '#b2182b', '#67001f'])(np.linspace(0, 1, len(LEV_A) - 1)))
NM_A = BoundaryNorm(LEV_A, CM_A.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 4a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sea temperature and currents, sheet 1 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
_, (_iy, _ix) = ndi.distance_transform_edt(~np.isfinite(SA), return_indices=True)
def filled(F): return F[_iy, _ix]                                       # land filled with the nearest sea, for contouring
landimg = np.zeros((H, W, 4), np.float32); landimg[LAND] = (0.85, 0.83, 0.78, 1.0)
from PIL import Image as _I
_c = np.asarray(_I.open('ioaa_current_chart.png').convert('RGB')).astype(int)
_c = cv2.resize(_c.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST).astype(int)
_r, _g, _b = _c[..., 0], _c[..., 1], _c[..., 2]
_bg = (np.abs(_c - [219, 227, 236]).sum(2) < 14)
_landc = (_r > 200) & (_g > 120) & (_r - _b > 40)
_white = (_r > 240) & (_g > 240) & (_b > 240)
CHART = np.zeros((H, W, 4), np.float32); _m = ~_bg & ~_landc & ~_white
CHART[_m, :3] = _c[_m]/255.0; CHART[_m, 3] = 0.95
def sst_panel(ax, F, P, bold=26.5, labels=True):
    tag(P+'fill', ax.imshow(F, extent=(0, W, H, 0), cmap=CM_T, norm=NM_T, interpolation='nearest', zorder=1))
    Ff = filled(F)
    if labels:
        iso(ax, Ff, np.arange(-2, 33, 2), bold=None)
    else:
        Fs = cv2.resize(ndi.gaussian_filter(Ff, 3), (W//2, H//2), interpolation=cv2.INTER_AREA)
        tag(P+'iso', ax.contour(np.linspace(0, W, W//2), np.linspace(0, H, H//2), Fs, levels=np.arange(-2, 33, 4), colors='#262626', linewidths=0.3, alpha=0.7, zorder=5))
    Fs = cv2.resize(ndi.gaussian_filter(Ff, 3), (W//2, H//2), interpolation=cv2.INTER_AREA)
    tag(P+'iso265', ax.contour(np.linspace(0, W, W//2), np.linspace(0, H, H//2), Fs, levels=[bold], colors='#ffffff', linewidths=1.6, zorder=5.5,
                               path_effects=[pe.withStroke(linewidth=2.6, foreground='#7c0b1d')]))
    tag(P+'land', ax.imshow(landimg, extent=(0, W, H, 0), interpolation='nearest', zorder=5.8))
# ---------- maps ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH]); sst_panel(ax, SA, 'A_'); frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. ANNUAL MEAN SEA SURFACE TEMPERATURE", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "isotherms every 2 °C; white: 26.5 °C (tropical cyclone threshold)", fontsize=8, color='#555', va='bottom', ha='right')
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(AN, extent=(0, W, H, 0), cmap=CM_A, norm=NM_A, interpolation='nearest', zorder=1))
tag('B_land', ax.imshow(landimg, extent=(0, W, H, 0), interpolation='nearest', zorder=2))
frame(ax)
tag('B_chart', ax.imshow(CHART, extent=(0, W, H, 0), interpolation='nearest', zorder=7))
fig.text(0.515, 0.575+MH+0.012, "B. ANOMALY FROM THE LATITUDE MEAN AND CURRENTS", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "annual SST minus the mean of the seas at the same latitude; currents of the IOAA current chart (red warm, blue cold)", fontsize=8, color='#555', va='bottom', ha='right')
def cbar(x0, cmap, norm, label, ticks, w=MW):
    cax = fig.add_axes([x0, 0.535, w, 0.011])
    cb = plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal', ticks=ticks, spacing='uniform')
    cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
    cax.text(0.5, -2.6, label, transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
cbar(0.030, CM_T, NM_T, "Sea surface temperature (°C); also for maps C and D", LEV_T)
cbar(0.515, CM_A, NM_A, "SST anomaly from the zonal mean of the seas (°C): positive where currents warm the sea, negative where they cool it", LEV_A)
mark('legend', fig)
# ---------- C, D: February and August ----------
cw_ = 0.285; ch = cw_*FW/FH/2
for PANEL, X, F, lab, sub in (('C_', 0.045, SF, "C. FEBRUARY", "coldest month of the northern seas, warmest of the southern"),
                              ('D_', 0.36, SG, "D. AUGUST", "warmest month of the northern seas, coldest of the southern")):
    fig.text(X, 0.455, lab, fontsize=11, fontweight='bold', color=INK)
    fig.text(X, 0.442, sub + "; isotherms every 4 °C", fontsize=8, color='#555')
    ax = fig.add_axes([X, 0.432 - ch, cw_, ch]); sst_panel(ax, F, PANEL, labels=False)
    ice = np.where(np.isfinite(F) & (F <= -1.7), 1.0, 0.0)
    yy, xx = np.mgrid[0:H, 0:W]; pat = ((xx - yy) % 12) < 2
    hi = np.zeros((H, W, 4), np.float32); hi[(ice > 0) & pat] = (1, 1, 1, 0.9)
    tag(PANEL+'ice', ax.imshow(hi, extent=(0, W, H, 0), interpolation='nearest', zorder=5.6))
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_xticks([]); ax.set_yticks([])
    tag(PANEL+'coast', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#5c5546', linewidths=0.3, zorder=6))
    for s_ in ax.spines.values(): s_.set_linewidth(0.7)
fig.text(0.045, 0.432 - ch - 0.012, "White hatching: sea at the freezing point (−1.8 °C), mostly covered by sea ice (detail in Plate 8). White line: 26.5 °C.", fontsize=7.4, color='#444')
mark('profile', fig)
# ---------- values ----------
y = 0.432 - ch - 0.035; X1 = 0.045
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, 0.645], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=w))
fig.text(X1, y + 0.002, "PLANETARY VALUES OF THE SEA SURFACE (EURTH, NORMALS 1991–2020)", fontsize=8.6, fontweight='bold', color=INK); y -= 0.016
rule()
R1 = [("Mean SST, all seas (Earth about 18 °C)", f"{ST['glob']:.1f} °C"), ("Mean SST, 60° S – 60° N (Earth about 20 °C)", f"{ST['glob_6060']:.1f} °C"),
      ("Mean SST, February / August", f"{ST['feb']:.1f} / {ST['aug']:.1f} °C"), ("Warmest annual mean (equatorial warm pool)", f"{ST['max_ann']:.1f} °C, {ll(*ST['max_ann_at'])}")]
R2 = [("Seas at 26.5 °C or more, annual mean", f"{ST['a265_ann']:.0f} million km² ({100*ST['a265_ann']/ST['ocean_area']:.0f} %)"),
      ("Seas at 26.5 °C or more, February / August", f"{ST['a265_feb']:.0f} / {ST['a265_aug']:.0f} million km²"),
      ("Seas at the freezing point, February / August", f"{ST['freezing_feb']:.0f} / {ST['freezing_aug']:.0f} million km²"),
      ("Largest anomalies from the latitude mean", f"+{ST['anom_max']:.1f} / {ST['anom_min']:.1f} °C")]
y0 = y
for k, (t, v) in enumerate(R1):
    fig.text(X1, y, t, fontsize=7.8, color=INK); fig.text(0.33, y, v, fontsize=7.8, color=INK, fontweight='bold', ha='right'); y -= 0.0140
y = y0
for k, (t, v) in enumerate(R2):
    fig.text(0.36, y, t, fontsize=7.8, color=INK); fig.text(0.645, y, v, fontsize=7.8, color=INK, fontweight='bold', ha='right'); y -= 0.0140
rule()
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "SEA TEMPERATURE", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 4a. Sea Surface Temperature\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. SST = air temperature over the sea of\n"
         "Plate 1 + the air-sea difference (+0.6 to +1.8 °C, largest in winter) + the currents of the IOAA chart,\n"
         "checked against the wind-driven gyres (Plate 4b): warm +2.5 °C on their axis, cold −2 to −3.5 °C (more\n"
         "in summer), over about 300 km; floored at −1.8 °C, the freezing point of sea water. February and August\n"
         "are the coldest and warmest months of the sea, a month after the air. The 26.5 °C isotherm bounds the\n"
         "seas warm enough for tropical cyclones (Plate 10). Plates 4b (currents) and 4c complete the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Gray-Tanaka, W.M., 1968, Global view of the origin of tropical disturbances and storms:\n   Monthly Weather Review of Ionio, v. 96, p. 669–700.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 4a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa4a_sheet')
fig.savefig('ioaa_plate4a_sst.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, F in (('ann', SA), ('feb', SF), ('aug', SG), ('anom', AN)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    if name == 'anom':
        rgba = CM_A(NM_A(np.nan_to_num(F))); rgba[..., 3] = np.where(np.isfinite(F), 0.7, 0)
        tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
        tag('chart', a2.imshow(CHART, extent=(0, W, H, 0), interpolation='nearest'))
    else:
        rgba = CM_T(NM_T(np.nan_to_num(F))); rgba[..., 3] = np.where(np.isfinite(F), 0.7, 0)
        tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
        Ff = filled(F); Fs = ndi.gaussian_filter(Ff, 1.5); xx, yy = np.arange(W)+0.5, np.arange(H)+0.5
        Fm = np.where(LAND, np.nan, Fs)
        cs = a2.contour(xx, yy, Fm, levels=np.arange(-2, 33, 2), colors='#262626', linewidths=0.6, alpha=0.8); tag('iso', cs)
        tag('labels', a2.clabel(cs, fmt='%d', fontsize=7, inline=True))
        tag('bold', a2.contour(xx, yy, Fm, levels=[26.5], colors='#ffffff', linewidths=2.0))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa4a_{name}_overlay')
    f2.savefig(f'ioaa_plate4a_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
