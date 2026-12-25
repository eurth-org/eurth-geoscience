"""IOAA Climate Atlas of Eurth, Plate 1b: mean temperature of January and July (1991-2020 normals)."""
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
JAN = T['jan'].astype(np.float32); JUL = T['jul'].astype(np.float32)
H, W = JAN.shape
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
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 1b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Temperature, sheet 2 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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

# ---------- statistics ----------
latc = 90 - (np.arange(H)+0.5)*180/H; wgt = np.cos(np.radians(latc))[:, None]*np.ones((1, W))
def mean(F, m=None):
    w = wgt if m is None else wgt*m
    return float((F*w).sum()/w.sum())
NHm = (latc > 0)[:, None]*np.ones((1, W)); SHm = 1-NHm; L = LAND.astype(float); O = 1-L
def ll(i, j): return f"{abs(latc[i]):.0f}°{'N' if latc[i] > 0 else 'S'}, {abs(-180+(j+0.5)*360/W):.0f}°{'W' if j < W/2 else 'E'}"
ST = {k: (mean(JAN, m), mean(JUL, m)) for k, m in (('glob', None), ('land', L), ('ocean', O), ('nh', NHm), ('sh', SHm),
                                                   ('nhl', NHm*L), ('shl', SHm*L))}
ext = {}
for nm_, F in (('jan', JAN), ('jul', JUL)):
    ext[nm_+'_max'] = np.unravel_index(np.argmax(F), F.shape); ext[nm_+'_min'] = np.unravel_index(np.argmin(F), F.shape)
json.dump({'stats': ST, 'extremes': {k: [float((JAN if k.startswith('jan') else JUL)[v]), ll(*v)] for k, v in ext.items()}},
          open('ioaa_p1b_stats.json', 'w'), indent=1)
print(ST); print({k: (round(float((JAN if k.startswith('jan') else JUL)[v]), 1), ll(*v)) for k, v in ext.items()})
# ---------- maps ----------
for PANEL, X, F, lab, sub in (('A_', 0.030, JAN, "A. JANUARY MEAN TEMPERATURE", "Northern winter, southern summer"),
                       ('B_', 0.515, JUL, "B. JULY MEAN TEMPERATURE", "Northern summer, southern winter")):
    ax = fig.add_axes([X, 0.575, MW, MH])
    tag(PANEL+'fill', ax.imshow(F, extent=(0, W, H, 0), cmap=CM_T, norm=NM_T, interpolation='nearest', zorder=1))
    iso(ax, F, np.arange(-60, 41, 5), bold=0); frame(ax)
    fig.text(X, 0.575+MH+0.012, lab, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(X+MW, 0.575+MH+0.012, sub+"; isotherms every 5 °C, 0 °C in bold", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.25, 0.535, 0.50, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_T, cmap=CM_T), cax=cax, orientation='horizontal', ticks=LEV_T[::2], spacing='uniform')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Monthly mean surface air temperature (°C), at the height of the land surface; same scale on both maps",
         transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
mark('legend', fig)
# ---------- latitude profile ----------
PR = fig.add_axes([0.045, 0.085, 0.27, 0.35])
zj = (JAN*1).mean(1); zu = JUL.mean(1)
Lr = LAND.sum(1); zjl = np.where(Lr > 40, (JAN*LAND).sum(1)/np.maximum(Lr, 1), np.nan); zul = np.where(Lr > 40, (JUL*LAND).sum(1)/np.maximum(Lr, 1), np.nan)
k = 9
sm = lambda a: np.convolve(np.nan_to_num(a, nan=np.nan), np.ones(k)/k, mode='same')
PR.fill_betweenx(latc, zj, zu, color='#f2d6cf', alpha=0.6, lw=0, label='Seasonal range of the zonal mean')
PR.plot(zj, latc, color='#2e5cbf', lw=2.0, label='January, land and sea')
PR.plot(zu, latc, color='#c6311f', lw=2.0, label='July, land and sea')
PR.plot(zjl, latc, color='#2e5cbf', lw=0.8, ls='--', alpha=0.9, label='January, land only')
PR.plot(zul, latc, color='#c6311f', lw=0.8, ls='--', alpha=0.9, label='July, land only')
PR.set_ylim(-90, 90); PR.set_xlim(-70, 45); PR.set_yticks(range(-90, 91, 30))
PR.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8)
PR.tick_params(labelsize=8); PR.grid(color='#ddd', lw=0.5); PR.axvline(0, color='#555', lw=0.6)
PR.set_xlabel("Monthly mean temperature (°C)", fontsize=8.5)
PR.legend(fontsize=7.4, loc='lower right', frameon=False)
fig.text(0.045, 0.455, "C. TEMPERATURE BY LATITUDE", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Zonal means of January and July", fontsize=8, color='#555')
mark('profile', fig)
# ---------- planetary values ----------
X1 = 0.36; y = 0.455; c1, c2, c3 = X1+0.20, X1+0.27, X1+0.34
fig.text(X1, y, "D. PLANETARY VALUES", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Mean surface air temperature of Eurth (°C), normals 1991–2020", fontsize=8, color='#555'); y -= 0.018
fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=0.9))
for x, t in ((c1, 'January'), (c2, 'July'), (c3, 'July − Jan.')):
    fig.text(x, y, t, fontsize=8.5, fontweight='bold', color=INK, ha='right')
y -= 0.006; fig.add_artist(plt.Line2D([X1, X1+0.36], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.013
for t, key in (("Global mean", 'glob'), ("Land", 'land'), ("Ocean", 'ocean'), ("Northern Hemisphere", 'nh'),
               ("Southern Hemisphere", 'sh'), ("Northern Hemisphere, land", 'nhl'), ("Southern Hemisphere, land", 'shl')):
    a, b = ST[key]
    fig.text(X1, y, t, fontsize=8.6, color=INK)
    fig.text(c1, y, f"{a:.1f}", fontsize=8.6, color='#2e5cbf', fontweight='bold', ha='right')
    fig.text(c2, y, f"{b:.1f}", fontsize=8.6, color='#c6311f', fontweight='bold', ha='right')
    fig.text(c3, y, f"{b-a:+.1f}", fontsize=8.6, color='#555', ha='right'); y -= 0.0165
fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.9)); y -= 0.010
fig.text(X1, y, "EXTREMES OF THE MONTHLY MEAN", fontsize=8.2, fontweight='bold', color=INK); y -= 0.016
for t, key, F in (("Warmest place, January", 'jan_max', JAN), ("Coldest place, January", 'jan_min', JAN),
                  ("Warmest place, July", 'jul_max', JUL), ("Coldest place, July", 'jul_min', JUL)):
    i, j = ext[key]
    fig.text(X1, y, t, fontsize=8.6, color=INK); fig.text(c1, y, f"{F[i, j]:.1f}", fontsize=8.6, color=INK, fontweight='bold', ha='right')
    fig.text(c1+0.012, y, ll(i, j), fontsize=8.0, color='#555'); y -= 0.0165
fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=0.9)); y -= 0.006
fig.text(X1, y, "July is warmer than January over the planet as a whole because most of the land lies in the Northern\n"
         "Hemisphere, where land heats and cools more than the sea; the seasons of the two hemispheres are opposite.\n"
         "Over the oceans the change between the two months is small; over the interiors of the northern continents it\n"
         "exceeds 40 °C. In January the coldest places are the ice caps of the high northern mountains; in July, the top\n"
         "of the southern ice sheet in the polar night. Colours below −60 °C are shown with the darkest class.", fontsize=7.4, color='#444', va='top', linespacing=1.35)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "TEMPERATURE", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 1b. January and July\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Monthly temperatures from a\n"
         "seasonal energy-balance model (2° grid) fitted to Eurth's normals, run on Eurth's geography\n"
         "at the 1991–2020 mean CO₂ (375 ppm), with a latitude bias correction. Downscaled to 10 km\n"
         "with the model's land–sea contrast and a lapse rate of 6.5 °C/km on the relief; the seasonal\n"
         "contrast over land grows with distance from the sea; simple ocean-current term on coasts.\n"
         "January and July are the months nearest the solstices. Plate 1a (annual mean and range)\n"
         "and Plate 1c (extremes) complete the temperature set.")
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
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 1b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa1b_sheet')
fig.savefig('ioaa_plate1b_temperature_jan_jul.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, F in (('jan', JAN), ('jul', JUL)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rgba = CM_T(NM_T(F)); rgba[..., 3] = 0.7
    tag('fill', a2.imshow(rgba, extent=(0, W, H, 0), interpolation='nearest'))
    Fs = cv2.resize(ndi.gaussian_filter(F, 2.5), (W//2, H//2), interpolation=cv2.INTER_AREA)
    xx, yy = np.linspace(0, W, W//2), np.linspace(0, H, H//2)
    cs = a2.contour(xx, yy, Fs, levels=np.arange(-60, 41, 5), colors='#262626', linewidths=0.6, alpha=0.8); tag('iso', cs)
    tag('labels', a2.clabel(cs, fmt='%d', fontsize=7, inline=True))
    a2.contour(xx, yy, Fs, levels=[0], colors='#262626', linewidths=1.4)
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('bold', f2)
    export(f2, f'layers_ioaa1b_{name}_overlay')
    f2.savefig(f'ioaa_plate1b_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
