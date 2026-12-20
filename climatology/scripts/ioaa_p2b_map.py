"""IOAA Climate Atlas of Eurth, Plate 2b: seasonality of precipitation (1991-2020 normals)."""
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
PM_ = np.load('ioaa_prec_mon.npz'); MJS = json.load(open('ioaa_prec_mon.json')); MST = MJS['stats']
PMON = PM_['mon'].astype(np.float32); SI = PM_['si'].astype(np.float32); WET = PM_['wet']; NDRY = PM_['ndry']
PA = PMON.sum(0)
H, W = PA.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_SI = np.array([0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 2.0])
SIN = ['Very equable (< 0.2)', 'Equable, a wetter season (0.2–0.4)', 'Rather seasonal, short dry season (0.4–0.6)', 'Seasonal (0.6–0.8)',
       'Markedly seasonal, long dry season (0.8–1.0)', 'Most rain in 3 months or less (1.0–1.2)', 'Extreme, almost all rain in 1–2 months (> 1.2)']
CM_SI = ListedColormap(['#1a9850', '#91cf60', '#d9ef8b', '#fee08b', '#fc8d59', '#d73027', '#7f0000']); NM_SI = BoundaryNorm(LEV_SI, CM_SI.N)
MCOL = ['#2c4b9b', '#3a6fc0', '#4f9bd6', '#59c3c3', '#62c27a', '#a3cf4f', '#f2d23c', '#f6a530', '#ee6b2f', '#d33f49', '#a2357a', '#5c3a92']
CM_M = ListedColormap(MCOL); NM_M = BoundaryNorm(np.arange(-0.5, 12.5, 1), 12)
MNAME = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
LEV_PM = np.array([0, 10, 25, 50, 100, 150, 200, 300, 500, 2000])
CM_PM = ListedColormap(['#8c510a', '#bf812d', '#dfc27d', '#f6e8c3', '#c7eae5', '#80cdc1', '#35978f', '#01665e', '#003c30'])
NM_PM = BoundaryNorm(LEV_PM, CM_PM.N)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 2b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Precipitation, sheet 2 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
# ---------- A. seasonality index ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(SI, extent=(0, W, H, 0), cmap=CM_SI, norm=NM_SI, interpolation='nearest', zorder=1))
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. SEASONALITY OF PRECIPITATION", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "seasonality index of Walsh-Ono and Lauri (1981), land and sea", fontsize=8, color='#555', va='bottom', ha='right')
# ---------- B. wettest month ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
tag('B_fill', ax.imshow(WET, extent=(0, W, H, 0), cmap=CM_M, norm=NM_M, interpolation='nearest', zorder=1))
yy, xx = np.mgrid[0:H, 0:W]; pat = ((xx + yy) % 10) < 3
hi = np.zeros((H, W, 4), np.float32); hi[(SI < 0.2) & pat] = (1, 1, 1, 0.85)
tag('B_even', ax.imshow(hi, extent=(0, W, H, 0), interpolation='nearest', zorder=2))
frame(ax)
fig.text(0.515, 0.575+MH+0.012, "B. WETTEST MONTH", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "month of the highest mean precipitation; white hatching: no marked rainy season (index < 0.2)", fontsize=8, color='#555', va='bottom', ha='right')
lx, ly = 0.030, 0.548
for k, (t, c) in enumerate(zip(SIN, CM_SI.colors)):
    xx_ = lx + (k % 3)*0.155; yy_ = ly - (k // 3)*0.013
    fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.009, transform=fig.transFigure, facecolor=c, edgecolor='#555', lw=0.4))
    fig.text(xx_+0.018, yy_, t, fontsize=7.4, color='#333', va='center')
cax = fig.add_axes([0.515, 0.540, 0.30, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_M, cmap=CM_M), cax=cax, orientation='horizontal', ticks=range(12))
cb.ax.set_xticklabels(MNAME); cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Wettest month", transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
mark('legend', fig)
# ---------- C, D: January and July ----------
cw_ = 0.285; ch = cw_*FW/FH/2
for PANEL, X, F, lab in (('C_', 0.045, PMON[0], "C. JANUARY PRECIPITATION"), ('D_', 0.36, PMON[6], "D. JULY PRECIPITATION")):
    fig.text(X, 0.455, lab, fontsize=11, fontweight='bold', color=INK)
    fig.text(X, 0.442, "mean monthly total (mm)", fontsize=8, color='#555')
    ax = fig.add_axes([X, 0.432 - ch, cw_, ch])
    tag(PANEL+'fill', ax.imshow(F, extent=(0, W, H, 0), cmap=CM_PM, norm=NM_PM, interpolation='nearest', zorder=1))
    tag(PANEL+'coast', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, LAND.astype(float), levels=[0.5], colors='#333', linewidths=0.3, zorder=6))
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values(): s_.set_linewidth(0.7)
cax = fig.add_axes([0.045, 0.432 - ch - 0.020, 0.60, 0.008])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_PM, cmap=CM_PM), cax=cax, orientation='horizontal', ticks=LEV_PM[:-1], spacing='uniform')
cb.ax.tick_params(labelsize=7, length=2); cb.outline.set_linewidth(0.5)
fig.text(0.65, 0.432 - ch - 0.016, "mm/month", fontsize=7, color='#333', va='center')
mark('profile', fig)
# ---------- values ----------
y = 0.432 - ch - 0.048; X1 = 0.045
fig.text(X1, y + 0.002, "PLANETARY VALUES OF THE SEASONS (EURTH, NORMALS 1991–2020)", fontsize=8.6, fontweight='bold', color=INK); y -= 0.016
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, 0.645], [y+0.008, y+0.008], transform=fig.transFigure, color=INK, lw=w))
rule()
sc = MST['si_class_land']
R1 = [("Mean precipitation, January / July (whole planet)", f"{MST['jan_glob']:.0f} / {MST['jul_glob']:.0f} mm"),
      ("Mean precipitation over land, January / July", f"{MST['jan_land']:.0f} / {MST['jul_land']:.0f} mm"),
      ("Land with its wettest month in summer", f"{MST['wet_summer_land']:.0f} %"),
      ("Wettest month anywhere", f"{MST['max_month']:.0f} mm, {ll(*MST['max_month_at'])}")]
R2 = [("Mean seasonality index, land / sea", f"{MST['si_land']:.2f} / {MST['si_sea']:.2f}"),
      ("Land very equable or equable (< 0.4)", f"{sc['0'] + sc['1']:.0f} %"),
      ("Land seasonal to markedly seasonal (0.6–1.0)", f"{sc['3'] + sc['4']:.0f} %"),
      ("Dry months on land (P < 2 T), mean / land dry all year", f"{MST['ndry_land']:.1f} / {MST['rainless_land']:.0f} %")]
y0 = y
for t, v in R1:
    fig.text(X1, y, t, fontsize=7.8, color=INK); fig.text(0.33, y, v, fontsize=7.8, color=INK, fontweight='bold', ha='right'); y -= 0.0140
y = y0
for t, v in R2:
    fig.text(0.36, y, t, fontsize=7.8, color=INK); fig.text(0.645, y, v, fontsize=7.8, color=INK, fontweight='bold', ha='right'); y -= 0.0140
rule()
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "PRECIPITATION", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 2b. Seasonality\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection; sphere of radius 6 371 km. Monthly physical guess as for Plate 2a (ITCZ,\n"
         "pressure, storm tracks stronger and nearer the equator in winter, moisture and winds between January\n"
         "and July, monsoon rain in summer); its first harmonic gives the month and strength of the rainy season,\n"
         "scaled to Plate 2a and made consistent with the Köppen map of Eurth (Af, Am, Aw; Cs/Ds dry summers, Cw/Dw\n"
         "dry winters, Cf/Df neither, wettest in winter on coasts facing the westerlies, 35–65°). Seasonality index\n"
         "of Walsh-Ono and Lauri (1981); dry months after Gaussen (P < 2 T). Plates 2a and 2c complete the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Walsh-Ono, R.P.D., and Lauri, D.M., 1981, Rainfall seasonality: description, spatial patterns\n   and change through time: Weather of Ionio, v. 36, p. 201–208.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 2b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa2b_sheet')
fig.savefig('ioaa_plate2b_precipitation_seasonality.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
for name, F, cm, nm in (('si', SI, CM_SI, NM_SI), ('wet', WET, CM_M, NM_M), ('jan', PMON[0], CM_PM, NM_PM), ('jul', PMON[6], CM_PM, NM_PM)):
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    rg2 = cm(nm(F)); rg2[..., 3] = 0.7
    tag('fill', a2.imshow(rg2, extent=(0, W, H, 0), interpolation='nearest'))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa2b_{name}_overlay'); f2.savefig(f'ioaa_plate2b_{name}_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
