"""IOAA Climate Atlas of Eurth, Plate 2a: annual total precipitation and aridity (1991-2020 normals)."""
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
PD = np.load('ioaa_prec.npz'); PJS = json.load(open('ioaa_prec.json')); PST = PJS['stats']
PA, ARC = PD['ann'].astype(np.float32), PD['arc']
H, W = PA.shape
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
LEV_P = np.array([0, 100, 250, 500, 750, 1000, 1500, 2000, 3000, 4000, 12000])
CM_P = ListedColormap(['#8c510a', '#bf812d', '#dfc27d', '#f6e8c3', '#e0f3db', '#a8ddb5', '#7bccc4', '#43a2ca', '#0868ac', '#084081'])
NM_P = BoundaryNorm(LEV_P, CM_P.N)
ARN = ['Hyper-arid (< 0.05)', 'Arid (0.05–0.2)', 'Semi-arid (0.2–0.5)', 'Dry sub-humid (0.5–0.65)', 'Humid (≥ 0.65)', 'Cold or ice (not classified)']
ARCOL = ['#a50026', '#f46d43', '#fdc66b', '#e6f598', '#66bd63', '#c9d3db']
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 2a", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Precipitation, sheet 1 of 3", fontsize=9.5, color='#555', va='center', ha='right')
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
def isohyets(ax, P, lw=0.45, fs=4.8, labels=True, P_=''):
    Ps = cv2.resize(ndi.gaussian_filter(np.log10(np.maximum(P, 10)), 2), (W//2, H//2), interpolation=cv2.INTER_AREA)
    xx, yy = np.linspace(0, W, W//2), np.linspace(0, H, H//2)
    cs = ax.contour(xx, yy, Ps, levels=np.log10([250, 500, 1000, 2000]), colors='#262626', linewidths=lw, alpha=0.75, zorder=5)
    out = [cs]
    if labels:
        for lev, ss in zip([250, 500, 1000, 2000], cs.allsegs):
            for sgm in ss:
                if len(sgm) < 260: continue
                k = int(len(sgm)*(0.2 + 0.6*((lev*0.0137) % 1)))
                x, y = sgm[k]
                out.append(ax.text(x, y, f"{lev}", fontsize=fs, color='#262626', ha='center', va='center', zorder=6,
                                   path_effects=[pe.withStroke(linewidth=2.0, foreground='white')]))
    return out
# ---------- A. annual precipitation ----------
PANEL = 'A_'
ax = fig.add_axes([0.030, 0.575, MW, MH])
tag('A_fill', ax.imshow(PA, extent=(0, W, H, 0), cmap=CM_P, norm=NM_P, interpolation='nearest', zorder=1))
r = isohyets(ax, PA); tag('A_iso', r[0]); tag('A_labels', r[1:])
frame(ax)
fig.text(0.030, 0.575+MH+0.012, "A. ANNUAL PRECIPITATION", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.030+MW, 0.575+MH+0.012, "mean annual total, land and sea (mm); isohyets 250, 500, 1000 and 2000 mm", fontsize=8, color='#555', va='bottom', ha='right')
# ---------- B. aridity ----------
PANEL = 'B_'
ax = fig.add_axes([0.515, 0.575, MW, MH])
rg = np.zeros((H, W, 4), np.float32); rg[~LAND] = (0.93, 0.95, 0.97, 1)
for k, c in enumerate(ARCOL):
    m = ARC == k; rg[m, :3] = np.array([int(c[i:i+2], 16) for i in (1, 3, 5)])/255.0; rg[m, 3] = 1
tag('B_fill', ax.imshow(rg, extent=(0, W, H, 0), interpolation='nearest', zorder=1))
frame(ax)
fig.text(0.515, 0.575+MH+0.012, "B. ARIDITY", fontsize=11, fontweight='bold', color=INK, va='bottom')
fig.text(0.515+MW, 0.575+MH+0.012, "aridity index: annual precipitation divided by potential evapotranspiration (UNEP classes)", fontsize=8, color='#555', va='bottom', ha='right')
cax = fig.add_axes([0.030, 0.535, 0.36, 0.011])
cb = plt.colorbar(plt.cm.ScalarMappable(norm=NM_P, cmap=CM_P), cax=cax, orientation='horizontal', ticks=LEV_P[:-1], spacing='uniform')
cb.ax.tick_params(labelsize=7.5, length=2.5); cb.outline.set_linewidth(0.6)
cax.text(0.5, -2.6, "Annual precipitation (mm); 1 mm = 1 litre per square metre", transform=cax.transAxes, ha='center', va='top', fontsize=8.5, color='#333')
lx, ly = 0.515, 0.548
for k, (t, c) in enumerate(zip(ARN, ARCOL)):
    xx = lx + (k % 3)*0.16; yy_ = ly - (k // 3)*0.014
    fig.add_artist(Rectangle((xx, yy_-0.004), 0.016, 0.009, transform=fig.transFigure, facecolor=c, edgecolor='#555', lw=0.4))
    fig.text(xx+0.02, yy_, t, fontsize=8, color='#333', va='center')
mark('legend', fig)
# ---------- C. zonal profile ----------
fig.text(0.045, 0.455, "C. PRECIPITATION BY LATITUDE", fontsize=11, fontweight='bold', color=INK)
fig.text(0.045, 0.442, "Zonal mean annual precipitation (mm)", fontsize=8, color='#555')
PR = fig.add_axes([0.045, 0.15, 0.27, 0.28])
Z = PJS['zonal']; zl_ = np.array(Z['lat'])
nn = lambda a: np.array([np.nan if v is None else v for v in a], float)
PR.plot(nn(Z['all']), zl_, color='#084081', lw=2.0, label='land and sea')
PR.plot(nn(Z['ocean']), zl_, color='#43a2ca', lw=1.0, label='sea')
PR.plot(nn(Z['land']), zl_, color='#8c510a', lw=1.2, label='land')
PR.set_ylim(-90, 90); PR.set_xlim(0, 3000); PR.set_yticks(range(-90, 91, 30))
PR.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8)
PR.tick_params(labelsize=8); PR.grid(color='#ddd', lw=0.5); PR.set_xlabel("mm per year", fontsize=8.5)
PR.legend(fontsize=7.5, loc='upper right', frameon=False)
mark('profile', fig)
# ---------- D. values ----------
X1 = 0.36; y = 0.455
fig.text(X1, y, "D. PLANETARY VALUES", fontsize=11, fontweight='bold', color=INK); y -= 0.013
fig.text(X1, y, "Eurth, normals 1991–2020, with the Earth for comparison", fontsize=8, color='#555'); y -= 0.018
def rule(w=0.9): fig.add_artist(plt.Line2D([X1, X1+0.36], [y+0.007, y+0.007], transform=fig.transFigure, color=INK, lw=w))
rule(); y -= 0.006
fig.text(X1+0.27, y, 'Eurth', fontsize=8, fontweight='bold', color=INK, ha='right'); fig.text(X1+0.36, y, 'Earth', fontsize=8, fontweight='bold', color='#777', ha='right')
y -= 0.012; rule(0.5); y -= 0.002
sh = PST['aridity_shares']
for t, v, e in (("Mean annual precipitation, whole planet", f"{PST['glob']:.0f} mm", "about 1000 mm"),
                ("Over land / over the sea", f"{PST['land']:.0f} / {PST['ocean']:.0f} mm", "about 770 / 1100 mm"),
                ("Precipitation on land, volume", f"{PST['land_km3']/1000:.0f} thousand km³", "about 115 thousand km³"),
                ("Potential evapotranspiration, land (Thornthwaite)", f"{PST['pet_land']:.0f} mm", "–"),
                ("Drylands (aridity index below 0.65)", f"{PST['drylands_pct']:.0f} % of land", "about 41 %"),
                ("  hyper-arid / arid", f"{sh['hyper-arid']:.0f} / {sh['arid']:.0f} %", "about 7 / 12 %"),
                ("  semi-arid / dry sub-humid", f"{sh['semi-arid']:.0f} / {sh['dry sub-humid']:.0f} %", "about 15 / 7 %"),
                ("Wettest place (annual mean)", f"{PST['wettest']:,.0f} mm, {ll(*PST['wettest_at'])}", "about 11,900 mm"),
                ("Driest place, outside the ice caps", f"{PST['driest']:.0f} mm, {ll(*PST['driest_at'])}", "below 1 mm")):
    fig.text(X1, y, t, fontsize=7.8, color=INK); fig.text(X1+0.27, y, v, fontsize=7.8, color=INK, fontweight='bold', ha='right')
    fig.text(X1+0.36, y, e, fontsize=7.4, color='#777', ha='right'); y -= 0.0140
rule(); y -= 0.008
fig.text(X1, y, "The rain belt of the ITCZ follows the sun across the equator; the subtropical highs dry the deserts of both\n"
         "hemispheres; the westerlies bring rain to the western coasts of the middle latitudes and leave rain shadows behind\n"
         "the ranges. The map agrees with the Köppen climates of Eurth in every land cell. Earth figures: GPCP and UNEP;\n"
         "Earth's wettest place: Mawsynram (India).", fontsize=7.0, color='#444', va='top', linespacing=1.35)
# ---------- title block ----------
mark('table', fig)
X0 = 0.77; y = 0.455
fig.text(X0, y, "PRECIPITATION", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 2a. Annual Total\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ('Equirectangular projection; sphere of radius 6 371 km. Physical first guess from the ITCZ and the\n'
         'subtropical highs (Plate 3a), the storm tracks (Plate 3c), sea temperature (Plate 4a) and the moisture\n'
         'carried inland by the winds of Plate 3b, more on windward coasts of the storm tracks and windward slopes,\n'
         'less in the lee. Made consistent with the Köppen map of Eurth: dryness threshold 20 T + 280/140/0 mm\n'
         '(summer/even/winter rain, from the monthly regime of Plate 2b; BW below half, BS below, others above).\n'
         "Means scaled to the Earth's (GPCP) + 2 %. Aridity P/PET (UNEP-Ionio 1992), PET by Thornthwaite. Plates 2b and 2c complete the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Thornthwaite-Ito, C.W., 1948, An approach toward a rational classification of climate: Ionian\n   Geographical Review, v. 38, p. 55–94.',
           'IOAA-NCEI, 2021, Eurth climate normals 1991–2020: Ionian Oceanic and Atmospheric\n   Administration, National Centers for Environmental Information, 64 p.',
           'WMO-Ionio, 2017, Guidelines on the calculation of climate normals: World Meteorological\n   Organization of Ionio, No. 1203, 29 p.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 2a", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa2a_sheet')
fig.savefig('ioaa_plate2a_precipitation_annual.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays (8000 x 4000, for the political map) ----------
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg2 = CM_P(NM_P(PA)); rg2[..., 3] = 0.7
tag('fill', a2.imshow(rg2, extent=(0, W, H, 0), interpolation='nearest'))
r = isohyets(a2, PA, lw=0.9, fs=8); tag('iso', r[0]); tag('labels', r[1:])
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa2a_precipitation_overlay'); f2.savefig('ioaa_plate2a_precipitation_overlay.png', dpi=200, transparent=True); plt.close(f2)
f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
rg3 = rg.copy(); rg3[~LAND] = 0; rg3[LAND, 3] = 0.7
tag('fill', a2.imshow(rg3, extent=(0, W, H, 0), interpolation='nearest'))
a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
export(f2, 'layers_ioaa2a_aridity_overlay'); f2.savefig('ioaa_plate2a_aridity_overlay.png', dpi=200, transparent=True); plt.close(f2)
print('done')
