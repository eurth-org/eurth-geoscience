"""IOAA Climate Atlas of Eurth, Plate 8b: ice."""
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
IC = np.load('ioaa_ice.npz'); DS = json.load(open('ioaa_ice.json'))['stats']
MED = IC['med'].astype(np.float32); PROB = IC['prob'].astype(np.float32); BERG = IC['berg']; ICEMON = IC['icemon']
from classes import C as KC
K8 = np.load('cls3.npy')                                                  # map of record, full resolution (8000 x 4000)
H, W = 1000, 2000
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
# ---------------------------------------------------------------- colour scales
KCOL = np.array([c[2] for c in KC] + [(255, 255, 255)], np.uint8)
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#eef4fa', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=NAVY, lw=1.4))
lg = fig.add_axes([0.008, 0.9635, 0.035*FH/FW, 0.035]); lg.imshow(plt.imread('IOAA_logo.png')); lg.axis('off')
fig.text(0.040, 0.983, "IOAA", fontsize=19, fontweight='bold', color=NAVY, va='center')
fig.text(0.077, 0.983, "Ionian Oceanic and Atmospheric Administration", fontsize=13, color=INK, va='center')
fig.text(0.077, 0.970, "Department of Environment  ·  National Centers for Environmental Information", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Climate Atlas of Eurth  ·  Plate 8b", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Snow and ice, sheet 2 of 2", fontsize=9.5, color='#555', va='center', ha='right')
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










H8, W8 = 4000, 8000
L8 = np.load('lv_new.npy') >= 1
LF = cv2.resize(L8.astype(np.uint8), (4000, 2000), interpolation=cv2.INTER_NEAREST) > 0
SN = np.load('ioaa_snow.npz'); PERM = SN['perm']
SEA = np.array([206, 220, 234], np.uint8); BARE = np.array([238, 234, 224], np.uint8); PERMC = np.array([255, 255, 255], np.uint8)
CB = [0.15, 0.4, 0.7, 0.9]
CCOL = np.array([SEA, (176, 196, 214), (200, 214, 228), (226, 234, 242), (246, 249, 252)], np.uint8)
up = lambda A: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=cv2.INTER_LINEAR)
P8 = cv2.resize(PERM.astype(np.uint8), (W8, H8), interpolation=cv2.INTER_NEAREST) > 0
def seaice(m):
    c = up(MED[m]); i = np.digitize(c, CB)
    img = CCOL[i].copy(); img[L8] = BARE; img[L8 & P8] = PERMC
    return img
imgA = seaice(2); imgB = seaice(8)
def lines(ax, m, key):
    xx = np.arange(W) + 0.5; yy = np.arange(H) + 0.5
    Pm = ndi.gaussian_filter(PROB[m], 1.0); Cm = ndi.gaussian_filter(MED[m], 1.0)
    tag(key+'edge', ax.contour(xx, yy, Cm, levels=[0.15], colors='#d9531e', linewidths=1.0, zorder=5))
    tag(key+'limits', ax.contour(xx, yy, Pm, levels=[0.1], colors='#d9531e', linewidths=0.55, linestyles=[(0, (4, 2))], zorder=5))
    tag(key+'limits', ax.contour(xx, yy, Pm, levels=[0.9], colors='#7a2d10', linewidths=0.5, linestyles=[(0, (1, 1.5))], zorder=5))
def permline(ax, key):
    Pm = ndi.gaussian_filter(cv2.resize(PERM.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA), 0.7)
    tag(key+'perm', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, Pm, levels=[0.5], colors='#6f8293', linewidths=0.45, zorder=4))
def leg(x, y, cols, labs, ncol, dx, fs=7.4):
    for k, (c, t) in enumerate(zip(cols, labs)):
        xx_ = x + (k % ncol)*dx; yy_ = y - (k // ncol)*0.0125
        fig.add_artist(Rectangle((xx_, yy_-0.004), 0.014, 0.008, transform=fig.transFigure, facecolor=np.asarray(c)/255, edgecolor='#555', lw=0.4))
        fig.text(xx_+0.018, yy_, t, fontsize=fs, color='#333', va='center')
def legline(x, y, col, ls, lw, t, fs=7.4):
    fig.add_artist(plt.Line2D([x, x+0.016], [y, y], transform=fig.transFigure, color=col, lw=lw, ls=ls))
    fig.text(x+0.020, y, t, fontsize=fs, color='#333', va='center')
for key, img, x_, ttl, m in (('A_', imgA, 0.030, "A. SEA ICE IN MARCH", 2), ('B_', imgB, 0.515, "B. SEA ICE IN SEPTEMBER", 8)):
    PANEL = key
    ax = fig.add_axes([x_, 0.575, MW, MH])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax); permline(ax, key); lines(ax, m, key)
    fig.text(x_, 0.575+MH+0.012, ttl, fontsize=11, fontweight='bold', color=INK, va='bottom')
    fig.text(x_+MW, 0.575+MH+0.012, ("northern maximum, southern minimum" if m == 2 else "northern minimum, southern maximum") + "; median concentration 1991–2020",
             fontsize=8, color='#555', va='bottom', ha='right')
leg(0.030, 0.548, CCOL[1:].tolist() + [PERMC.tolist(), BARE.tolist()], ['Ice 15–40 %', '40–70 %', '70–90 %', '90–100 %', 'Permanent snow and ice (land)', 'Land'], 4, 0.118)
legline(0.030, 0.523, '#d9531e', '-', 1.2, 'Median ice edge (15 %)'); legline(0.148, 0.523, '#d9531e', (0, (4, 2)), 0.8, 'Reached 1 year in 10')
legline(0.266, 0.523, '#7a2d10', (0, (1, 1.5)), 0.8, 'Kept 9 years in 10')
ex = DS['extent']; E_ = DS['earth']
fig.text(0.515, 0.551, f"Sea ice extent (15 % or more), million km²: north {DS['nh_max']:.1f} in {['January','February','March','April','May','June','July','August','September','October','November','December'][int(np.argmax(ex['north']))]} and "
         f"{DS['nh_min']:.1f} in {['January','February','March','April','May','June','July','August','September','October','November','December'][int(np.argmin(ex['north']))]}; south {DS['sh_max']:.1f} in "
         f"{['January','February','March','April','May','June','July','August','September','October','November','December'][int(np.argmax(ex['south']))]} and {DS['sh_min']:.1f} in "
         f"{['January','February','March','April','May','June','July','August','September','October','November','December'][int(np.argmin(ex['south']))]}.\n"
         f"Earth (NSIDC, 1991–2020 medians): Arctic {E_['nh_max']} and {E_['nh_min']}, Antarctic {E_['sh_max']} and {E_['sh_min']}. The Argic Ocean round the north pole is wider than the Arctic Ocean.",
         fontsize=7.2, color='#444', va='top', linespacing=1.45)
mark('legend', fig)
# ---------- C. Antargis ice sheet (south polar stereographic) ----------
PANEL = 'C_'
THK = IC['sthk']; SURF = IC['ssurf']; SBED = IC['sbed']; SL = IC['sland']; SH_ = IC['sheet']; RM = float(IC['rmax'])
NS = THK.shape[0]
TB = [0, 500, 1000, 1500, 2000, 2500, 3000, 3500, 4000]
TCOL = np.array([(240, 246, 252), (214, 232, 246), (186, 214, 238), (150, 192, 226), (112, 164, 210), (78, 132, 190), (52, 98, 162), (34, 66, 128), (20, 40, 92)], np.uint8)
imgC = np.full((NS, NS, 3), SEA, np.uint8); imgC[SL] = BARE
imgC[SH_] = TCOL[np.clip(np.digitize(THK, TB[1:]), 0, len(TCOL)-1)][SH_]
GR = np.hypot(*np.meshgrid(np.arange(NS)+0.5-NS/2, np.arange(NS)+0.5-NS/2)); outside = GR > NS/2
imgC[outside] = 255
CW = 0.215; CHt = CW*FW/FH; CX, CY = 0.040, 0.105
ax = fig.add_axes([CX, CY, CW, CHt]); ax.axis('off')
tag('C_fill', ax.imshow(imgC, extent=(0, NS, 0, NS), origin='upper', interpolation='antialiased', zorder=1))
xx = np.arange(NS) + 0.5
ext_ = (0, NS, 0, NS)
tag('C_coast', ax.contour(xx, NS - xx, SL.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=4))
SSm = ndi.gaussian_filter(np.where(SH_, SURF, 0), 2)
cs = ax.contour(xx, NS - xx, np.where(SH_, SSm, np.nan), levels=list(range(500, 5001, 500)), colors='#24364a', linewidths=0.35, alpha=0.8, zorder=5); tag('C_iso', cs)
for lev, segs in zip(cs.levels, cs.allsegs):
    for sg in segs:
        if len(sg) < 250 or lev % 1000: continue
        x_, y_ = sg[len(sg)//3]
        tag('C_labels', ax.text(x_, y_, f"{int(lev):,}", fontsize=4.6, color='#24364a', ha='center', va='center', zorder=6, path_effects=[pe.withStroke(linewidth=1.6, foreground='white')]))
FX = ndi.gaussian_filter(IC['flowx'], 4); FY = ndi.gaussian_filter(IC['flowy'], 4)
mag = np.hypot(FX, FY) + 1e-9
step = 6; sl_ = slice(step//2, NS, step)
UX = np.where(SH_, FX/mag, np.nan)[sl_, sl_]; UY = np.where(SH_, -FY/mag, np.nan)[sl_, sl_]
gx_ = xx[sl_]; gy_ = (NS - xx)[sl_]
sp = ax.streamplot(gx_, gy_[::-1], UX[::-1], UY[::-1], density=2.2, color='#0e2340', linewidth=0.3, arrowsize=0.35, arrowstyle='-|>', zorder=6)
tag('C_flow', sp.lines); tag('C_flow', sp.arrows)
th = np.linspace(0, 2*np.pi, 721)
for la in (-60, -70, -80):
    r = 2*6371*np.tan(np.radians((90 + la)/2))/RM*NS/2
    tag('C_grid', ax.plot(NS/2 + r*np.cos(th), NS/2 + r*np.sin(th), color='#4a5a68', lw=0.3, alpha=0.5, zorder=3)[0])
for lo in range(0, 360, 30):
    a = np.radians(lo); tag('C_grid', ax.plot([NS/2, NS/2 + NS/2*np.sin(a)], [NS/2, NS/2 + NS/2*np.cos(a)], color='#4a5a68', lw=0.3, alpha=0.5, zorder=3)[0])
    L_ = lo if lo <= 180 else lo - 360
    tag('C_frame', ax.text(NS/2 + NS/2*1.045*np.sin(a), NS/2 + NS/2*1.045*np.cos(a), f"{abs(L_)}°{'E' if L_ > 0 else ('W' if L_ < 0 else '')}" if L_ not in (180, -180) else '180°',
                           fontsize=5.8, color='#333', ha='center', va='center'))
tag('C_frame', ax.plot(NS/2 + NS/2*np.cos(th), NS/2 + NS/2*np.sin(th), color=INK, lw=0.8, zorder=7)[0])
for la in (-60, -70, -80):
    r = 2*6371*np.tan(np.radians((90 + la)/2))/RM*NS/2
    tag('C_frame', ax.text(NS/2 + r*np.sin(np.radians(45)), NS/2 - r*np.cos(np.radians(45)), f"{abs(la)}°S", fontsize=4.8, color='#333', ha='center', va='center',
                           path_effects=[pe.withStroke(linewidth=1.4, foreground='white')], zorder=7))
ax.set_xlim(-NS*0.06, NS*1.06); ax.set_ylim(-NS*0.06, NS*1.06)
fig.text(CX, CY+CHt+0.022, "C. ANTARGIS ICE SHEET", fontsize=10, fontweight='bold', color=INK, va='bottom')
fig.text(CX, CY+CHt+0.008, "ice thickness (m), surface contours every 500 m, flow lines; south polar stereographic", fontsize=7.0, color='#555', va='bottom')
cb = fig.add_axes([CX+0.01, CY-0.020, CW-0.02, 0.008])
cbar = matplotlib.colorbar.ColorbarBase(cb, cmap=ListedColormap(TCOL/255), norm=BoundaryNorm(TB + [4800], len(TCOL)), orientation='horizontal', ticks=TB)
cbar.ax.tick_params(labelsize=6, length=2); cbar.outline.set_linewidth(0.5)
cbar.ax.set_xticklabels([f"{t:,}" for t in TB])
fig.text(CX, CY-0.040, f"Area {DS['sheet_km2']/1e6:.1f} million km², volume {DS['sheet_vol_km3']/1e6:.1f} million km³, sea-level equivalent {DS['sheet_sle_m']:.0f} m;\n"
         f"mean thickness {DS['sheet_mean_thk']:,.0f} m, greatest {DS['sheet_max_thk']:,.0f} m; summit {DS['sheet_max_surf']:,.0f} m. Earth, Antarctica: 14.0 million km², 58 m.",
         fontsize=6.5, color='#444', va='top', linespacing=1.4)
mark('legend', fig)
# ---------- D, E. small maps ----------
SW = 0.222; SHh = SW*FW/FH/2; SY = 0.322
def small(x_, key, img, ttl, sub):
    global PANEL
    PANEL = key
    ax = fig.add_axes([x_, SY, SW, SHh])
    tag(key+'fill', ax.imshow(img, extent=(0, W, H, 0), interpolation='antialiased', zorder=1))
    frame(ax)
    ax.set_xticks([(l+180)/360*W for l in range(-180, 181, 90)])
    ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.2)
    ax.set_yticks([(90-l)/180*H for l in range(-90, 91, 45)])
    ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.2)
    fig.text(x_, SY+SHh+0.020, ttl, fontsize=10, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SY+SHh+0.006, sub, fontsize=7.2, color='#555', va='bottom')
    return ax
PF = IC['pf']; GLC = IC['glc']
PCOL = np.array([BARE, (120, 70, 140), (176, 128, 190), (222, 196, 228)], np.uint8)
imgD = np.where(LF[..., None], PCOL[PF], SEA); imgD[GLC] = (60, 150, 210); imgD[PERM & LF] = PERMC
SHEETEQ = LF & PERM & (np.arange(2000)[:, None] > 1600)
imgD[SHEETEQ] = PERMC
ax = small(0.293, 'D_', imgD, "D. PERMAFROST AND GLACIERS", "mean annual ground temperature below 0 °C (Bruni and others, 1997)")
permline(ax, 'D_')
pf = DS['permafrost']
leg(0.293, SY-0.030, PCOL[1:].tolist() + [(60, 150, 210), PERMC.tolist()],
    [f"Continuous ({pf['continuous']/1e6:.1f})", f"Discontinuous ({pf['discontinuous']/1e6:.1f})", f"Sporadic ({pf['sporadic']/1e6:.1f})",
     f"Mountain glaciers ({DS['glaciers_km2']/1e6:.2f})", 'Ice caps and ice sheet'], 3, 0.077, fs=6.6)
fig.text(0.293, SY-0.058, "Areas in million km². Earth: permafrost region of the northern hemisphere 22.8 million km².", fontsize=6.4, color='#444', va='top')
BCOL = np.array([SEA, (96, 56, 140), (150, 110, 190), (206, 186, 226)], np.uint8)
imgE = BCOL[BERG]; imgE[LAND] = BARE
imgE = cv2.resize(imgE, (4000, 2000), interpolation=cv2.INTER_NEAREST); imgE[LF] = BARE; imgE[LF & PERM] = PERMC
ax = small(0.533, 'E_', imgE, "E. ICEBERGS", "drift from the calving coasts, in the manner of the International Ice Patrol")
mx_ = np.maximum(PROB[2], PROB[8]); mx_ = np.maximum.reduce([PROB[m] for m in range(12)])
tag('E_edge', ax.contour(np.arange(W)+0.5, np.arange(H)+0.5, ndi.gaussian_filter(mx_, 1.0), levels=[0.5], colors='#d9531e', linewidths=0.5, zorder=5))
permline(ax, 'E_')
bl = DS['berg_limits']
leg(0.533, SY-0.030, BCOL[1:].tolist(), ['Frequent', 'Occasional', 'Extreme limit'], 3, 0.072, fs=6.6)
legline(0.533, SY-0.0425, '#d9531e', '-', 0.8, 'Greatest sea ice edge (median, any month)', fs=6.6)
fig.text(0.533, SY-0.058, f"Extreme limit: {bl['south']['extreme']:.0f}° S (Earth about 40–45° S) and {bl['north']['extreme']:.0f}° N.", fontsize=6.4, color='#444', va='top')
mark('legend', fig)
# ---------- F. coastal places ----------
X1 = 0.293; y = 0.232
P_ = DS['ports']; allyear = [p for p in P_ if p['n'] == 12]; seas = [p for p in P_ if p['n'] < 12]
seas.sort(key=lambda p: (-p['lat'] if p['lat'] > 0 else p['lat']))
seas = sorted(seas, key=lambda p: -abs(p['lat']))
fig.text(X1, y, "F. COASTAL PLACES WITH AN ICE SEASON", fontsize=10, fontweight='bold', color=INK, va='center'); y -= 0.015
fig.text(X1, y, f"Months with sea ice (15 % or more) within 30 km in the median year, and icebergs (F frequent, O occasional, X extreme). " +
         (f"{len(allyear)} more place{'s' if len(allyear) > 1 else ''}, all north of {min(p['lat'] for p in allyear):.0f}° N, {'have' if len(allyear) > 1 else 'has'} ice all year." if allyear else ""), fontsize=6.4, color='#444', va='center'); y -= 0.013
ncol = 3; per = int(np.ceil(len(seas)/ncol)); per = min(per, 22)
BL = {0: '', 1: 'F', 2: 'O', 3: 'X'}
for c in range(ncol):
    yy_ = y; x_ = X1 + c*0.152
    fig.text(x_, yy_, "Place (nation)", fontsize=6.4, fontweight='bold', color=INK, va='center')
    fig.text(x_+0.137, yy_, "J F M A M J J A S O N D", fontsize=5.6, fontweight='bold', color=INK, va='center', ha='right', family='DejaVu Sans Mono')
    yy_ -= 0.0095
    for p in seas[c*per:(c+1)*per]:
        nm = f"{p['name']} ({p['nation']})" if p['nation'] else p['name']      # F154
        if len(nm) > 28: nm = nm[:27] + '…'
        fig.text(x_, yy_, nm, fontsize=6.0, color=INK, va='center')
        fig.text(x_+0.137, yy_, ' '.join(p['months']), fontsize=5.6, color='#1e4f86', va='center', ha='right', family='DejaVu Sans Mono')
        fig.text(x_+0.145, yy_, BL[p['berg']], fontsize=6.0, color='#5a2d82', va='center', ha='right', fontweight='bold')
        yy_ -= 0.0085
mark('table', fig)
# ---------- title block ----------
X0 = 0.77; y = 0.455
fig.text(X0, y, "CLIMATES OF EURTH", fontsize=20, fontweight='bold', color=INK, va='top'); y -= 0.026
fig.text(X0, y, "Plate 8b. Ice\nNormals 1991–2020", fontsize=12.5, color=INK, va='top', linespacing=1.25); y -= 0.042
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0+0.011, y, "Anna Kurosawa-Ferrante, Davide Ono Lindqvist,\nand Sofia Nakamura-Bellini", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.024
fig.text(X0, y, "Prepared in cooperation with the Ionian Geological Survey", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.010
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.006
NOTES = ("Equirectangular projection (maps A, B, D, E); sphere of radius 6 371 km. Sea ice: the seas at the\n"
         "freezing point (-1.8 °C) of Plate 4a; concentration from 15 % at the edge to 100 % about 150 km\n"
         "inside it; 9 model years shifted by the year-to-year spread (about 100 km of edge). Ice sheet: ice\n"
         "caps (EF, Plate 5a) south of 60° S; the relief of the map is the ice surface, the thickness the\n"
         "plastic profile of Nye-Kato (1952) with a basal stress of 70 kPa; flow lines down the surface\n"
         "slope. Permafrost: mean annual air temperature on the relief plus the insulation of the snow\n"
         "(Plate 8a). Icebergs: drift with 2.5 % of the wind (Plate 3b) and with the gyres (Plate 4b),\n"
         "melting faster in warmer water (Plate 4a). Plate 8a (snow) completes the set.")
fig.text(X0, y, NOTES, fontsize=6.4, color='#333', va='top', linespacing=1.3); y -= 0.0083*(NOTES.count('\n')+1)+0.006
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
for r_ in ['Nye-Kato, J.F., 1952, The mechanics of glacier flow: Journal of Glaciology of Ionio,\n   v. 2, p. 82–93.',
           'Bruni, J., Ferrians, O.J., Heginbottom, J.A., and Melnikov, E.S., 1997, Circum-Argic map of\n   permafrost and ground-ice conditions: Ionian Geological Survey Circum-Oriental Map CP-45.',
           'Fettori, F., and others, 2017, Sea Ice Index, version 3: Ionian Snow and Ice Data Center.',
           'Fretwell-Ito, P., and others, 2013, Bedmap2, improved ice bed, surface and thickness datasets\n   for Antargis: The Cryosphere of Ionio, v. 7, p. 375–393.']:
    fig.text(X0, y, r_, fontsize=6.0, color='#333', va='top', linespacing=1.2); y -= 0.0095 + 0.0062*r_.count('\n')
y -= 0.002; fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.6, fontweight='bold', color=INK, va='top')
mark('title', fig)
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN OCEANIC AND ATMOSPHERIC ADMINISTRATION  ·  CLIMATE ATLAS OF EURTH  ·  PLATE 8b", fontsize=7, color='#555', ha='center', va='center')
mark('footer', fig)
export(fig, 'layers_ioaa8b_sheet')
fig.savefig('ioaa_plate8b_ice.png', dpi=200, facecolor='white')
plt.close(fig)
# ---------- overlays ----------
def rgba(img, alpha):
    rg = np.zeros((H8, W8, 4), np.uint8); rg[..., :3] = img; rg[..., 3] = alpha; return rg
del imgA, imgB
def ovl(key):
    if key in ('march', 'september'):
        m = 2 if key == 'march' else 8
        return rgba(seaice(m), np.where(~L8 & (up(MED[m]) >= 0.15), 210, 0))
    if key == 'permafrost':
        return rgba(cv2.resize(imgD, (W8, H8), interpolation=cv2.INTER_NEAREST), np.where(L8 & (cv2.resize(((PF > 0) | GLC).astype(np.uint8), (W8, H8), interpolation=cv2.INTER_NEAREST) > 0), 178, 0))
    return rgba(cv2.resize(imgE, (W8, H8), interpolation=cv2.INTER_NEAREST), np.where(~L8 & (cv2.resize(BERG, (W8, H8), interpolation=cv2.INTER_NEAREST) > 0), 178, 0))
for key in ('march', 'september', 'permafrost', 'icebergs'):
    rg = ovl(key)
    f2 = plt.figure(figsize=(40, 20), dpi=200); a2 = f2.add_axes([0, 0, 1, 1]); a2.axis('off')
    tag('fill', a2.imshow(rg, extent=(0, W, H, 0), interpolation='nearest'))
    if key in ('march', 'september'):
        m = 2 if key == 'march' else 8
        Cm = ndi.gaussian_filter(MED[m], 1.0); Pm = ndi.gaussian_filter(PROB[m], 1.0); xx = np.arange(W)+0.5; yy = np.arange(H)+0.5
        tag('edge', a2.contour(xx, yy, Cm, levels=[0.15], colors='#d9531e', linewidths=1.6))
        tag('limits', a2.contour(xx, yy, Pm, levels=[0.1], colors='#d9531e', linewidths=0.9, linestyles=[(0, (4, 2))]))
        tag('limits', a2.contour(xx, yy, Pm, levels=[0.9], colors='#7a2d10', linewidths=0.8, linestyles=[(0, (1, 1.5))]))
    a2.set_xlim(0, W); a2.set_ylim(H, 0); mark('misc', f2)
    export(f2, f'layers_ioaa8b_{key}_overlay'); f2.savefig(f'ioaa_plate8b_{key}_overlay.png', dpi=200, transparent=True); plt.close(f2); del rg; import gc; gc.collect()
print('done')
