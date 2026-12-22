import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from scipy import ndimage as ndi
HZ_ = np.load('hydropower.npz'); HJ = json.load(open('hydropower.json')); T_ = HJ['total']
QAx = np.load('basins.npz')['qa'].astype(np.float32); REGx = np.load('basins.npz')['regime']; BASx = np.load('basins.npz')['basin']
LANDICE = (landm | ice); LANDN = landm & ~ice; SEA = ~LANDICE
def hexrgb(c): return np.array([int(c[i:i+2], 16) for i in (1, 3, 5)], float)/255
DCC = ['#f7f4e8', '#e4eec4', '#bfe0a4', '#8fcca0', '#5db5a8', '#3592ab', '#2166a0', '#1a3d84']
BCC = ['#eef3f8', '#c6dbef', '#9ecae1', '#6baed6', '#3182bd', '#08519c']; BB_ = [0, 10, 25, 50, 100, 200, 1e6]
PCC = ['#fdd49e', '#fc8d59', '#b30000']
RCC = ['#ffffff', '#9ecae1', '#a1d99b', '#41ab5d', '#238b45', '#fdae6b', '#d94801']
SITES = HJ['sites']
fn = lambda v: f"{v:,.0f}".replace(',', ' ')
FW, FH = 24, 17
fig = plt.figure(figsize=(FW, FH), dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0, 0.962), 1, 0.038, transform=fig.transFigure, color='#f2f2f2', zorder=0))
fig.add_artist(plt.Line2D([0, 1], [0.962, 0.962], transform=fig.transFigure, color=INK, lw=1.2))
mk = fig.add_axes([0.012, 0.964, 0.034*FH/FW, 0.034]); mk.set_xlim(-1.1, 1.1); mk.set_ylim(-1.1, 1.1); mk.axis('off')
hexv = np.array([[np.cos(a), np.sin(a)] for a in np.radians(np.arange(30, 390, 60))])
mk.add_patch(Polygon(hexv, closed=True, facecolor='#0b4f8a', edgecolor='none'))
for i, (yy, c) in enumerate([(0.35, '#ffffff'), (0.0, '#9cc3e6'), (-0.35, '#ffffff')]):
    xs = np.linspace(-0.85, 0.85, 40); mk.plot(xs, yy + 0.12*np.sin(xs*3.2 + i), color=c, lw=2.2, solid_capstyle='round')
fig.text(0.040, 0.983, "IGS", fontsize=19, fontweight='bold', color='#0b4f8a', va='center')
fig.text(0.072, 0.983, "Ionian Geological Survey", fontsize=13, color=INK, va='center')
fig.text(0.072, 0.970, "Water Resources Mission Area and Energy Resources Program, with the IOAA", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–32", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. GROSS THEORETICAL HYDROPOWER POTENTIAL, MAIN RIVERS AND THE LARGEST HYDROPOWER REACHES", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
D_ = HZ_['dens'].astype(np.float32)/10; DC_ = np.where(LANDN, np.digitize(D_, T_['dens_bounds']), -1)
img = np.zeros((H, W, 4))
for k in range(len(DCC)): img[DC_ == k] = np.r_[hexrgb(DCC[k]), 1]
if 'ODPI' not in globals(): img[ice] = (1, 1, 1, 1)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[SEA] = (0.88, 0.93, 0.97, 1.0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
RV = LANDN & (QAx >= 150)
r1 = RV & (QAx < 2000); r2 = RV & (QAx >= 2000) & (QAx < 8000); r3 = RV & (QAx >= 8000)
rim = np.zeros((H, W, 4)); rcol = (0.03, 0.19, 0.42, 0.95)
rim[r1] = rcol; rim[ndi.binary_dilation(r2) & LANDICE] = rcol; rim[ndi.binary_dilation(r3, iterations=2) & LANDICE] = rcol
ax.imshow(rim, extent=(0, W, H, 0), interpolation='nearest', zorder=4)
def tri(gw): return 9 if gw >= 10 else (7 if gw >= 5 else (5.5 if gw >= 2 else 4))
for s in SITES:
    ax.plot(s['x'], s['y'], marker='^', ms=tri(s['cap_gw']), color='#c62828', mec='#111', mew=0.6, zorder=7, linestyle='none')
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# cities
TOPS = SITES[:15]
for k, s in enumerate(TOPS, 1):
    ax.text(s['x'] + 12, s['y'] - 10, str(k), fontsize=7.5, fontweight='bold', color='#111', path_effects=[matplotlib.patheffects.withStroke(linewidth=2, foreground='white')], zorder=9)
# scale bar
axpos = ax.get_position(); km_per_fig = 40030/axpos.width
sb = fig.add_axes([0.765, 0.404, (6000*1.12)/km_per_fig, 0.022]); sb.axis('off'); sb.set_xlim(0, 6000*1.12); sb.set_ylim(0, 1)
for i, x0 in enumerate(range(0, 6000, 1000)):
    sb.add_patch(Rectangle((x0, 0.45), 1000, 0.18, facecolor=INK if i % 2 == 0 else 'white', edgecolor=INK, lw=0.6))
    sb.text(x0, 0.95, f"{x0:,}".replace(',', ' '), fontsize=7, ha='center', va='center')
sb.text(6000, 0.95, "6 000 km", fontsize=7, ha='left', va='center')
sb.text(0, 0.05, "SCALE AT THE EQUATOR ≈ 1:" + f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',', ' ') + "   (equirectangular projection)", fontsize=7, va='center')
# ---------- EXPLANATION ----------
EX = fig.add_axes([0.765, 0.44, 0.22, 0.48]); EX.set_xlim(0, 100); EX.set_ylim(0, 100); EX.axis('off')
EX.text(0, 99.5, "EXPLANATION", fontsize=13, fontweight='bold', va='top')
EX.text(0, 94, "Gross theoretical potential, kW per km² of land", fontsize=9.5, fontstyle='italic', va='top'); y = 89
db = T_['dens_bounds']; labs = [f"Under {db[0]}"] + [f"{db[k]}–{db[k+1]}" for k in range(len(db) - 1)] + [f"{db[-1]} or more"]
for k in range(len(DCC))[::-1]:
    EX.add_patch(Rectangle((1, y - 1.2), 7, 2.4, facecolor=DCC[k], edgecolor='#333', lw=0.4))
    EX.text(11, y, labs[k], fontsize=8.0, fontweight='bold', va='center')
    EX.text(100, y, f"{T_['dens_km2'][k]/1e6:.1f} million km²", fontsize=6.9, va='center', ha='right', color='#444'); y -= 3.2
EX.add_patch(Rectangle((1, y - 1.2), 7, 2.4, facecolor='white', edgecolor='#333', lw=0.4)); EX.text(11, y, "Ice sheets and ice caps (left out)", fontsize=8.0, va='center'); y -= 4.4
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.4
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.6 if t2 else 3.2
for lw_, t in ((0.6, "River, 150–2 000 m³/s"), (1.3, "River, 2 000–8 000 m³/s"), (2.2, "River, 8 000 m³/s or more")):
    item(lambda y, lw_=lw_: EX.plot([1, 8], [y, y], color='#08306b', lw=lw_), t)
EX.text(1, y, "Largest hydropower reaches (fall over about 80 km), installed capacity:", fontsize=7.6, va='center', fontweight='bold'); y -= 3.3
for k, (gw, t) in enumerate(((10, "10 GW or more"), (6, "5–10 GW"), (3, "2–5 GW"), (1, "under 2 GW"))):
    xx = 4 + k*24
    EX.plot([xx], [y], marker='^', ms=tri(gw), color='#c62828', mec='#111', mew=0.6); EX.text(xx + 3, y, t, fontsize=7.0, va='center')
y -= 3.4
EX.text(11, y, "Numbered as in table 1", fontsize=6.8, color='#444', va='center'); y -= 4.4
EX.text(0, y, (f"Gross potential: the power of all the river water falling to the\n"
               f"sea, ρ g Q Δh, {fn(T_['gross_twh'])} TWh a year ({fn(T_['gross_gw'])} GW); technical potential\n"
               f"{fn(T_['tech_twh'])} TWh a year. Earth: about 39 000 and 15 800 TWh a year,\n"
               f"from twice the runoff ({fn(T_['runoff_km3'])} km³ a year on Eurth)."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[LANDN] = (0.92, 0.92, 0.90); im[SEA] = (0.90, 0.94, 0.97); im[ice] = (1, 1, 1)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
BT_ = HZ_['btech']; BCL = np.where(LANDN & (BASx > 0), np.digitize(BT_, BB_[1:-1]), -1)
PS_ = HZ_['ps'].astype(int); PCL = np.where(PS_ > 0, PS_ - 1, -1)
RCL = np.where(LANDN & (REGx > 0), REGx.astype(int) - 1, -1)
RLAB = [f"{n.replace(' (snowmelt)', '')} {int(c*100)} %" for n, c in zip(T_['regimes'], T_['cf_reg'])]
SM = [(0.035, 'B_', classimg(BCL, BCC), "B. TECHNICAL POTENTIAL OF THE GREAT BASINS", "TWh a year, the 40 largest basins of SIM 2026–27", BB_, BCC, 'TWh'),
      (0.2785, 'C_', classimg(PCL, PCC), "C. PUMPED-STORAGE TERRAIN", "relief within about 30 km, outside ice and protected areas", ['300–600 m', '600–1 000 m', '1 000 m or more'], PCC, 'cat'),
      (0.522, 'D_', classimg(RCL, RCC), "D. RIVER REGIME AND CAPACITY FACTOR", "regimes of SIM 2026–27; typical share of the year at full output", RLAB, RCC, 'cat')]
for x_, key, img_, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img_, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.0155, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=6.6, color='#555', va='bottom')
    if unit == 'cat':
        nc = 3 if len(bnd) <= 3 else 4
        kb = fig.add_axes([x_, SMY - 0.040, SMW, 0.020]); kb.set_xlim(0, nc); kb.set_ylim(0, 2); kb.axis('off')
        for i, (t, c) in enumerate(zip(bnd, cols)):
            cx, cy = i % nc, 1 - i//nc
            kb.add_patch(Rectangle((cx + 0.02, cy + 0.2), 0.13, 0.6, facecolor=c, edgecolor='#333', lw=0.3)); kb.text(cx + 0.19, cy + 0.5, t, fontsize=5.6, va='center')
        continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:,g}".replace(',', ' '), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: sites ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THE LARGEST HYDROPOWER REACHES", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
COLS = [(0, 'No.', 'left'), (4, 'River', 'left'), (35, 'Nation', 'left'), (60, 'Fall, m', 'right'), (70, 'Flow, m³/s', 'right'),
        (79, 'Mean, MW', 'right'), (88, 'Installed, GW', 'right'), (100, 'TWh a year', 'right')]
for x, tx, ha in COLS: TB.text(x, 83.5, tx, fontsize=7.0, fontweight='bold', va='center', ha=ha)
for r, s in enumerate(TOPS):
    yy = 75 - r*4.55
    vals = [str(r + 1), s['river'].replace('▲ ', '')[:38], s['nation'].replace('-', ' '), fn(s['head']), fn(s['q']), fn(s['mean_mw']), f"{s['cap_gw']:.1f}", f"{s['twh']:.1f}"]
    for (x, _, ha), v in zip(COLS, vals):
        TB.text(x, yy, v, fontsize=6.8, va='center', ha=ha, fontweight='bold' if x == 0 else 'normal', color='#333' if x == 35 else INK)
yb = 75 - 14*4.55 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, (f"Reaches of rivers of 50 m³/s or more, at least 250 km apart, ranked by the power of their fall over about 80 km (a cascade of plants where the fall is\n"
                      f"great); 88 % efficiency; installed capacity from the capacity factor of the regime. The 60 reaches of the map: {fn(T_['sites_gw'])} GW, {fn(T_['sites_twh'])} TWh a year."),
        fontsize=6.0, color='#444', va='top', linespacing=1.3)
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. HYDROPOWER POTENTIAL BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
C2 = [(0, 'Nation', 'left'), (35, 'Gross', 'right'), (47, 'Technical', 'right'), (60, 'kWh/person', 'right'), (64, 'Main basin', 'left')]
for x, tx, ha in C2: T2.text(x, 83, tx, fontsize=7.2, fontweight='bold', va='center', ha=ha)
for r, n in enumerate(HJ['nations'][:14]):
    yy = 73 - r*4.6
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.0, va='center')
    T2.text(35, yy, f"{n['gross']:,.0f}".replace(',', ' '), fontsize=7.0, va='center', ha='right')
    T2.text(47, yy, f"{n['tech']:,.0f}".replace(',', ' '), fontsize=7.0, va='center', ha='right', fontweight='bold')
    T2.text(60, yy, '–' if n['kwh_cap'] is None else f"{n['kwh_cap']:,.0f}".replace(',', ' '), fontsize=7.0, va='center', ha='right')
    T2.text(64, yy, (n['river'] or '–').replace(' River', '')[:22], fontsize=6.6, va='center', color='#333')
yb = 73 - 13*4.6 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "TWh a year. Main basin: of the 40 great basins, the one with most of\nthe nation's technical potential. Wind and sun: IOAA Plates 21 and 13.", fontsize=6.0, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "HYDROPOWER POTENTIAL OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Gross and Technical Potential, the Largest\nReaches and Pumped-Storage Terrain", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Shih-Chieh Kao-Romano, Giulia Hoes Nakamura, Erik Lehner-Sato,\nand Paola Ferrante Ono", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km. Drainage\n"
         "and discharge of SIM 2026–27 (runoff of IOAA Plate 2c), elevation of the IGS base\n"
         "map. Technical potential: 40 % of the gross on rivers of 2 m³/s or more outside\n"
         f"ice and protected areas (Plate 6). For comparison, the wind of Plate 21 offers about\n"
         f"{fn(T_['wind_twh'])} and the sun of Plate 13 {fn(T_['solar_twh'])} TWh a year; water is the one that stores.\n"
         "A guide for the lore to where dams and reservoirs make sense, not a list of works.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Hoes-Nakamura, O.A.C., Meijer, L.J.J., van der Ent, R.J., and van de Giesen, N.C., 2017, Systematic\n   high-resolution assessment of global hydropower potential: PLoS ONE of Ionio, v. 12, e0171844.",
"Kao-Romano, S.-C., and others, 2014, New stream-reach development—A comprehensive assessment of\n   hydropower energy potential: Ionian National Laboratory, ORNL/TM-2013/514, 155 p.",
"Ionian Hydropower Association, 2025, World Hydropower Outlook: London, 64 p.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–32", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_hydropower_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
