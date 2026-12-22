import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('gw.npz'); GJ = json.load(open('gw.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice; SEA = ~LANDICE
CB = [['#dcedf8', '#acd3ec', '#72b1da', '#3d87c3', '#1b5a99'],
      ['#e3f1da', '#badca2', '#88c36c', '#57a040', '#2f7124'],
      ['#f6ebd9', '#ecd3ae', '#d9ae7a', '#ba844c', '#8a5a2b']]
RIV = np.load('geo_rivers8.npy').reshape(H, 2, W, 2).max(axis=(1, 3)) > 0
def hexrgb(c): return np.array([int(c[i:i+2], 16) for i in (1, 3, 5)], float)/255
RB2_ = [0, 2, 20, 100, 300, 2000]; RC2_ = ['#f2f2f2', '#c9e2f2', '#8cc2e4', '#4895cc', '#1c5d9e']
PCB_ = [0, 500, 1000, 2500, 5000, 10000, 1e9]; PCC_ = ['#b2182b', '#ef8a62', '#fddbc7', '#d1e5f0', '#67a9cf', '#2166ac']
TPAL = ['#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00', '#a65628', '#f781bf', '#1b9e77', '#d95f02', '#7570b3', '#e7298a', '#66a61e', '#e6ab02', '#a6761d', '#1f78b4', '#b2df8a', '#fb9a99']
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
fig.text(0.072, 0.970, "Water Resources Mission Area, with the Ionian Oceanic and Atmospheric Administration", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Joint IGS–IOAA Map 2026–1", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. GROUNDWATER RESOURCES: HYDROGEOLOGICAL SETTINGS AND GROUNDWATER RECHARGE", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
ST_ = GR['setting']; RC_ = GR['rclass']
img = np.zeros((H, W, 4))
for si in (1, 2, 3):
    for ri in range(5):
        m = (ST_ == si) & (RC_ == ri); img[m, :3] = hexrgb(CB[si - 1][ri]); img[m, 3] = 1
img[ice] = (1, 1, 1, 1)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[SEA] = (0.90, 0.94, 0.97, 1.0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
yy_, xx_ = np.mgrid[0:H, 0:W]
sal = GR['saline'] & (((xx_ + yy_) % 9) < 2)
him = np.zeros((H, W, 4)); him[sal] = (0.85, 0.15, 0.55, 0.9); him[RIV & LANDN] = (0.20, 0.45, 0.80, 0.8)
ax.imshow(him, extent=(0, W, H, 0), interpolation='nearest', zorder=3)
TBm = GR['trans'] > 0
ax.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, TBm[::2, ::2].astype(float), levels=[0.5], colors='#7a0f3a', linewidths=0.8, linestyles='dashed', zorder=4)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# basin numbers
for b_ in GJ['basins']:
    ax.text(b_['x'], b_['y'], str(b_['n']), fontsize=7.5 if b_['n'] <= 14 else 6.2, fontweight='bold', color='#0b2a55', ha='center', va='center',
            path_effects=[matplotlib.patheffects.withStroke(linewidth=2.2, foreground='white')], zorder=8)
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
EX.text(0, 94, "Hydrogeological setting and groundwater recharge", fontsize=9.5, fontstyle='italic', va='top')
EX.text(44, 89.5, "Recharge, mm a year", fontsize=7.4, ha='left', va='center', color='#333')
cx0 = 44; cw = 11
for ri, t_ in enumerate(['< 2', '2–20', '20–100', '100–300', '> 300']):
    EX.text(cx0 + ri*cw + cw/2, 86.3, t_, fontsize=6.8, ha='center', va='center')
y = 82.5
for si, nm in enumerate(GJ['settings']):
    EX.text(0, y, nm.replace('Areas of ', 'Areas of\n'), fontsize=7.8, fontweight='bold', va='center', linespacing=1.1)
    for ri in range(5): EX.add_patch(Rectangle((cx0 + ri*cw + 0.5, y - 2.3), cw - 1, 4.6, facecolor=CB[si][ri], edgecolor='#333', lw=0.4))
    y -= 6.4
for ri, t_ in enumerate(['very low', 'low', 'medium', 'high', 'very high']): EX.text(cx0 + ri*cw + cw/2, y + 2.6, t_, fontsize=6.2, color='#555', ha='center', va='top')
y -= 3.5
EX.text(0, y, ("Major groundwater basins: the large porous aquifer systems of\n"
               "SIM 2026–16, with extensive, productive aquifers. Complex structure:\n"
               "karst, fractured and smaller porous aquifers next to poor ones.\n"
               "Local and shallow aquifers: minor aquifers of local extent and\n"
               "strata nearly without groundwater."), fontsize=7.0, color='#333', va='top', linespacing=1.3); y -= 15.5
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.4
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.4 if t2 else 3.1
item(lambda y: EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor='white', edgecolor='#d02a8c', lw=0.4, hatch='////')), "Saline or brackish groundwater", "From SIM 2026–16")
item(lambda y: EX.plot([1, 8], [y, y], color='#7a0f3a', lw=0.9, ls='--'), "Transboundary aquifer system", "Shared by two or more nations (map D)")
item(lambda y: EX.text(4.5, y, '7', fontsize=8, fontweight='bold', color='#0b2a55', ha='center', va='center'), "Major groundwater basin", "Numbered as in table 1")
item(lambda y: EX.plot([1, 8], [y, y], color='#3373cc', lw=0.9), "River")
item(lambda y: EX.add_patch(Rectangle((1, y - 1.1), 7, 2.2, facecolor='white', edgecolor='#333', lw=0.4)), "Glacier or ice sheet")
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[LANDN] = (0.86, 0.86, 0.84); im[SEA] = (0.90, 0.94, 0.97); im[ice] = (1, 1, 1)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
REC_ = GR['recharge'].astype(np.float32); PCx = GR['percap']
tcl = np.where(GR['trans'] > 0, (GR['trans'] - 1) % len(TPAL), -1)
imD = classimg(np.where(LANDN, -1, -1), ['#ffffff']); imD[LANDN] = (0.93, 0.92, 0.89)
m_ = tcl >= 0; imD[m_] = np.array([hexrgb(c) for c in TPAL])[tcl[m_]]
SM = [(0.035, 'B_', classimg(np.where(LANDN, np.digitize(REC_, RB2_[1:-1]), -1), RC2_), "B. GROUNDWATER RECHARGE", "mean diffuse recharge from IOAA Plate 2c, mm a year", RB2_, RC2_, 'mm'),
      (0.2785, 'C_', classimg(np.where(LANDN & ~np.isnan(PCx), np.digitize(np.nan_to_num(PCx), PCB_[1:-1]), -1), PCC_), "C. RENEWABLE GROUNDWATER PER PERSON", "recharge of each nation divided by its population, m³ a year; grey: unclaimed land, no figure", PCB_, PCC_, 'm³'),
      (0.522, 'D_', imD, "D. TRANSBOUNDARY AQUIFER SYSTEMS", "major groundwater basins shared by two or more nations, numbered as in table 1", None, None, '')]
for x_, key, img_, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img_, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LANDICE[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    if key == 'C_':
        sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, NATIONS_[::2, ::2] if 'NATIONS_' in globals() else np.zeros((H//2, W//2)), levels=[0.5], colors='#555', linewidths=0.2, zorder=3)
    if key == 'D_':
        for b_ in GJ['basins']:
            if b_['trans']: sa.text(b_['x'], b_['y'], str(b_['n']), fontsize=5.4, fontweight='bold', ha='center', va='center', path_effects=[matplotlib.patheffects.withStroke(linewidth=1.4, foreground='white')], zorder=6)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.0155, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=6.6, color='#555', va='bottom')
    if bnd is None:
        fig.text(x_ + 0.02, SMY - 0.026, f"{sum(b['trans'] for b in GJ['basins'])} of the {len(GJ['basins'])} major basins are shared; grey: no shared basin", fontsize=6.4, color='#444')
        continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:,g}".replace(',', ' '), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: basins ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. MAJOR GROUNDWATER BASINS", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (4, 'Aquifer system', 'left'), (30, 'Nations', 'left'), (68, 'Million km²', 'right'), (79, 'Recharge, mm/a', 'right'), (90, 'Renewable, km³/a', 'right'), (100, 'Stored, 1 000 km³', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.2, fontweight='bold', va='center', ha=ha)
for r, b_ in enumerate(GJ['basins'][:12]):
    yy = 75 - r*5.6
    TB.text(0, yy, str(b_['n']), fontsize=7.2, va='center', fontweight='bold'); TB.text(4, yy, b_['name'].replace(' Aquifer System', ''), fontsize=7.2, va='center')
    nts = b_['nations'][:3]; ntx = (', '.join(nts) + (' and others' if len(b_['nations']) > 3 else '')) if nts else 'unclaimed land'
    TB.text(30, yy, ntx, fontsize=6.9, va='center', color='#333', fontstyle='italic' if not nts else 'normal')
    TB.text(68, yy, f"{b_['area']/1e6:.2f}", fontsize=7.2, va='center', ha='right')
    TB.text(79, yy, f"{b_['rec']:.0f}", fontsize=7.2, va='center', ha='right')
    TB.text(90, yy, f"{b_['renew']:.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(100, yy, f"{b_['vol']/1e3:,.0f}".replace(',', ' '), fontsize=7.2, va='center', ha='right')
yb = 75 - 11*5.6 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "The twelve largest of the " + str(len(GJ['basins'])) + " aquifer systems of SIM 2026–16. Renewable: mean recharge over the basin; stored: groundwater in the upper 2 km.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. RENEWABLE GROUNDWATER BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (52, 'km³ a year', 'right'), (76, 'm³ per person', 'right'), (100, 'In basins', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
NTt = sorted(GJ['nations'], key=lambda n: -n['renew'])[:14]
for r, n in enumerate(NTt):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    T2.text(52, yy, f"{n['renew']:.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
    T2.text(76, yy, (f"{n['percap']:,.0f}".replace(',', ' ') if n['percap'] else '–'), fontsize=7.2, va='center', ha='right')
    T2.text(100, yy, f"{100*n['basin']:.0f}%", fontsize=7.2, va='center', ha='right')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Mean recharge over the national land; per person from the populations\nof the interactive map; in basins: share of the land over a major basin.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "GROUNDWATER RESOURCES OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Hydrogeological Settings, Groundwater Recharge\nand Transboundary Aquifers", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Andrea Richts-Galli, Wilhelm Struckmeier-Conti, Chiara Döll-Ueda,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "A joint map of the IGS and the IOAA, in the style of WHYMAP", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Aquifers from IGS SIM 2026–16 (after the IAH/UNESCO legend); groundwater recharge\n"
         "from IOAA Plate 2c; in the style of the WHYMAP map of the groundwater resources\n"
         "of the world (BGR and UNESCO, 2008) and its transboundary aquifers (IGRAC).\n"
         "Renewable groundwater " + f"{GJ['total']['renew']:,.0f}".replace(',', ' ') + " km³ a year; stored in the upper 2 km " + f"{GJ['total']['stored']/1e6:.1f}" + " million km³.\n"
         "Major basins " + f"{GJ['total']['set_km2'][0]/1e6:.1f}" + ", complex structure " + f"{GJ['total']['set_km2'][1]/1e6:.1f}" + ", local aquifers " + f"{GJ['total']['set_km2'][2]/1e6:.1f}" + " million km².")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"BGR and UNESCO, 2008, Groundwater resources of the world, 1:25 000 000: WHYMAP, Hannover\n   and Paris (edition of Ionio).",
"Döll-Ueda, P., and Fiedler, K., 2008, Global-scale modeling of groundwater recharge: Hydrology\n   and Eurth System Sciences, v. 12, p. 863–885.",
"Richts-Galli, A., Struckmeier, W.F., and Zaepke, M., 2011, WHYMAP and the groundwater resources\n   map of the world 1:25,000,000: in Sustaining Groundwater Resources, Springer, p. 159–173.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  JOINT IGS–IOAA MAP 2026–1", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_groundwater_resources_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
