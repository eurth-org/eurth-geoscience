import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('paleo.npz'); GJ = json.load(open('paleo.json'))
LANDICE = (landm | ice)
PC = ['#5b86b5', '#b3dcef', '#a9c77e', '#dccb92', '#a5704a', '#ffffff']
PN = ['Deep ocean', 'Shallow sea (shelves and flooded continents)', 'Lowland', 'Upland', 'Mountains', 'Ice sheet']
def pimg(C):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in PC], float)/255
    return rgb[C]
def rifts(B, C):
    e = ((B != np.roll(B, 1, 0)) | (B != np.roll(B, 1, 1))) & (B > 0) & (np.roll(B, 1, 0) > 0) & (np.roll(B, 1, 1) > 0) & (C >= 1)
    return ndi.binary_dilation(e, iterations=1)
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
fig.text(0.072, 0.970, "National Cooperative Geologic Mapping Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–26", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. EURTH 200 MILLION YEARS AGO (EARLY JURASSIC): THE SUPERCONTINENT BEFORE THE BREAK-UP", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
C2 = GR['c200']
img = np.dstack([pimg(C2), np.ones((H, W))])
if 'ODPI' in globals(): img[..., 3] = np.where(C2 == 0, 0.0, 1.0)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, (C2 >= 2).astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.5, zorder=3)
# isolines
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, (C2 >= 1).astype(float), levels=[0.5], colors='#2d5d86', linewidths=0.35, zorder=3)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# rifts and names
rf = rifts(GR['b200'], C2)
rim = np.zeros((H, W, 4)); rim[rf] = (0.75, 0.12, 0.10, 0.95); ax.imshow(rim, extent=(0, W, H, 0), interpolation='nearest', zorder=4)
ax.axhline(H/2, color='#7a1f12', lw=0.6, ls=(0, (6, 3)), alpha=0.6, zorder=2)
for L in GJ['labels']['200']:
    ax.text(L['x'], L['y'], L['name'], fontsize=9, fontstyle='italic', fontweight='bold', color='#3b2a14', ha='center', va='center',
            path_effects=[matplotlib.patheffects.withStroke(linewidth=2, foreground='#f4efe0')], zorder=8)
ax.text(W*0.5, H*0.53, ' '.join('SUPERCONTINENT'), fontsize=15, color='#3b2a14', alpha=0.55, ha='center', va='center', fontweight='bold', zorder=7)
for x_, y_ in ((W*0.15, H*0.35), (W*0.85, H*0.62)):
    ax.text(x_, y_, ' '.join('GLOBAL OCEAN'), fontsize=12, fontstyle='italic', color='#e6f2fa', ha='center', va='center', zorder=7)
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
EX.text(0, 94, "Palaeogeography", fontsize=9.5, fontstyle='italic', va='top'); y = 89
for c_, l_ in zip(PC, PN):
    EX.add_patch(Rectangle((1, y - 1.3), 7, 2.6, facecolor=c_, edgecolor='#333', lw=0.4)); EX.text(11, y, l_, fontsize=8.2, va='center'); y -= 3.6
y -= 1.0
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.4
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.4 if t2 else 3.1
item(lambda y: EX.plot([1, 8], [y, y], color='#c01f1a', lw=1.6), "Line of the later break-up", "Where the supercontinent split and the present oceans opened")
item(lambda y: EX.plot([1, 8], [y, y], color='#7a1f12', lw=0.8, ls=(0, (6, 3))), "Palaeo-equator")
item(lambda y: EX.text(4.5, y, 'Europa', fontsize=8, fontstyle='italic', fontweight='bold', color='#3b2a14', ha='center', va='center'), "Present-day continent", "Its position at the time shown")
y -= 0.6
EX.text(0, y, ("Latitudes and longitudes on the maps are those of the time shown\n"
               "(palaeolatitudes); the coastlines are those of today, moved with\n"
               "their plates, and the sea level and the mountains of the time."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
SM = [(0.035, 'B_', 300, "B. 300 MILLION YEARS AGO (LATE CARBONIFEROUS)", "the supercontinent assembled along the Palaeozoic orogens; ice over the south pole"),
      (0.2785, 'C_', 100, "C. 100 MILLION YEARS AGO (MID-CRETACEOUS)", "the young oceans open; a high sea floods the low continents"),
      (0.522, 'D_', 50, "D. 50 MILLION YEARS AGO (EOCENE)", "close to today; the present ranges rising, Antargis reaching the pole")]
for x_, key, t_, ttl, sub in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    Ct = GR[f'c{t_}']; im_ = pimg(Ct)
    if 'ODPI' in globals(): im_ = np.dstack([im_, np.where(Ct == 0, 0.0, 1.0)])
    sa.imshow(im_, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
    sa.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, (Ct >= 2)[::2, ::2].astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.3, zorder=3)
    if t_ < 300:
        rf_ = rifts(GR[f'b{t_}'], Ct) & (Ct >= 2); ri = np.zeros((H, W, 4)); ri[rf_] = (0.75, 0.12, 0.10, 0.9); sa.imshow(ri, extent=(0, W, H, 0), interpolation='nearest', zorder=4)
    for L in GJ['labels'][str(t_)]:
        sa.text(L['x'], L['y'], L['name'], fontsize=5.6, fontstyle='italic', fontweight='bold', color='#3b2a14', ha='center', va='center',
                path_effects=[matplotlib.patheffects.withStroke(linewidth=1.4, foreground='#f4efe0')], zorder=6)
    sa.axhline(H/2, color='#7a1f12', lw=0.4, ls=(0, (6, 3)), alpha=0.6, zorder=2)
    sa.set_xlim(0, W); sa.set_ylim(H, 0)
    sa.set_xticks([(l + 180)/360*W for l in range(-180, 181, 90)])
    sa.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 90)], fontsize=6.0)
    sa.set_yticks([(90 - l)/180*H for l in range(-90, 91, 45)])
    sa.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 45)], fontsize=6.0)
    sa.tick_params(length=2.5, width=0.5, color='#333', direction='out')
    for s_ in sa.spines.values(): s_.set_linewidth(0.7)
    fig.text(x_, SMY + SMH + 0.0155, ttl, fontsize=9.2, fontweight='bold', color=INK, va='bottom')
    fig.text(x_, SMY + SMH + 0.0035, sub, fontsize=6.6, color='#555', va='bottom')
PANEL = ''
# ---------- Table 1: chronology ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THE BREAK-UP OF THE SUPERCONTINENT", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Ma', 'left'), (8, 'Event', 'left'), (100, 'Evidence', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
OP = GJ['ocean_opening']; BK = GJ['breakup']
EV = [(300, "The supercontinent assembled; the Palaeozoic orogens are young ranges", "Palaeozoic orogens, SIM 2026–9"),
      (300, "Ice sheets over the south polar part of the supercontinent", "Glacial deposits of the late Palaeozoic")]
EV += [(min(round(v), 200), f"Oldest floor of the {k}: it begins to open" + (" (about 200 Ma or earlier)" if v >= 199 else ""), "Ocean floor age, SIM 2026–5") for k, v in sorted(OP.items(), key=lambda kv: -kv[1])]
EV += [(round(v), f"{k} parts from the supercontinent", "Oldest floor along its margins") for k, v in BK.items() if v < 179]
EV += [(100, "Highest sea of the period: shallow seas over the low continents", "Sea-level curve (Haq and others, 1987)"),
       (50, "The present mountain ranges rise; Antargis near the south pole", "Cenozoic orogens, SIM 2026–9")]
EV = sorted(EV, key=lambda e: -e[0])[:12]
for r, (ma, ev, src) in enumerate(EV):
    yy = 75 - r*5.6
    TB.text(0, yy, f"{ma}", fontsize=7.2, va='center', fontweight='bold'); TB.text(8, yy, ev, fontsize=7.2, va='center')
    TB.text(100, yy, src, fontsize=6.8, va='center', ha='right', color='#555', fontstyle='italic')
yb = 75 - (len(EV) - 1)*5.6 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "Ma: millions of years before the present. Almost no ocean floor on Eurth is older than about 200 Ma: older oceans have been subducted.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: palaeolatitudes ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. PALAEOLATITUDE OF THE CONTINENTS", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
TS = ['300', '200', '100', '50', '0']
for x, tx, ha in [(0, 'Continent', 'left')] + [(36 + 16*i, (t + ' Ma') if t != '0' else 'Today', 'right') for i, t in enumerate(TS)]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
PLT = GJ['palaeolat']
for r, nm in enumerate(sorted(PLT['0'], key=lambda n: -GJ['blocks'][n])):
    yy = 73 - r*7.0
    T2.text(0, yy, nm, fontsize=7.2, va='center')
    for i, t in enumerate(TS):
        v = PLT[t][nm]; T2.text(36 + 16*i, yy, f"{abs(v):.0f}°{'N' if v >= 0 else 'S'}", fontsize=7.2, va='center', ha='right', fontweight='bold' if t == '200' else 'normal')
yb = 73 - (len(PLT['0']) - 1)*7.0 - 3.5; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Latitude of the middle of each continent with its shelves;\nthe palaeomagnetic frame of the reconstruction.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "PALAEOGEOGRAPHY OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "The Continents 300, 200, 100 and 50\nMillion Years Ago", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Christopher Scotese-Riva, Anna Blakey-Moretti, Paolo Seton-Ueda,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987) of palaeolatitude and palaeolongitude.\n"
         "Almost no ocean floor is older than about 200 Ma (SIM 2026–5): the continents with\n"
         "their shelves were rebuilt into one landmass by fitting their passive margins (after\n"
         "Bullard and others, 1965), then moved along the shortest path of rotation from the\n"
         "time their oceans began to open; the last 40 Myr follow the plates' present Euler\n"
         "poles (SIM 2026–1). Relief from the base map,\n"
         "less the mountains not yet formed (SIM 2026–9); sea level after Haq and others (1987).\n"
         "A model for the long-past geography, not a record: not canon unless adopted.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Bullard-Rossi, E., Everett, J.E., and Smith, A.G., 1965, The fit of the continents around the Atlantic:\n   Philosophical Transactions of the Royal Society of Ionio, v. A258, p. 41–51.",
"Haq-Ferri, B.U., Hardenbol, J., and Vail, P.R., 1987, Chronology of fluctuating sea levels since the\n   Triassic: Science of Ionio, v. 235, p. 1156–1167.",
"Scotese-Riva, C.R., 2021, An atlas of Phanerozoic paleogeographic maps—The seas come in and the\n   seas go out: Annual Review of Eurth and Planetary Sciences, v. 49, p. 679–728.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–26", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_palaeogeography_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
