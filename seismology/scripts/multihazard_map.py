import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('multihazard.npz'); GJ = json.load(open('multihazard.json'))
LANDICE = (landm | ice); LANDN = landm & ~ice; SEA = ~LANDICE
def hexrgb(c): return np.array([int(c[i:i+2], 16) for i in (1, 3, 5)], float)/255
MCC = ['#ffffcc', '#fed976', '#fd8d3c', '#e31a1c', '#800026']
NCC = ['#f2f0f7', '#cbc9e2', '#9e9ac8', '#756bb1', '#54278f']
HCC = ['#7b3294', '#d7301f', '#2c7fb8', '#41ab5d', '#1d4f9c', '#a6611a']
EB_ = [0, 1, 10, 50, 200, 1000, 1e7]; ECC = ['#fee5d9', '#fcbba1', '#fc9272', '#fb6a4a', '#de2d26', '#a50f15']
DENSx = np.load('landcover.npz')['density'].astype(np.float32)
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
fig.text(0.072, 0.970, "Natural Hazards Mission Area, with the IOAA", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–31", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. MULTI-HAZARD INDEX: EARTHQUAKES, VOLCANOES, TSUNAMIS, TROPICAL CYCLONES, FLOODS AND LANDSLIDES", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
M_ = GR['mhi'].astype(np.float32)/10; MC_ = np.where(LANDN, np.digitize(M_, GJ['bounds'][1:-1]), -1)
img = np.zeros((H, W, 4))
for k in range(5): img[MC_ == k] = np.r_[hexrgb(MCC[k]), 1]
img[ice] = (1, 1, 1, 1)
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[SEA] = (0.88, 0.93, 0.97, 1.0)
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
yy_, xx_ = np.mgrid[0:H, 0:W]
hot = (GR['nhigh'] >= 2) & ((xx_ % 5 == 0) & (yy_ % 5 == 0))
him = np.zeros((H, W, 4)); him[ndi.binary_dilation(hot)] = (0.05, 0.05, 0.05, 0.85); ax.imshow(him, extent=(0, W, H, 0), interpolation='nearest', zorder=3)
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
CITYx = {c['name'] + '|' + c['nation']: c for c in json.load(open('cities_2026.json'))['cities']}
TOPC = []
for c in sorted(GJ['cities'], key=lambda c: -c['mhi']):
    cc = CITYx[c['name'] + '|' + c['nation']]
    if any(abs(cc['x'] - a) < 60 and abs(cc['y'] - b) < 30 for a, b, _ in TOPC): continue
    TOPC.append((cc['x'], cc['y'], c))
    if len(TOPC) == 12: break
for k, (x, y, c) in enumerate(TOPC, 1):
    ax.plot(x, y, 'o', ms=4.5, color='white', mec='#111', mew=0.8, zorder=8)
    ax.text(x + 14, y - 12, str(k), fontsize=7.5, fontweight='bold', color='#111', path_effects=[matplotlib.patheffects.withStroke(linewidth=2, foreground='white')], zorder=9)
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
EX.text(0, 94, "Multi-hazard index (0 to 10)", fontsize=9.5, fontstyle='italic', va='top'); y = 89
T_ = GJ['total']; bb = GJ['bounds']
for k, nm in enumerate(GJ['classes'][::-1]):
    kk = 4 - k
    EX.add_patch(Rectangle((1, y - 1.2), 7, 2.4, facecolor=MCC[kk], edgecolor='#333', lw=0.4))
    EX.text(11, y, f"{nm}", fontsize=8.2, fontweight='bold', va='center'); EX.text(30, y, f"{bb[kk]:g} – {min(bb[kk + 1], 10):g}", fontsize=7.4, va='center', color='#444')
    EX.text(100, y, f"{T_['mcl_km2'][kk]/1e6:.1f} million km², {T_['people_by_class'][kk]/1e6:,.0f} million people".replace(',', ' '), fontsize=6.9, va='center', ha='right', color='#444'); y -= 3.4
y -= 1.0
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.4
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=7.8, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.6, t2, fontsize=6.8, color='#444', va='center')
    y -= 4.6 if t2 else 3.2
item(lambda y: EX.scatter(np.linspace(1.5, 7.5, 5), [y]*5, s=2.5, c='#111'), "Multi-hazard hotspot", "Two or more hazards reach high (6 or more)")
item(lambda y: EX.plot([4.5], [y], 'o', ms=4.5, color='white', mec='#111', mew=0.8), "City among the most exposed", "Numbered as in table 1")
y -= 0.6
EX.text(0, y, "The six hazards and their scores of 6 (high) and 10", fontsize=8.6, fontstyle='italic', va='top'); y -= 4.0
ROWS = [("Earthquake", "PGA 10% in 50 years 0.2 g / 0.45 g", "SIM 2026–17"), ("Volcano", "ash, eruption reach of the volcanoes", "SIM 2026–18"),
        ("Tsunami", "maximum-credible run-up 2 m / 8 m", "SIM 2026–7"), ("Tropical cyclone", "100-year wind 43 m/s / 65 m/s", "Plate 10b"),
        ("Flood", "500-year zone 5, 100-year zone 8", "SIM 2026–29"), ("Landslide", "susceptibility high / very high", "SIM 2026–19")]
for k, (nm, th, src) in enumerate(ROWS):
    EX.add_patch(Rectangle((1, y - 0.9), 4, 1.8, facecolor=HCC[k], edgecolor='#333', lw=0.3))
    EX.text(7, y, nm, fontsize=7.4, va='center', fontweight='bold'); EX.text(30, y, th, fontsize=6.8, va='center'); EX.text(100, y, src, fontsize=6.6, va='center', ha='right', color='#555'); y -= 2.8
y -= 0.8
EX.text(0, y, ("Index: half the highest score and half the mean of the three highest,\n"
               "after the hotspots of Dilley and others (2005) and the INFORM index."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); im[LANDN] = (0.92, 0.92, 0.90); im[SEA] = (0.90, 0.94, 0.97); im[ice] = (1, 1, 1)
    m = cls >= 0; im[m] = rgb[cls[m]]; return im
NH_ = GR['nhigh'].astype(int); DOM_ = GR['dominant'].astype(int)
EXP = np.where(LANDN & (MC_ >= 3), DENSx, -1)
SM = [(0.035, 'B_', classimg(np.where(LANDN, np.clip(NH_, 0, 4), -1), NCC), "B. NUMBER OF HIGH HAZARDS", "how many of the six hazards reach a score of 6 or more", ['0', '1', '2', '3', '4+'], NCC, 'cat'),
      (0.2785, 'C_', classimg(np.where(DOM_ > 0, DOM_ - 1, -1), HCC), "C. MAIN HAZARD", "the hazard with the highest score, where it reaches 3", GJ['hazards'], HCC, 'cat'),
      (0.522, 'D_', classimg(np.where(EXP >= 0, np.digitize(EXP, EB_[1:-1]), -1), ECC), "D. PEOPLE EXPOSED", "population density in the high and very high classes (SIM 2026–30), people per km²", EB_, ECC, '/km²')]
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
        if key == 'B_':
            kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, 5); kb.set_ylim(0, 1); kb.axis('off')
            for i, (t, c) in enumerate(zip(bnd, cols)): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3)); kb.text(i + 0.5, -0.35, t, fontsize=5.8, ha='center', va='top')
            continue
        kb = fig.add_axes([x_, SMY - 0.040, SMW, 0.020]); kb.set_xlim(0, 3); kb.set_ylim(0, 2); kb.axis('off')
        for i, (t, c) in enumerate(zip(bnd, cols)):
            cx, cy = i % 3, 1 - i//3
            kb.add_patch(Rectangle((cx + 0.02, cy + 0.2), 0.13, 0.6, facecolor=c, edgecolor='#333', lw=0.3)); kb.text(cx + 0.19, cy + 0.5, t, fontsize=5.8, va='center')
        continue
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:,g}".replace(',', ' '), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: cities ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THE MOST EXPOSED CITIES", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
hx = [36 + 9*k for k in range(6)]
for x, tx, ha in [(0, 'No.', 'left'), (4, 'City', 'left'), (19, 'Nation', 'left'), (33, 'Index', 'right')] + [(hx[k] + 4, h[:4] + '.' if len(h) > 6 else h, 'center') for k, h in enumerate(GJ['hazards'])] + [(100, '', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.0, fontweight='bold', va='center', ha=ha)
for r, (x, y, c) in enumerate(TOPC):
    yy = 75 - r*5.6
    TB.text(0, yy, str(r + 1), fontsize=7.2, va='center', fontweight='bold'); TB.text(4, yy, c['name'] + (' (capital)' if c['capital'] else ''), fontsize=7.2, va='center')
    TB.text(19, yy, c['nation'].replace('-', ' '), fontsize=7.0, va='center', color='#333'); TB.text(33, yy, f"{c['mhi']:.1f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
    for k, v in enumerate(c['scores']):
        TB.add_patch(Rectangle((hx[k] + 1, yy - 1.6), 6, 3.2, facecolor=MCC[min(4, int(np.digitize(v, GJ['bounds'][1:-1])))], edgecolor='#999', lw=0.2))
        TB.text(hx[k] + 4, yy, f"{v:.0f}", fontsize=6.6, va='center', ha='center', color='white' if v >= 4 else '#222', fontweight='bold' if v >= 6 else 'normal')
yb = 75 - 11*5.6 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, "Cities of the political map with the highest index, at least 600 km apart; the score of each hazard there, 0 to 10.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: nations ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. PEOPLE AT RISK BY NATION", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Nation', 'left'), (36, 'Millions', 'right'), (46, 'Land', 'right'), (54, 'Index', 'right'), (57, 'Main hazards', 'left')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
NTt = sorted(GJ['nations'], key=lambda n: -n['people_high'])[:14]
for r, n in enumerate(NTt):
    yy = 73 - r*5.0
    T2.text(0, yy, n['name'].replace('-', ' '), fontsize=7.2, va='center')
    T2.text(36, yy, f"{n['people_high']/1e6:.1f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
    T2.text(46, yy, f"{100*n['high']:.0f}%", fontsize=7.2, va='center', ha='right'); T2.text(54, yy, f"{n['mhi']:.1f}", fontsize=7.2, va='center', ha='right')
    T2.text(57, yy, ', '.join(m.replace('Tropical cyclone', 'Cyclone') for m in n['main']), fontsize=6.8, va='center')
yb = 73 - 13*5.0 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Millions of people in the high and very high classes; share of the land\nin them; mean index; hazards reaching high on most land.", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "MULTI-HAZARD MAP OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Earthquakes, Volcanoes, Tsunamis, Tropical\nCyclones, Floods and Landslides", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Maxx Dilley-Ferraro, Elena Takeda-Moretti, Kenji Smith-Morandi,\nand Lorenzo Takeda Bianchi", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences and the IOAA", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "A synthesis of the hazard maps of the IGS (SIM 2026–7, –17a, –17b, –18, –19, –29)\n"
         "and of IOAA Plate 10b: each hazard scored 0–10 on fixed thresholds of its intensity,\n"
         "the index from the highest scores (Dilley and others, 2005; INFORM, 2023). People\n"
         f"from SIM 2026–30: {(GJ['total']['people_by_class'][3] + GJ['total']['people_by_class'][4])/1e9:.2f} billion of {GJ['total']['people']/1e9:.2f} billion live in the high and very high classes.\n"
         "A guide for the lore to where cities and works face the most hazards.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Dilley-Ferraro, M., Chen, R.S., Deichmann, U., Lerner-Lam, A.L., and Arnold, M., 2005, Natural disaster\n   hotspots—A global risk analysis: Washington, World Bank of Ionio, 132 p.",
"INFORM, 2023, INFORM Risk Index—Concept and methodology, version 2023: Joint Research Centre of the\n   Ionian Commission, 88 p.",
"UNDRR, 2022, Global Assessment Report on Disaster Risk Reduction: Geneva, United Nations Office for\n   Disaster Risk Reduction, 256 p. (edition of Ionio).",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–31", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_multihazard_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
