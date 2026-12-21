import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from scipy import ndimage as ndi
Z = np.load('physio.npz'); J = json.load(open('physio.json'))
P = Z['province'].astype(np.int32); SEC = Z['section'].astype(np.int32); DV = Z['division'].astype(np.int32)
PROV = J['provinces']; DIVS = J['divisions']
LANDICE = (landm | ice)
GCOL = {'Mountain System': '#e39a73', 'Highlands': '#dcc47c', 'Plateaus': '#e7b3c6', 'Interior Plains': '#b9d99a',
        'Coastal Plain': '#a8d2e2', 'Shield': '#c5b7df', 'Ice Plateau': '#eef2f6'}
GORD = ['Mountain System', 'Highlands', 'Plateaus', 'Interior Plains', 'Coastal Plain', 'Shield', 'Ice Plateau']
def hexrgb(h): return np.array([int(h[i:i+2], 16) for i in (1, 3, 5)], float)/255
pc = np.zeros((len(PROV) + 1, 3))
for p in PROV:
    shade = [1.0, 0.90, 1.08][p['n'] % 3]
    pc[p['n']] = np.clip(hexrgb(GCOL[p['group']])*shade, 0, 1)
def edges(A):
    e = np.zeros(A.shape, bool)
    e[:, :-1] |= A[:, :-1] != A[:, 1:]; e[:-1, :] |= A[:-1, :] != A[1:, :]
    e[:, -1] |= A[:, -1] != A[:, 0]
    return e & (A > 0)
EP = edges(P); ED = ndi.binary_dilation(edges(DV), iterations=1) & LANDICE
ES = edges(SEC) & ~EP; yy_, xx_ = np.mgrid[0:H, 0:W]; ES &= ((xx_ + yy_) % 6) < 3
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
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–20", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "PHYSIOGRAPHIC DIVISIONS, PROVINCES AND SECTIONS OF EURTH", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
img = np.zeros((H, W, 4)); img[..., :3] = pc[P]; img[..., 3] = np.where(P > 0, 1.0, 0.0)
if 'ODPI' in globals(): img[..., 3] *= 0.6
else:
    sh = NM.mean(2)/255.; img[..., :3] *= (0.86 + 0.14*np.clip((sh - sh[LANDICE].mean())*2.2 + 0.6, 0, 1))[..., None]
ax.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
sea = np.zeros((H, W, 4))
if 'ODPI' not in globals(): sea[~LANDICE] = (0.90, 0.94, 0.97, 1.0)
ax.imshow(sea, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# boundaries
def lines(mask, col, a=1.0):
    im = np.zeros((H, W, 4)); im[mask] = (*hexrgb(col), a); return im
ax.imshow(lines(ES, '#3a3a3a', 0.8), extent=(0, W, H, 0), interpolation='nearest', zorder=4)
ax.imshow(lines(EP, '#2a2a2a', 0.9), extent=(0, W, H, 0), interpolation='nearest', zorder=4)
ax.imshow(lines(ED, '#111111', 1.0), extent=(0, W, H, 0), interpolation='nearest', zorder=5)
# province numbers and section letters
for p in PROV:
    ax.text(p['x'], p['y'], str(p['n']), fontsize=8, fontweight='bold', color=INK, ha='center', va='center', path_effects=halo, zorder=9)
    if len(p['sections']) > 1:
        for s_ in p['sections']:
            ax.text(s_['x'], s_['y'] + 18, s_['letter'], fontsize=6.2, fontstyle='italic', color='#333', ha='center', va='center', path_effects=halo, zorder=8)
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
EX.text(0, 94, "Kinds of province (colour; three shades\nonly tell neighbours apart)", fontsize=9.5, fontstyle='italic', va='top', linespacing=1.15); y = 85.5
GDESC = {'Mountain System': 'Ranges: high local relief, mostly young belts', 'Highlands': 'Uplands: hills and old mountain belts',
         'Plateaus': 'Plateaus: high ground of low relief, volcanic plateaus', 'Interior Plains': 'Interior plains and sedimentary basins',
         'Coastal Plain': 'Coastal plains: low ground within 180 km of the sea', 'Shield': 'Shields: worn-down crystalline basement',
         'Ice Plateau': 'Ice plateau of Antargis'}
for g in GORD:
    EX.add_patch(Rectangle((1, y - 1.2), 7, 2.4, facecolor=GCOL[g], edgecolor='#333', lw=0.4))
    EX.text(11, y, g, fontsize=8.0, fontweight='bold', va='center'); EX.text(38, y, GDESC[g].split(': ')[-1], fontsize=7.0, color='#444', va='center'); y -= 3.2
y -= 1.0
EX.text(0, y, "Boundaries and labels", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
def item(draw, t1):
    global y
    draw(y); EX.text(11, y, t1, fontsize=7.8, va='center'); y -= 3.0
item(lambda y: EX.plot([1, 8], [y, y], color='#111111', lw=1.8), "Division boundary")
item(lambda y: EX.plot([1, 8], [y, y], color='#2a2a2a', lw=0.7), "Province boundary")
item(lambda y: EX.plot([1, 8], [y, y], color='#3a3a3a', lw=0.7, ls=(0, (2, 2))), "Section boundary")
item(lambda y: EX.text(4.5, y, "12", fontsize=8, fontweight='bold', ha='center', va='center', path_effects=halo), "Province (list below the map)")
item(lambda y: EX.text(4.5, y, "B", fontsize=7, fontstyle='italic', ha='center', va='center', path_effects=halo), "Section of a large province")
y -= 1.2
EX.text(0, y, ("A division groups the provinces of one kind on one continent of\n"
               "the political map; a province is a region of one landform, with\n"
               "a common history of its relief; large provinces are divided into\n"
               "sections. Landforms from the elevation and the local relief (the\n"
               "difference between highest and lowest ground within 35 km) of the\n"
               "IOAA elevation model, the rocks of SIM 2026–8 and the sediments\n"
               "of SIM 2026–12; names from the cartographers' labels of ranges,\n"
               "deserts and seas, or from the continent and the subcontinent."), fontsize=7.0, color='#333', va='top', linespacing=1.3)
# ---------- list of divisions and provinces ----------
LS = fig.add_axes([0.035, 0.026, 0.705, 0.345]); LS.set_xlim(0, 100); LS.set_ylim(0, 100); LS.axis('off')
LS.text(0, 100, "DIVISIONS, PROVINCES AND SECTIONS", fontsize=10.5, fontweight='bold', va='top')
LS.plot([0, 100], [95.8, 95.8], color=INK, lw=1.0)
rows = []
for d in DIVS:
    rows.append(('div', d))
    for n_ in d['provinces']: rows.append(('prov', PROV[n_ - 1]))
NCOL = 4; per = int(np.ceil(len(rows)/NCOL)); dy = 92/per
for k, (kind, it) in enumerate(rows):
    col, r = divmod(k, per); x = col*25.3; y = 93.5 - r*dy
    if kind == 'div':
        LS.text(x, y, it['name'].upper(), fontsize=6.6, fontweight='bold', va='center', color=INK)
        LS.add_patch(Rectangle((x + 22.0, y - dy*0.32), 1.6, dy*0.64, facecolor=GCOL[it['group']], edgecolor='#333', lw=0.3))
    else:
        sec = len(it['sections']); st = f"  (sections A–{'ABCD'[sec - 1]})" if sec > 1 else ''
        LS.text(x + 0.6, y, f"{it['n']:>2}", fontsize=6.5, fontweight='bold', va='center', ha='left')
        LS.text(x + 2.4, y, f"{it['name']}{st}", fontsize=6.5, va='center')
        LS.text(x + 24.2, y, f"{it['area']/1e3:,.0f}".replace(',', ' '), fontsize=6.0, va='center', ha='right', color='#555')
LS.text(0, -1.5, "Area of each province in thousand km² (right). Numbers as on the map.", fontsize=6.4, color='#444', va='top')
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "PHYSIOGRAPHIC PROVINCES OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Divisions, Provinces and Sections\nof the Relief", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Lorenzo Takeda Bianchi, Anna Fennemann-Russo, Giulia Matsumoto-Rinaldi,\nand Marco Petrelli", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
TOT = {g: sum(d['area'] for d in DIVS if d['group'] == g) for g in GORD}; LT = sum(TOT.values())
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Scheme after Fenneman-Ferri and Johnson (1946): divisions, provinces and\n"
         "sections. Continents and subcontinents of the political map of Eurth.\n"
         f"{len(DIVS)} divisions, {len(PROV)} provinces, {sum(len(p['sections']) for p in PROV)} sections. Share of the land: ranges\n"
         f"{100*TOT['Mountain System']/LT:.0f}%, uplands {100*TOT['Highlands']/LT:.0f}%, plateaus {100*TOT['Plateaus']/LT:.0f}%, interior plains and basins "
         f"{100*TOT['Interior Plains']/LT:.0f}%,\ncoastal plains {100*TOT['Coastal Plain']/LT:.0f}%, shields {100*TOT['Shield']/LT:.0f}%, ice {100*TOT['Ice Plateau']/LT:.0f}%.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Fenneman-Ferri, N.M., 1928, Physiographic division of Ionio: Annals of the Association of\n   Ionian Geographers, v. 18, p. 261–353.",
"Fenneman-Ferri, N.M., and Johnson, D.W., 1946, Physical divisions of Ionio: Ionian Geological\n   Survey, scale 1:7 000 000.",
"Hammond-Amato, E.H., 1964, Analysis of properties in land form geography—An application to\n   broad-scale land form mapping: Annals of the Association of Ionian Geographers, v. 54, p. 11–19.",
"Meybeck, M., Green, P., and Vörösmarty, C., 2001, A new typology for mountains and other relief\n   classes: Mountain Research and Development, v. 21, p. 34–45.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–20", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_physiographic_provinces_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
