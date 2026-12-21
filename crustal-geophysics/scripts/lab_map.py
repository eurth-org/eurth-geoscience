import numpy as np, json, matplotlib.patheffects
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy import ndimage as ndi
GR = np.load('lab.npz'); GJ = json.load(open('lab.json'))
D = json.load(open('volc.json')); HOT = D['HOT']
LANDICE = (landm | ice); LANDN = landm & ~ice
LB = GR['lab'].astype(np.float32)
BOUNDS = [0, 25, 50, 75, 100, 125, 150, 175, 200, 225, 300]
COLS = ['#9e0142', '#d53e4f', '#f46d43', '#fdae61', '#fee08b', '#ffffbf', '#e6f598', '#abdda4', '#66c2a5', '#3e6fb8']
CMAP = ListedColormap(COLS); NORM = BoundaryNorm(BOUNDS, CMAP.N)
_w = np.cos(np.radians(90 - (np.arange(H) + 0.5)/H*180))[:, None]*np.ones((1, W))
HIST = [100*_w[(LB >= a_) & (LB < b_)].sum()/_w.sum() for a_, b_ in zip(BOUNDS[:-1], BOUNDS[1:])]
MB_ = [0, 25, 50, 100, 150, 200, 400]; MC_ = ['#f7fcf5', '#c7e9c0', '#74c476', '#31a354', '#006d2c', '#00441b']
TB_ = [0, 10, 20, 40, 60, 80, 200]; TC_ = ['#fcfbfd', '#dadaeb', '#bcbddc', '#9e9ac8', '#756bb1', '#54278f']
HB_ = [0, 800, 1000, 1200, 1300, 1400, 2000]; HC_ = ['#fff5eb', '#fdd0a2', '#fd8d3c', '#e6550d', '#a63603', '#5a1a02']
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
fig.text(0.072, 0.970, "Crustal Geophysics Program", fontsize=9.5, color='#555', va='center')
fig.text(0.985, 0.983, "Scientific Investigations Map 2026–24", fontsize=13, color=INK, va='center', ha='right')
fig.text(0.985, 0.970, "Sheet 1 of 1", fontsize=9.5, color='#555', va='center', ha='right')
fig.text(0.035, 0.946, "A. DEPTH OF THE LITHOSPHERE–ASTHENOSPHERE BOUNDARY (THICKNESS OF THE LITHOSPHERE)", fontsize=11, fontweight='bold', color=INK, va='center')
# ---------- main map ----------
ax = fig.add_axes([0.035, 0.415, 0.705, 0.705*FW/FH/2])
ax.imshow(LB, extent=(0, W, H, 0), cmap=CMAP, norm=NORM, interpolation='nearest', zorder=0)
landtint = np.zeros((H, W, 4))
if 'ODPI' not in globals(): landtint[LANDICE] = np.dstack([np.clip(NM*0.86 + 255*0.14, 0, 255)/255., np.full((H, W), 0.28)])[LANDICE]
ax.imshow(landtint, extent=(0, W, H, 0), interpolation='nearest', zorder=1)
ax.contour(np.arange(W) + 0.5, np.arange(H) + 0.5, LANDICE.astype(float), levels=[0.5], colors='#1f2a33', linewidths=0.45, zorder=3)
# isolines
cs = ax.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, LB[::2, ::2], levels=[50, 100, 150, 200, 250], colors='#2b2b2b', linewidths=0.35, alpha=0.6, zorder=3)
ax.clabel(cs, fmt='%d', fontsize=5.5, inline=True, inline_spacing=2)
ax.contour(np.arange(0, W, 2) + 1, np.arange(0, H, 2) + 1, (GR['cont'] & (LB >= 200))[::2, ::2].astype(float), levels=[0.5], colors='#1a1a5e', linewidths=1.2, zorder=4)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for lon in range(-180, 181, 30): ax.axvline((lon + 180)/360*W, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
for lat in range(-90, 91, 30): ax.axhline((90 - lat)/180*H, color='#4a5a68', lw=0.35, alpha=0.4, zorder=2)
ax.set_xticks([(l + 180)/360*W for l in range(-180, 181, 30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l < 0 else ('E' if l > 0 else '')}" for l in range(-180, 181, 30)], fontsize=8.5, color='#333')
ax.set_yticks([(90 - l)/180*H for l in range(-90, 91, 30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l > 0 else ('S' if l < 0 else '')}" for l in range(-90, 91, 30)], fontsize=8.5, color='#333')
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, length=3.5, width=0.6, color='#333', direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# plate boundaries
def runs(cls_,minlen=22):
    c=list(cls_); changed=True
    while changed:
        changed=False; i=0; R=[]
        while i<len(c):
            j=i
            while j<len(c) and c[j]==c[i]: j+=1
            R.append([i,j,c[i]]); i=j
        for k,(i,j,v) in enumerate(R):
            if j-i<minlen and len(R)>1:
                nb_=R[k-1][2] if k>0 else R[k+1][2]
                if 0<k<len(R)-1 and (R[k+1][1]-R[k+1][0])>(R[k-1][1]-R[k-1][0]): nb_=R[k+1][2]
                for q in range(i,j): c[q]=nb_
                changed=True; break
    R=[];i=0
    while i<len(c):
        j=i
        while j<len(c) and c[j]==c[i]: j+=1
        R.append((i,j,c[i])); i=j
    return R
BC='#111111'
for s in out:
    if s['L']<40: continue
    p,t,n=s['p'],s['t'],s['n']
    for i,j,c in runs(s['cls']):
        seg=p[i:min(j+1,len(p))]
        if len(seg)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        if c=='D': ax.plot(seg[:,0],seg[:,1],color=BC,lw=1.3,ls=(0,(1.2,1.2)),zorder=4); continue
        ax.plot(seg[:,0],seg[:,1],color=BC,lw=0.9,zorder=4)
        if c=='C':
            over=1 if cb>=ca else -1; sides=[over] if not (ca>0.42 and cb>0.42) else [1,-1]
            for q,m in enumerate(range(i+12,j,24)):
                if m>=len(p): break
                sg=sides[q%len(sides)]; c0=p[m]; tt=t[m]; nn=n[m]*sg; sz=14
                ax.add_patch(Polygon([c0-tt*sz/2,c0+tt*sz/2,c0+nn*sz*0.9],closed=True,color=BC,lw=0,zorder=4))
for r_ in D['IRIFT']:
    pp=np.array(r_['pts']); ax.plot(pp[:,0],pp[:,1],color=BC,lw=1.0,ls=(0,(1.2,1.2)),zorder=4)
# hotspots and roots
for h_ in HOT:
    ax.plot(h_['x'], h_['y'], marker='^', ms=4.2, color='#c4161c', mec='white', mew=0.5, zorder=6)
for k_, r_ in enumerate(GJ['roots'], 1):
    ax.text(r_['x'], r_['y'], str(k_), fontsize=9.5, fontweight='bold', ha='center', va='center', color='white', path_effects=[matplotlib.patheffects.withStroke(linewidth=2.2, foreground='#1a1a5e')], zorder=7)
# plate names
LAB = {2: [(265, 925), (3850, 960)], 1: [(1800, 190)], 86: [(2000, 1735)], 14: [(1840, 1130)], 11: [(2470, 900)], 4: [(3220, 640)], 59: [(3250, 1290)], 48: [(1150, 1330)]}
def spaced(s): return ' '.join(s.upper())
for k, L in LAB.items():
    for (x, y) in L:
        nm = spaced(NAMES[k]) + ("\nP L A T E" if (k == 2 and x > 3000) else "  P L A T E")
        ax.text(x, y, nm, ha='center', va='center', fontsize=10, fontweight='bold', color='#555', alpha=0.7, linespacing=1.1, path_effects=halo, zorder=6)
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
EX.text(0, 94, "Depth of the lithosphere–asthenosphere boundary, in kilometres", fontsize=9.5, fontstyle='italic', va='top')
labs = ['Less than 25', '25 – 50', '50 – 75', '75 – 100', '100 – 125', '125 – 150', '150 – 175', '175 – 200', '200 – 225', 'More than 225']
desc = ['Ridge crests', 'Young ocean floor', 'Ocean basins', 'Old ocean floor', 'Rifts, young orogens', 'Orogens, margins', 'Basins, old orogens',
        'Platforms', 'Cratonic keels', 'Deep cratonic roots']
y = 89
for c_, l_, d_, hh in reversed(list(zip(COLS, labs, desc, HIST))):
    EX.add_patch(Rectangle((1, y - 1.25), 7, 2.5, facecolor=c_, edgecolor='#333', lw=0.4))
    EX.text(11, y, l_, fontsize=8.2, fontweight='bold', va='center'); EX.text(34, y, f"{hh:.1f}% of surface", fontsize=7.2, color='#444', va='center')
    EX.text(62, y, d_, fontsize=7.2, color='#444', va='center'); y -= 3.2
y -= 1.5
EX.text(0, y, "Other symbols", fontsize=9.5, fontstyle='italic', va='top'); y -= 4.6
def item(draw, t1, t2=None):
    global y
    draw(y); EX.text(11, y + (0.8 if t2 else 0), t1, fontsize=8.0, fontweight='bold', va='center')
    if t2: EX.text(11, y - 1.7, t2, fontsize=7.0, color='#444', va='center')
    y -= 4.7 if t2 else 3.4
item(lambda y: EX.plot([1, 8], [y, y], color='#2b2b2b', lw=0.5, alpha=0.7), "Depth contour of the boundary", "Every 50 km")
item(lambda y: EX.plot([1, 8], [y, y], color='#1a1a5e', lw=1.4), "Edge of the cratonic lithosphere", "Lithosphere 200 km or more thick under the continents")
item(lambda y: EX.plot([1, 8], [y, y], color=BC, lw=1.3, ls=(0, (1.2, 1.2))), "Spreading ridge or rift")
def _sub(y):
    EX.plot([1, 8], [y, y], color=BC, lw=0.9)
    for xx in (2.8, 6.2): EX.add_patch(Polygon([(xx - 0.8, y), (xx + 0.8, y), (xx, y + 1.5)], color=BC, lw=0))
item(_sub, "Subduction zone or collision")
item(lambda y: EX.plot([1, 8], [y, y], color=BC, lw=0.9), "Transform boundary")
item(lambda y: EX.plot([4.5], [y], marker='^', ms=6, color='#c4161c', mec='white', mew=0.5), "Hotspot", "The plume thins the lithosphere above it")
item(lambda y: EX.text(4.5, y, '1', fontsize=8, fontweight='bold', ha='center', va='center', color='white', path_effects=[matplotlib.patheffects.withStroke(linewidth=2.4, foreground='#1a1a5e')]), "Deepest lithospheric root", "Numbered as in table 2")
# ---------- small maps ----------
SMW = 0.215; SMH = SMW*FW/FH/2; SMY = 0.222
def classimg(cls, cols):
    rgb = np.array([[int(c[i:i+2], 16) for i in (1, 3, 5)] for c in cols], float)/255
    im = np.ones((H, W, 3)); m = cls >= 0; im[m] = rgb[cls[m]]
    if 'ODPI' not in globals(): im[LANDICE] = im[LANDICE]*0.82 + 0.18*(NM[LANDICE].reshape(-1, NM.shape[-1] if NM.ndim == 3 else 1)[:, :3]/255.)
    return im
lc = lambda A, B: np.digitize(A, B[1:-1])
SM = [(0.035, 'B_', classimg(lc(GR['mantle'], MB_), MC_), "B. LITHOSPHERIC MANTLE", "thickness of the mantle part of the lithosphere, below the Moho of SIM 2026–10, km", MB_, MC_, 'km'),
      (0.2785, 'C_', classimg(lc(GR['te'], TB_), TC_), "C. EFFECTIVE ELASTIC THICKNESS", "Te, the strength of the plate under a load such as a volcano or a mountain range, km", TB_, TC_, 'km'),
      (0.522, 'D_', classimg(lc(GR['t100'], HB_), HC_), "D. TEMPERATURE AT 100 KM DEPTH", "conductive geotherm above the boundary, mantle adiabat below it, °C", HB_, HC_, '°C')]
for x_, key, img, ttl, sub, bnd, cols, unit in SM:
    PANEL = key
    sa = fig.add_axes([x_, SMY, SMW, SMH])
    sa.imshow(img, extent=(0, W, H, 0), interpolation='nearest', zorder=0)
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
    kb = fig.add_axes([x_ + 0.02, SMY - 0.030, SMW - 0.04, 0.008]); kb.set_xlim(0, len(cols)); kb.set_ylim(0, 1); kb.axis('off')
    for i, c in enumerate(cols): kb.add_patch(Rectangle((i, 0), 1, 1, facecolor=c, edgecolor='#333', lw=0.3))
    for i in range(1, len(cols)): kb.text(i, -0.35, f"{bnd[i]:,g}".replace(',', ' '), fontsize=5.6, ha='center', va='top')
    kb.text(-0.2, 0.5, unit, fontsize=6.2, ha='right', va='center')
PANEL = ''
# ---------- Table 1: provinces ----------
TB = fig.add_axes([0.035, 0.026, 0.43, 0.150]); TB.set_xlim(0, 100); TB.set_ylim(0, 100); TB.axis('off')
TB.text(0, 101, "TABLE 1. THICKNESS OF THE LITHOSPHERE BY PROVINCE", fontsize=10, fontweight='bold', va='top')
TB.plot([0, 100], [88, 88], color=INK, lw=1.0); TB.plot([0, 100], [79, 79], color=INK, lw=0.5)
for x, tx, ha in [(0, 'Province type (SIM 2026–9)', 'left'), (52, 'Share', 'right'), (65, 'LAB, km', 'right'), (80, 'P10–P90, km', 'right'), (91, 'Mantle, km', 'right'), (100, 'Te, km', 'right')]:
    TB.text(x, 83.5, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, b_ in enumerate(GJ['by']):
    yy = 75 - r*5.0
    TB.text(0, yy, b_['name'], fontsize=7.2, va='center')
    TB.text(52, yy, f"{100*b_['share']:.1f}%", fontsize=7.2, va='center', ha='right', color='#555')
    TB.text(65, yy, f"{b_['mean']:.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold')
    TB.text(80, yy, f"{b_['p10']:.0f} – {b_['p90']:.0f}", fontsize=7.2, va='center', ha='right')
    TB.text(91, yy, f"{b_['mant']:.0f}", fontsize=7.2, va='center', ha='right'); TB.text(100, yy, f"{b_['te']:.0f}", fontsize=7.2, va='center', ha='right')
yb = 75 - (len(GJ['by']) - 1)*5.0 - 3; TB.plot([0, 100], [yb, yb], color=INK, lw=1.0)
TB.text(0, yb - 1.2, f"Area-weighted. Mean continental lithosphere {GJ['mean_cont']:.0f} km, mean oceanic {GJ['mean_ocean']:.0f} km. Mantle: lithosphere below the Moho. Te: elastic thickness.", fontsize=6.2, color='#444', va='top')
# ---------- Table 2: roots ----------
T2 = fig.add_axes([0.485, 0.026, 0.255, 0.150]); T2.set_xlim(0, 100); T2.set_ylim(0, 100); T2.axis('off')
T2.text(0, 101, "TABLE 2. DEEPEST LITHOSPHERIC ROOTS", fontsize=10, fontweight='bold', va='top')
T2.plot([0, 100], [88, 88], color=INK, lw=1.0); T2.plot([0, 100], [78, 78], color=INK, lw=0.5)
for x, tx, ha in [(0, 'No.', 'left'), (6, 'Province', 'left'), (68, 'Location', 'right'), (80, 'LAB', 'right'), (90, 'Moho', 'right'), (100, 'q', 'right')]:
    T2.text(x, 83, tx, fontsize=7.4, fontweight='bold', va='center', ha=ha)
for r, q in enumerate(GJ['roots']):
    yy = 73 - r*5.6
    T2.text(0, yy, str(r + 1), fontsize=7.2, va='center', fontweight='bold'); T2.text(6, yy, q['near'], fontsize=7.2, va='center')
    T2.text(68, yy, f"{abs(q['lat']):.0f}°{'N' if q['lat'] >= 0 else 'S'} {abs(q['lon']):.0f}°{'E' if q['lon'] >= 0 else 'W'}", fontsize=7.2, va='center', ha='right')
    T2.text(80, yy, f"{q['lab']:.0f}", fontsize=7.2, va='center', ha='right', fontweight='bold'); T2.text(90, yy, f"{q['moho']:.0f}", fontsize=7.2, va='center', ha='right')
    T2.text(100, yy, f"{q['hf']:.0f}", fontsize=7.2, va='center', ha='right')
yb = 73 - (len(GJ['roots']) - 1)*5.6 - 3; T2.plot([0, 100], [yb, yb], color=INK, lw=1.0)
T2.text(0, yb - 1.5, "Local maxima under the continents, one a province. LAB and Moho\nin km; q: surface heat flow, mW/m² (SIM 2026–4).", fontsize=6.2, color='#444', va='top', linespacing=1.2)
# ---------- title block ----------
X0 = 0.77; y = 0.382
fig.text(X0, y, "LITHOSPHERIC THICKNESS OF EURTH", fontsize=15.5, fontweight='bold', color=INK, va='top'); y -= 0.021
fig.text(X0, y, "Depth of the Lithosphere–Asthenosphere Boundary\nfrom Seismic, Thermal and Petrologic Data", fontsize=12, color=INK, va='top', linespacing=1.2); y -= 0.032
fig.text(X0, y, "By", fontsize=8.6, color='#333', va='top')
fig.text(X0 + 0.011, y, "Alessandra Mori-Ferri, Irina Artemieva-Galli, Noemi Ueno,\nand Stefano Hasegawa Conti", fontsize=8.6, color=INK, fontweight='bold', va='top', linespacing=1.25); y -= 0.022
fig.text(X0, y, "Prepared in cooperation with the Ionian Academy of Sciences", fontsize=7.6, fontstyle='italic', color='#333', va='top'); y -= 0.011
fig.text(X0, y, "2026", fontsize=7.6, color='#333', va='top'); y -= 0.009
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.8)); y -= 0.004
NOTES = ("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
         "Oceans: the plate-cooling model on the age of the ocean floor (SIM 2026–6).\n"
         "Continents: the thickness of each geologic province (SIM 2026–9) combined with\n"
         "the conductive thickness from the surface heat flow (SIM 2026–4), T at the base\n"
         "1 330 °C; thinned over the mantle plumes and the large igneous provinces.\n"
         f"Cratonic lithosphere (200 km or more) " + f"{GJ['craton_km2']/1e6:.1f}" + " million km²; thickest " + f"{GJ['max']:.0f}" + " km.\n"
         "Te of the oceans: depth of the 450 °C isotherm; of the continents, a share of the LAB.")
fig.text(X0, y, NOTES, fontsize=6.3, color='#333', va='top', linespacing=1.3); y -= 0.0081*(NOTES.count('\n') + 1) + 0.005
fig.text(X0, y, "REFERENCES CITED", fontsize=6.8, fontweight='bold', color='#333', va='top'); y -= 0.0085
REFS = [
"Artemieva-Galli, I.M., and Mooney, W.D., 2001, Thermal thickness and evolution of Precambrian\n   lithosphere—A global study: Journal of Geophysical Research of Ionio, v. 106, p. 16 387–16 414.",
"Parsons, B., and Sclater-Sato, J.G., 1977, An analysis of the variation of ocean floor bathymetry and\n   heat flow with age: Journal of Geophysical Research of Ionio, v. 82, p. 803–827.",
"Watts-Moretti, A.B., 2001, Isostasy and flexure of the lithosphere: Cambridge University Press of\n   Ionio, 458 p.",
]
for r_ in REFS:
    fig.text(X0, y, r_, fontsize=5.8, color='#333', va='top', linespacing=1.2); y -= 0.0142
y -= 0.002
fig.add_artist(plt.Line2D([X0, 0.985], [y, y], transform=fig.transFigure, color=INK, lw=0.5)); y -= 0.006
fig.text(X0, y, "Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0", fontsize=7.4, fontweight='bold', color=INK, va='top')
fig.add_artist(plt.Line2D([0.0, 1], [0.012, 0.012], transform=fig.transFigure, color=INK, lw=0.8))
fig.text(0.5, 0.005, "IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–24", fontsize=7, color='#555', ha='center', va='center')
fig.savefig('igs_lithospheric_thickness_map_eurth.png', dpi=200, facecolor='white')
print('done', y)
