"""IOAA Climate Atlas of Eurth, Plate 4b: currents, gyres and upwelling.

1. Named currents: the arrows of the IOAA current chart (ocean_currents.png; red warm, blue cold, black neither),
   vectorised (skeleton; the arrowhead end gives the direction) and named after the chart's labels. Mean speeds by
   type, as on the Earth: western boundary currents 1.2 m/s, equatorial currents 0.5, countercurrents 0.35,
   eastern boundary currents 0.25, other drifts 0.2-0.3 m/s.
2. Gyres: Sverdrup balance of the annual wind stress of Plate 3b, psi(x) = (1/rho beta) * integral from the eastern
   shore of curl(tau) dx, in each basin between 8 and 68 degrees; centres of at least 10 Sv.
3. Antargis circumpolar passage: tested on the land mask (a continuous ocean path round the planet south of 45 S).
4. Coastal upwelling: offshore Ekman transport M.n = (tau x k / rho f).n on the coastal sea (within 60 km), January and
   July; equatorial upwelling where the trade winds diverge the Ekman transport at the equator.
5. Ocean fronts: annual SST gradient of Plate 4a above 1.3 C per 100 km, at least about 400 km long.
"""
import numpy as np, json, cv2, os, re
from scipy import ndimage as ndi
from PIL import Image
from skimage.morphology import skeletonize

def opn(f): return f if os.path.exists(f) else '../' + f
WD = np.load('ioaa_wind.npz'); SD = np.load('ioaa_sst.npz')
H, W = WD['uj'].shape
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
SEA = ~LAND
Re = 6.371e6; OM = 7.292e-5; RA = 1.22; RW = 1025.0; CD = 1.3e-3
dy = np.pi*Re/H; dxr = 2*np.pi*Re/W; cosl = np.cos(np.radians(LAT)); dx = dxr*cosl
km = 180.0/H*111.2
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
# ---------------------------------------------------------------- wind stress
def tau(u, v, s): return RA*CD*s*u, RA*CD*s*v
tJx, tJy = tau(WD['uj'], WD['vj'], WD['sj']); tUx, tUy = tau(WD['uu'], WD['vu'], WD['su'])
tx, ty = (tJx + tUx)/2, (tJy + tUy)/2
def ddx(F): return (np.roll(F, -1, 1) - np.roll(F, 1, 1))/(2*dx)
def ddy(F): G = np.zeros_like(F); G[1:-1] = (F[:-2] - F[2:])/(2*dy); return G
curl = ddx(ty) - ddy(tx*cosl)/cosl
curl = sm(curl, 10)
beta = 2*OM*np.cos(np.radians(LAT))/Re
V = curl/(RW*beta)                                                         # Sverdrup transport, m2/s
PSI = np.zeros((H, W))
for i in range(H):
    if not (5 <= abs(lat[i]) <= 66) or lat[i] < -52: continue          # south of 52 S the basins open into the circumpolar passage
    sea = SEA[i]
    if sea.all() or not sea.any(): continue
    # basins between land points, integrated westward from the eastern shore
    land_idx = np.nonzero(~sea)[0]
    for a, b in zip(land_idx, np.roll(land_idx, -1)):
        seg = np.arange(a + 1, b if b > a else b + W) % W
        if len(seg) < 25: continue                                         # small seas between islands: no gyre
        c = np.cumsum((V[i, seg]*dx[i, 0])[::-1])[::-1]
        PSI[i, seg] = -c
PSI = np.where(SEA, sm(PSI, 12), 0)/1e6                                     # Sv
# ---------------------------------------------------------------- gyre centres
labels = json.load(open(opn('map_labels.json')))
def clean(n):
    n = re.sub(r'\(.*?\)', '', n).replace('*', '').strip(); n = re.sub(r'\s+', ' ', n).replace('- ', '')
    n = n.title() if n.isupper() else n
    for w in (' Sea', ' Bay', ' Bight', ' Lake', ' Strait', ' Passage', ' Deep'):
        if n.endswith(w): n = n[:-len(w)]
    n = re.sub(r"^(Gulf of|Lake|Baie d'|Bahia del) ?", '', n).strip()
    return n.split()[-1] if len(n.split()) > 2 else n
SEAS = [(clean(d['name']), d['x']*W/4000, d['y']*H/2000) for d in labels['seas'] if 'Unnamed' not in d['name'] and 'Sanctuary' not in d['name'] and 'Reef' not in d['name']]
def dist_km(x1, y1, x2, y2):
    la1, la2 = np.radians(90 - (y1 + 0.5)*180/H), np.radians(90 - (y2 + 0.5)*180/H)
    dl = np.radians((x2 - x1)*360/W); dl = (dl + np.pi) % (2*np.pi) - np.pi
    return 6371*np.arccos(np.clip(np.sin(la1)*np.sin(la2) + np.cos(la1)*np.cos(la2)*np.cos(dl), -1, 1))
used = set()
def sea_name(i, j):
    for n, x, y in sorted(SEAS, key=lambda t: dist_km(j, i, t[1], t[2])):
        if n not in used: used.add(n); return n
GYRES = []
for sign in (1, -1):
    F = sign*PSI
    M = (ndi.maximum_filter(np.concatenate([F, F, F], 1), size=120)[:, W:2*W] == F) & (F >= 10) & SEA
    cand = sorted(zip(*np.nonzero(M)), key=lambda t: -F[t])
    keep = []
    for i, j in cand:
        if all(dist_km(j, i, b, a) > 2500 for a, b in keep): keep.append((i, j))
    for i, j in keep:
        la = lat[i]; cw_ = (PSI[i, j] < 0) == (la > 0)                   # see below: sign convention checked on the flow
        kind = 'subtropical' if abs(la) < 42 else 'subpolar'
        GYRES.append(dict(i=int(i), j=int(j), lat=float(la), lon=float(lon[j]), sv=float(abs(PSI[i, j])), psi=float(PSI[i, j]), kind=kind))
# rotation from the Sverdrup flow: meridional transport V at the centre (southward in a northern subtropical gyre)
G2 = []
for g in GYRES:
    v = float(V[g['i'], max(0, g['j'] - 30):g['j'] + 30].mean())
    north = g['lat'] > 0; al = abs(g['lat'])
    anticyclonic = (v < 0) if north else (v > 0)
    g['rotation'] = ('clockwise' if north else 'anticlockwise') if anticyclonic else ('anticlockwise' if north else 'clockwise')
    if anticyclonic and 15 <= al <= 45: g['kind'] = 'subtropical'
    elif not anticyclonic and al >= 45: g['kind'] = 'subpolar'
    elif not anticyclonic and al < 25: g['kind'] = 'tropical'
    else: continue
    g['name'] = f"{sea_name(g['i'], g['j'])} {g['kind'].title()} Gyre"
    G2.append(g)
GYRES = G2
# ---------------------------------------------------------------- circumpolar passage
def circumpolar(a, b):
    band = (lat < b) & (lat > a); O = SEA[band]; O3 = np.concatenate([O, O, O], 1); lab, n = ndi.label(O3)
    for k in np.unique(lab[:, W:2*W]):
        if k and np.any(lab == k, 0)[W//2:W//2 + 2*W].all(): return True
    return False
CIRC = dict(passage_45_70=circumpolar(-70, -45), passage_50_65=circumpolar(-65, -50))
# ---------------------------------------------------------------- upwelling
dland = ndi.distance_transform_edt(SEA)*km
nx = (np.roll(dland, -1, 1) - np.roll(dland, 1, 1)); ny = np.zeros_like(dland); ny[1:-1] = dland[:-2] - dland[2:]
nn = np.hypot(nx, ny) + 1e-9; nx, ny = sm(nx/nn, 2), sm(ny/nn, 2); nn = np.hypot(nx, ny) + 1e-9; nx, ny = nx/nn, ny/nn
fz = 2*OM*np.sin(np.radians(np.sign(LAT)*np.maximum(np.abs(LAT), 5)))
coast = SEA & (dland <= 40) & (np.abs(LAT) >= 10) & (np.abs(LAT) <= 45)
def upw(txm, tym):
    Mx, My = tym/(RW*fz), -txm/(RW*fz)                                    # Ekman transport, m2/s
    return np.where(coast, Mx*nx + My*ny, 0)
UPJ, UPU = sm(upw(tJx, tJy), 1.5), sm(upw(tUx, tUy), 1.5)
UPA = np.maximum(UPJ, UPU)
UPM = coast & (UPA > 0.5)
UPM = ndi.binary_opening(ndi.binary_dilation(UPM, iterations=2), iterations=1) & coast
# equatorial upwelling: easterlies at the equator
EQU = SEA & (np.abs(LAT) <= 3.5) & (((WD['uj'] + WD['uu'])/2) < -3.0)
upl, nup = ndi.label(ndi.binary_dilation(UPM, iterations=6))
PLACES = [(re.sub(r'\(.*?\)', '', d['name']).replace('*', '').strip(), d['x']*W/4000, d['y']*H/2000) for d in labels['places']] + \
         [(re.sub(r'\(.*?\)', '', d['name']).replace('*', '').strip().title() if d['name'].isupper() else re.sub(r'\(.*?\)', '', d['name']).replace('*', '').strip(),
           d['x']*W/4000, d['y']*H/2000) for d in labels['nations'] if 'RESERVED' not in d['name']]
UPS = []
for k in range(1, nup + 1):
    m = (upl == k) & UPM
    length = float(m.sum()*km*0.5)
    if length < 300: continue
    ii, jj = np.nonzero(m); w = UPA[ii, jj]; c = np.argmax(w)
    i0, j0 = ii[c], jj[c]
    nm = None
    for n, x, y in sorted(PLACES, key=lambda t: dist_km(j0, i0, t[1], t[2])):
        if n not in used and dist_km(j0, i0, x, y) < 1500: nm = n; used.add(n); break
    if nm is None: nm = sea_name(i0, j0)
    sJ, sU = float(UPJ[m].mean()), float(UPU[m].mean())
    season = 'all year' if min(sJ, sU) > 0.35 else ('January' if sJ > sU else 'July')
    UPS.append(dict(name=f"{nm} upwelling", i=int(i0), j=int(j0), lat=float(lat[i0]), lon=float(lon[j0]), max=float(w.max()),
                    mean=float(w.mean()), length_km=float(length), season=season))
UPS.sort(key=lambda d: -d['mean']*d['length_km'])
UPS = UPS[:12]
# ---------------------------------------------------------------- fronts
SA = SD['ann'].astype(float); SAf = np.where(np.isfinite(SA), SA, np.nan)
_, (iy, ix) = ndi.distance_transform_edt(~np.isfinite(SAf), return_indices=True); SAf = SAf[iy, ix]
Ss = sm(SAf, 4)
gx = (np.roll(Ss, -1, 1) - np.roll(Ss, 1, 1))/(2*dx/1e5); gy = np.zeros_like(Ss); gy[1:-1] = (Ss[:-2] - Ss[2:])/(2*dy/1e5)
GR = np.where(SEA & (dland > 40), np.hypot(gx, gy), 0)                    # C per 100 km
FR = GR > 1.3
FR = skeletonize(ndi.binary_closing(FR, iterations=2)) & (GR > 1.3)
_l, _n = ndi.label(FR, structure=np.ones((3, 3))); _sz = ndi.sum(FR, _l, range(1, _n + 1))
FR = np.isin(_l, 1 + np.nonzero(_sz >= 20)[0])                       # fronts at least about 400 km long
# ---------------------------------------------------------------- named currents from the chart
C = np.asarray(Image.open('ocean_currents.png').convert('RGB')).astype(int)
C = cv2.resize(C.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST).astype(int)
r, g, b = C[..., 0], C[..., 1], C[..., 2]
COL = dict(warm=(r > 190) & (g < 90) & (b < 90), cold=(b > 190) & (r < 90) & (g < 120), neutral=(r < 60) & (g < 60) & (b < 60))
LAB = {  # labels of the chart (2000 x 1000 pixels, as drawn), with their colour
    'Argic Subpolar': ('neutral', [(833, 53), (298, 144), (1330, 114), (1915, 140)]), 'North Adlantic': ('neutral', [(1328, 168)]),
    'Kataigidon': ('cold', [(1422, 140)]), 'Auraid': ('cold', [(1062, 207)]), 'Kezonai': ('cold', [(838, 300)]),
    'Middle Adlantic': ('neutral', [(1175, 333)]), 'North Oriental': ('neutral', [(75, 298), (1908, 302)]), 'Cashari': ('warm', [(425, 270)]),
    'Monran': ('cold', [(330, 365)]), 'Trebol': ('warm', [(430, 445)]), 'Turtle': ('warm', [(815, 412)]), 'Napu': ('warm', [(1728, 441)]),
    'North Equatorial': ('neutral', [(1195, 477), (1910, 462)]), 'Equatorial Countercurrent': ('neutral', [(990, 497), (1870, 497)]),
    'South Equatorial': ('neutral', [(1150, 516), (1900, 539)]), 'Ailénor': ('warm', [(680, 640)]), 'Tenarua': ('cold', [(1140, 655)]),
    'Wampanoag': ('cold', [(757, 738)]), 'South Oriental': ('neutral', [(115, 696), (1725, 688)]), 'Auriel': ('warm', [(588, 822)]),
    'Antargic Subpolar': ('neutral', [(262, 815), (958, 858), (1685, 848)])}
sx, sy = W/2000, H/1000
ARROWS = []
for kind, M in COL.items():
    lab, n = ndi.label(M, structure=np.ones((3, 3)))
    for k, s in enumerate(ndi.find_objects(lab), 1):
        if s is None: continue
        if np.hypot(s[0].stop - s[0].start, s[1].stop - s[1].start) < 45: continue
        m = lab[s] == k
        sk = skeletonize(m)
        ys, xs = np.nonzero(sk)
        if len(ys) < 20: continue
        nb = ndi.convolve(sk.astype(int), np.ones((3, 3), int), mode='constant')
        ends = [(y, x) for y, x in zip(ys, xs) if nb[y, x] == 2]
        if len(ends) < 2:
            d2 = (ys[:, None] - ys[None])**2 + (xs[:, None] - xs[None])**2 if len(ys) < 3000 else None
            continue
        # the two ends farthest apart
        E = np.array(ends); D = ((E[:, None] - E[None])**2).sum(-1); a, bb = np.unravel_index(np.argmax(D), D.shape)
        e1, e2 = E[a], E[bb]
        def mass(e): y0, x0 = e; return m[max(0, y0-7):y0+8, max(0, x0-7):x0+8].sum()
        head, tail = (e1, e2) if mass(e1) > mass(e2) else (e2, e1)
        hy, hx = head + np.array([s[0].start, s[1].start]); ty_, tx_ = tail + np.array([s[0].start, s[1].start])
        py, px = ys + s[0].start, xs + s[1].start
        # name: nearest chart label of the same colour within 260 px of the arrow
        best, bd = None, 1e9
        for nm, (c, pts) in LAB.items():
            if c != kind: continue
            for (lx, ly) in pts:
                d = np.min(np.hypot(px - lx*sx, py - ly*sy))
                if d < bd: best, bd = nm, d
        name = best if bd < 130*sx else None
        dxk = ((hx - tx_ + W/2) % W - W/2)*km*np.cos(np.radians(lat[int((hy + ty_)/2)])); dyk = -(hy - ty_)*km
        bearing = float((np.degrees(np.arctan2(dxk, dyk)) + 360) % 360)
        ARROWS.append(dict(kind=kind, name=name, head=[int(hy), int(hx)], tail=[int(ty_), int(tx_)], n=int(len(py)),
                           lat=float(lat[int(np.median(py))]), lon=float(lon[int(np.median(px))]), bearing=bearing,
                           length_km=float(len(py)*km*0.9), path=[[int(a_), int(b_)] for a_, b_ in zip(py[::6], px[::6])]))
# speed by type
def classify(a):
    la = a['lat']; br = a['bearing']; zonal = (60 < br < 120) or (240 < br < 300)
    east = 60 < br < 120
    if a['kind'] == 'neutral':
        if abs(la) < 12: return ('equatorial countercurrent', 0.35) if east else ('equatorial current', 0.5)
        if abs(la) > 50: return ('subpolar current', 0.3)
        return ('drift current', 0.2)
    poleward = (br < 90 or br > 270) if la > 0 else (90 < br < 270)
    j = int((a['lon'] + 180)/360*W) % W; i = int((90 - la)/180*H)
    west_land = LAND[max(0, i-3):i+4, [(j - k) % W for k in range(1, 40)]].any()
    east_land = LAND[max(0, i-3):i+4, [(j + k) % W for k in range(1, 40)]].any()
    if a['kind'] == 'warm':
        if poleward and west_land and not east_land: return ('western boundary current', 1.2)
        return ('warm current', 0.3)
    if not poleward and east_land: return ('eastern boundary current, upwelling', 0.25)
    return ('cold current', 0.2)
for a in ARROWS:
    a['type'], a['speed'] = classify(a)
    if a['kind'] == 'neutral' and abs(a['lat']) < 12:                       # the three parallel equatorial currents of the chart
        br = a['bearing']
        if 60 < br < 120: a['name'] = 'Equatorial Countercurrent'
        elif 240 < br < 300: a['name'] = 'North Equatorial' if a['lat'] > 2 else 'South Equatorial'
        else: a['name'] = None
NAMED = {}
for a in ARROWS:
    if a['name'] is None: continue
    d = NAMED.setdefault(a['name'], dict(name=a['name'], kind=a['kind'], segments=0, length_km=0.0, speeds=[], types=[], bearings=[], lat=[]))
    d['segments'] += 1; d['length_km'] += a['length_km']; d['speeds'].append(a['speed']); d['types'].append(a['type'])
    d['bearings'].append(a['bearing']); d['lat'].append(a['lat'])
CURR = []
for d in NAMED.values():
    t = d['types'][int(np.argmax(d['speeds']))]
    b_ = np.radians(d['bearings']); mb = float((np.degrees(np.arctan2(np.sin(b_).mean(), np.cos(b_).mean())) + 360) % 360)
    CURR.append(dict(name=d['name'], kind=d['kind'], type=t, speed=float(max(d['speeds'])), bearing=mb,
                     length_km=d['length_km'], lat=float(np.mean(d['lat'])), segments=d['segments']))
CURR.sort(key=lambda c: (-c['speed'], c['name']))
st = dict(gyres=len(GYRES), max_gyre_sv=max(g['sv'] for g in GYRES) if GYRES else 0, upwelling_systems=len(UPS),
          upwelling_coast_km=float(sum(u['length_km'] for u in UPS)), fronts_km=float(FR.sum()*km), arrows=len(ARROWS),
          unnamed_arrows=sum(1 for a in ARROWS if a['name'] is None), **CIRC)
np.savez_compressed('ioaa_curr.npz', psi=PSI.astype(np.float32), upj=UPJ.astype(np.float32), upu=UPU.astype(np.float32),
                    upm=UPM, equ=EQU, fronts=FR, grad=GR.astype(np.float32))
json.dump(dict(stats=st, gyres=GYRES, upwelling=UPS, currents=CURR, arrows=ARROWS), open('ioaa_curr.json', 'w'), indent=1)
print(st)
for g in GYRES: print(f"  gyre {g['name']:34s} {g['rotation']:13s} {g['sv']:5.0f} Sv at {g['lat']:6.1f} {g['lon']:7.1f}")
for u in UPS[:12]: print(f"  upw  {u['name']:30s} {u['season']:9s} mean {u['mean']:.2f} max {u['max']:.2f} m2/s {u['length_km']:6.0f} km at {u['lat']:.0f},{u['lon']:.0f}")
for c in CURR: print(f"  cur  {c['name']:26s} {c['kind']:7s} {c['type']:36s} {c['speed']:.2f} m/s bearing {c['bearing']:4.0f} segs {c['segments']}")
