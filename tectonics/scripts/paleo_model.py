# SIM 2026-26 - Palaeogeography of Eurth: the continents 50, 100, 200 and 300 million years ago.
# After the method of the palaeogeographic atlases (Scotese, 2021; Blakey, 2008) on the plate model of
# SIM 2026-1, the geologic provinces of SIM 2026-9 and the ages of the ocean floor of SIM 2026-5.
# 1. The blocks: each continent with its shelves and margins (continental crust, wherever its plate
#    boundaries now run); small islands and fragments travel with the nearest continent.
# 2. The supercontinent: almost no ocean floor on Eurth is older than about 200 million years (SIM 2026-5), so 200
#    million years ago every present ocean was still closed and the continents formed one landmass. It is rebuilt by
#    moving each block, in turn, toward the others by small rotations on the sphere until it touches them,
#    with the largest (Europa) held fixed; the whole is then set in the hotspot frame by the present motion
#    of the Europa plate.
# 3. The break-up: each block left the supercontinent when the oldest ocean floor along its margins formed,
#    and its rotation from the supercontinent to the present is shared out over the time since (a geodesic
#    interpolation of the rotation, so the oceans open at a steady rate).
# 4. Before 200 Ma: the supercontinent had just been assembled along the Palaeozoic orogens of SIM 2026-9,
#    which were then young mountain belts; it lay farther south (apparent polar wander), and an ice sheet
#    covered the land near the south pole (the glaciation of the late Palaeozoic).
# 5. Relief and seas: lowlands, uplands and mountains from the base map, without the mountains that had
#    not yet formed; the higher sea level of the Cretaceous and the Palaeogene (Haq and others, 1987)
#    floods the low continents at 100 and 50 Ma.
import numpy as np, json, time, pickle, cv2
from scipy import ndimage as ndi
from scipy.spatial.transform import Rotation as Rot, Slerp
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
V_, f_, CF, AREA, OMG = pickle.load(open('euler.pkl', 'rb'))
F = np.load('F.npy')
P = np.load('provinces.npy'); PDEF = json.load(open('provinces_def.json')); PI = {p[0]: i + 1 for i, p in enumerate(PDEF)}
AGE = cv2.resize(np.nan_to_num(np.load('oceanage.npy'), nan=150).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR)
OCN = np.isin(P, [PI[c] for c in ('RC', 'YB', 'MB', 'OB')])
LV = np.load('clim/lv_new.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
LAND = landm | ice
GN = json.load(open('geo_names_2026.json'))['labels']
KM = 10.0075
lat = np.radians(90 - (np.arange(H) + .5)/H*180); lon = np.radians((np.arange(W) + .5)/W*360 - 180)
LON, LAT = np.meshgrid(lon, lat)
X = np.stack([np.cos(LAT)*np.cos(LON), np.cos(LAT)*np.sin(LON), np.sin(LAT)], -1).astype(np.float32)
AW = (np.cos(lat)[:, None]*np.ones((1, W)))*KM*KM
def to_xy(Y):
    lo = np.arctan2(Y[..., 1], Y[..., 0]); la = np.arcsin(np.clip(Y[..., 2], -1, 1))
    return (np.degrees(lo) + 180)/360*W, (90 - np.degrees(la))/180*H
def rv(ax, ang):
    ax = np.asarray(ax, float); n = np.linalg.norm(ax)
    return Rot.identity() if n == 0 else Rot.from_rotvec(ax/n*ang)
# ---------- 1. blocks ----------
CONT = ~OCN
wr = lambda m: np.concatenate([m, m[:, :1]], 1)
lab, n = ndi.label(CONT)
# join labels across the date line
for y in np.nonzero(CONT[:, 0] & CONT[:, -1])[0]:
    a_, b_ = lab[y, 0], lab[y, -1]
    if a_ != b_: lab[lab == b_] = a_
ids = [i for i in np.unique(lab) if i > 0]
sz = {i: float(AW[lab == i].sum()) for i in ids}
BIG = [i for i in ids if sz[i] > 1.5e6]
print('blocks', len(BIG), [round(sz[i]/1e6, 1) for i in sorted(BIG, key=lambda i: -sz[i])])
OWN = np.zeros((H, W), np.int32)
for k, i in enumerate(sorted(BIG, key=lambda i: -sz[i]), 1): OWN[lab == i] = k
NB = len(BIG)
d_, (iy, ix) = ndi.distance_transform_edt(OWN == 0, return_indices=True)
OWNALL = np.where(CONT, OWN[iy, ix], 0)                                 # fragments follow the nearest continent
def block_pts(k, step=6):
    m = (OWNALL == k); m[::step] = m[::step]; ys, xs = np.nonzero(m[::step, ::step]); return X[ys*step, xs*step].astype(float)
PTS = {k: block_pts(k) for k in range(1, NB + 1)}
CEN = {k: PTS[k].mean(0)/np.linalg.norm(PTS[k].mean(0)) for k in PTS}
AREAB = {k: float(AW[OWNALL == k].sum()) for k in PTS}
# names of blocks: the continent label on them
CONTN = [g for g in GN if g['kind'] == 'continent']
BNAME = {}
for k in PTS:
    on = [g['name'] for g in CONTN if OWNALL[int(np.clip(g['y'], 0, H - 1)), int(g['x']) % W] == k]
    BNAME[k] = (', '.join(on[:-1]) + ' and ' + on[-1]) if len(on) > 1 else (on[0] if on else None)
print({k: (BNAME[k], round(AREAB[k]/1e6, 1)) for k in PTS})
# ---------- 2. assembly: a fit of the passive margins (Bullard and others, 1965) ----------
from scipy.spatial import cKDTree
GH, GW = 500, 1000
def grid(Y, margin=0):
    xs, ys = to_xy(Y); g = np.zeros((GH, GW), np.uint8)
    g[np.clip((ys/H*GH).astype(int), 0, GH - 1), (xs/W*GW).astype(int) % GW] = 1
    return ndi.binary_dilation(g, iterations=margin) if margin else g.astype(bool)
# passive margins: continental crust next to ocean floor older than 60 Ma, away from the subduction zones
trench = np.zeros((H, W), np.uint8)
for s_ in out:
    p_ = s_['p']; cl = np.array(s_['cls'])
    for i in range(min(len(p_) - 1, len(cl))):
        if cl[i] == 'C' and abs(p_[i][0] - p_[i + 1][0]) < W/2: cv2.line(trench, (int(p_[i][0]) % W, int(p_[i][1])), (int(p_[i + 1][0]) % W, int(p_[i + 1][1])), 1, 1)
dtr = ndi.distance_transform_edt(trench == 0)*KM
edge = CONT & ndi.binary_dilation(OCN, iterations=2)
oldnear = ndi.maximum_filter(np.where(OCN, AGE, 0), size=9)
PASS = edge & (oldnear > 60) & (dtr > 350)
def margin_pts(k):
    ys, xs = np.nonzero(PASS & (OWNALL == k)); sel = slice(None, None, max(1, len(ys)//2500))
    return X[ys[sel], xs[sel]].astype(float)
MP = {k: margin_pts(k) for k in PTS}
PS = {k: PTS[k][::max(1, len(PTS[k])//1500)] for k in PTS}
MS = {k: MP[k][::max(1, len(MP[k])//600)] for k in PTS}
print('passive margin points', {BNAME[k]: len(MP[k]) for k in PTS})
ROT = {k: Rot.identity() for k in PTS}
order = sorted(PTS, key=lambda k: -AREAB[k])
placed = [order[0]]
import os
CACHE = os.environ.get('PALEO_CACHE')                                            # reuse a fit (development only)
if CACHE and os.path.exists(CACHE):
    q = np.load(CACHE); ROT = {k: Rot.from_quat(q[k - 1]) for k in PTS}; placed = order[:]
# 26 December 2026: the fit is a record (paleo_fit_2026.json). It is a search among many near-equal positions, so a change of
# under 1 % of the geologic provinces turned some continents by several degrees; IGS_NEW_RECORD=1 fits them again
if os.environ.get('IGS_NEW_RECORD', '0') in ('', '0') and len(placed) == 1:
    if not os.path.exists('paleo_fit_2026.json'): raise SystemExit('paleo_model: paleo_fit_2026.json is missing; set IGS_NEW_RECORD=1 to fit the continents again')
    q = json.load(open('paleo_fit_2026.json'))['quat']
    if len(q) != len(PTS): raise SystemExit('paleo_model: %d continents today, %d in paleo_fit_2026.json; set IGS_NEW_RECORD=1 to fit them again' % (len(PTS), len(q)))
    ROT = {k: Rot.from_quat(q[k - 1]) for k in PTS}; placed = order[:]
fib = lambda n: np.array([[np.cos(np.arcsin(z))*np.cos(t_), np.cos(np.arcsin(z))*np.sin(t_), z] for z, t_ in zip(np.linspace(-1 + 1/n, 1 - 1/n, n), np.arange(n)*np.pi*(3 - 5**0.5))])
POLES = fib(300)
def cost(k, R, tree, occ, coarse=False):
    if len(MP[k]) < 30: return 9e9
    d, _ = tree.query(R.apply(MS[k] if coarse else MP[k])); d = np.sort(d)[:int(len(d)*0.5)]      # the better half of the margin must fit
    xs, ys = to_xy(R.apply(PS[k])); ov = occ[np.clip((ys/H*GH).astype(int), 0, GH - 1), (xs/W*GW).astype(int) % GW].mean()
    return float(d.mean()) + 2.0*ov
for k in [k for k in order[1:] if k not in placed]:
    if len(MP[k]) < 30:
        placed.append(k); continue
    tgt = np.concatenate([ROT[j].apply(MP[j]) for j in placed if len(MP[j])]); tree = cKDTree(tgt)
    occ = np.zeros((GH, GW), bool)
    for j in placed: occ |= grid(ROT[j].apply(PTS[j]))
    best = (cost(k, ROT[k], tree, occ, True), ROT[k])
    for pole in POLES:
        for ang in np.radians(np.arange(5, 95, 5)):
            R = rv(pole, ang)*ROT[k]; c_ = cost(k, R, tree, occ, True)
            if c_ < best[0]: best = (c_, R)
    R = best[1]; best = (cost(k, R, tree, occ), R)
    for step in (np.radians(2), np.radians(0.7), np.radians(0.25)):                  # refine
        for _ in range(30):
            imp = False
            for ax in np.eye(3):
                for sg in (1, -1):
                    Rn = rv(ax, sg*step)*R; c_ = cost(k, Rn, tree, occ)
                    if c_ < best[0]: best = (c_, Rn); R = Rn; imp = True
            if not imp: break
    ROT[k] = best[1]; placed.append(k)
    print('fitted', BNAME[k], 'cost', round(best[0], 4), 'rotation', round(np.degrees(ROT[k].magnitude()), 1), 'deg', f'{time.time()-t0:.0f} s')
if CACHE: np.save(CACHE, np.array([ROT[k].as_quat() for k in sorted(PTS)]))
# palaeomagnetic frame: the supercontinent astride the equator at 200 Ma, farther south at 300 Ma,
# drawn in the middle of the map
def frame(lat_deg):
    c = np.sum([ROT[k].apply(CEN[k])*AREAB[k] for k in PTS], 0); c /= np.linalg.norm(c)
    lo_ = np.radians(10.0); tg = np.array([np.cos(np.radians(lat_deg))*np.cos(lo_), np.cos(np.radians(lat_deg))*np.sin(lo_), np.sin(np.radians(lat_deg))])
    return rv(np.cross(c, tg), np.arccos(np.clip(c@tg, -1, 1)))
G200, G300 = frame(8), frame(-28)
R200 = {k: G200*ROT[k] for k in PTS}
# ---------- 3. break-up ages ----------
dc = ndi.distance_transform_edt(OCN == 0)                                  # distance into the ocean, px
BRK = {}
for k in PTS:
    m = OCN & (ndi.binary_dilation(OWNALL == k, iterations=60)) & (dc < 60)
    BRK[k] = float(np.clip(np.percentile(AGE[m], 98) if m.sum() > 100 else 180, 20, 200))
print('break-up', {BNAME[k] or k: round(v) for k, v in BRK.items()})
# review M3: the last 40 Myr follow the present Euler pole of each block's plate (SIM 2026-1, in the hotspot frame);
# from there the rotation runs on to the supercontinent as before, so recent motion is the plates' own
T_POLE = 40.0
PLATE = {k: int(np.bincount(F[OWNALL == k].ravel()).argmax()) for k in PTS}
def back(k, t): return Rot.from_rotvec(-np.asarray(OMG[PLATE[k]], float)*t)          # omega in rad/Myr
def rot_at(k, t):
    if t >= 300: return G300*ROT[k]
    if t >= 200: return R200[k]
    t0 = min(T_POLE, 0.5*BRK[k])
    if t <= t0: return back(k, t)
    f = np.clip((t - t0)/max(BRK[k] - t0, 1e-6), 0, 1)
    sl = Slerp([0, 1], Rot.concatenate([back(k, t0), R200[k]]))
    return sl([f])[0]
# ---------- 4. render ----------
TIMES = [50, 100, 200, 300]
FLOOD = {50: 1, 100: 2, 200: 0, 300: 0}
pv_mtn = lambda pv, codes: np.isin(pv, [PI[c] for c in codes])
RES = {}; LABELS = {}; PLAT = {}
for t in TIMES:
    BLK = np.zeros((H, W), np.uint8)
    C = np.zeros((H, W), np.uint8)                                      # 0 deep ocean, 1 shallow sea, 2 lowland, 3 upland, 4 mountains, 5 ice
    for k in order[::-1]:
        R = rot_at(k, t)
        c = R.apply(CEN[k]); rad = np.arccos(np.clip(PTS[k]@CEN[k], -1, 1)).max() + 0.03
        cand = (X@c.astype(np.float32)) > np.cos(rad)
        ys, xs = np.nonzero(cand)
        Y = R.inv().apply(X[ys, xs].astype(float)); px, py = to_xy(Y)
        xi = px.astype(int) % W; yi = np.clip(py.astype(int), 0, H - 1)
        mine = OWNALL[yi, xi] == k
        ys, xs, xi, yi = ys[mine], xs[mine], xi[mine], yi[mine]
        lv = LV[yi, xi]; pv = P[yi, xi]; land = LAND[yi, xi]
        cc = np.where(lv >= 4, 4, np.where(lv >= 3, 3, 2)).astype(np.uint8)
        young = {50: (), 100: ('CO',), 200: ('CO', 'MO'), 300: ('CO', 'MO')}[t]
        cc[pv_mtn(pv, young) & (lv >= 3)] = 2                           # those ranges had not yet risen
        if t == 300: cc[pv_mtn(pv, ('PO',)) & (lv >= 2)] = 4
        if t == 200: cc[pv_mtn(pv, ('PO',)) & (lv >= 2)] = np.maximum(cc[pv_mtn(pv, ('PO',)) & (lv >= 2)], 3)
        if t == 100: cc[pv_mtn(pv, ('MO',)) & (lv >= 3)] = 4
        cc[(lv <= FLOOD[t]) & ~pv_mtn(pv, ('CO', 'MO', 'PO', 'SH'))] = 1    # epicontinental seas
        cc[~land] = 1
        C[ys, xs] = np.maximum(C[ys, xs], cc); BLK[ys, xs] = k
    yy = np.degrees(lat)[:, None]*np.ones((1, W))
    nz = ndi.gaussian_filter(np.random.default_rng(t).standard_normal((H, W)).astype(np.float32), 18)*320
    if t == 300: C[(C >= 2) & (yy < -52 + nz)] = 5
    if t == 50: C[(C >= 2) & (yy < -74 + nz)] = 5
    C = ndi.median_filter(C, 3)
    RES[t] = C; RES[f'b{t}'] = ndi.median_filter(BLK, 3)
    # where the present continents and seas stood
    L = []
    for g in CONTN:
        x, y = int(g['x']) % W, int(np.clip(g['y'], 0, H - 1)); k = OWNALL[y, x]
        if k == 0: continue
        R = rot_at(k, t)
        px, py = to_xy(R.apply(X[y, x].astype(float))[None])[0:2]
        L.append(dict(name=g['name'], x=float(px[0]), y=float(py[0])))
    LABELS[t] = L
    PLAT[t] = {}
    for k in PTS:
        R = rot_at(k, t)
        PLAT[t][BNAME[k] or f'block {k}'] = float(np.degrees(np.arcsin(R.apply(CEN[k])[2])))
    print(t, 'land', round(float(AW[C >= 2].sum()/1e6), 1), 'shallow', round(float(AW[C == 1].sum()/1e6), 1), f'{time.time()-t0:.0f} s')
PLAT[0] = {BNAME[k] or f'block {k}': float(np.degrees(np.arcsin(CEN[k][2]))) for k in PTS}
OCEANS = [g for g in GN if g['kind'] == 'ocean']
OPEN = {}
oid = np.zeros((H, W), np.int16)
for i, g in enumerate(OCEANS, 1): cv2.circle(oid, (int(g['x']), int(g['y'])), 3, i, -1)
_, (iy, ix) = ndi.distance_transform_edt(oid == 0, return_indices=True); oid = np.where(OCN, oid[iy, ix], 0)
for i, g in enumerate(OCEANS, 1):
    m = oid == i
    if m.sum(): OPEN[g['name']] = max(OPEN.get(g['name'], 0), float(np.percentile(AGE[m], 99)))
np.savez_compressed('paleo.npz', **{f'c{t}': RES[t] for t in TIMES}, **{f'b{t}': RES[f'b{t}'] for t in TIMES})
json.dump(dict(times=TIMES, labels=LABELS, palaeolat=PLAT, breakup={BNAME[k] or str(k): BRK[k] for k in PTS},
               blocks={BNAME[k] or str(k): AREAB[k] for k in PTS}, ocean_opening=OPEN), open('paleo.json', 'w'), ensure_ascii=False, indent=1)
pal = np.array([[38, 52, 96], [150, 200, 230], [150, 185, 110], [196, 180, 120], [150, 90, 60], [255, 255, 255]], np.uint8)
im = np.concatenate([np.concatenate([pal[RES[50]], pal[RES[100]]], 1), np.concatenate([pal[RES[200]], pal[RES[300]]], 1)], 0)
cv2.imwrite('/tmp/paleo2.png', cv2.resize(im[..., ::-1], (2000, 1000), interpolation=cv2.INTER_AREA))
print(OPEN); print(f'done {time.time()-t0:.0f} s')
