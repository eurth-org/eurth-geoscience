# SIM 2026-25 - Bathymetry and undersea features of Eurth, modelled on the GEBCO grid and the
# IHO-IOC GEBCO Gazetteer of Undersea Feature Names (IHO-IOC, 2019, Bathymetric Publication B-6).
# 1. Depth. The cartographers' map paints five depth zones (0-200, 200-1000, 1000-4000, 4000-6000 m and
#    deeper); every pixel stays in its zone. Inside a zone the depth follows a model: the plate-cooling
#    curve on the age of the ocean floor (SIM 2026-5; Stein and Stein, 1992), the continental shelf, slope
#    and rise, the trenches along the subduction zones (SIM 2026-1), the hotspot swells and seamount chains,
#    and the oceanic plateaus of the large igneous provinces.
# 2. Undersea features named after IHO-IOC rules (a specific term from a nearby geographic feature, then
#    the generic term): mid-ocean ridges and rises, trenches and their deeps, abyssal plains, plateaus,
#    seamount chains, fracture zones. Names of the cartographers' map are kept.
# 3. Seafloor geomorphic provinces (after Harris and others, 2014), seafloor gradient and residual depth.
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
rng = np.random.default_rng(2525)
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
LANDICE = landm | ice
D = json.load(open('volc.json')); HOT = D['HOT']; LIPS = D['LIP'] if isinstance(D['LIP'], list) else [D['LIP']]
GN = json.load(open('geo_names_2026.json'))['labels']
AGE = cv2.resize(np.nan_to_num(np.load('oceanage.npy'), nan=150).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR)
OM = cv2.resize(np.load('oceanmask.npy').astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
def fbm(scales, amps, seed):
    r = np.random.default_rng(seed); o = np.zeros((H, W), np.float32)
    for s, a in zip(scales, amps):
        n = r.standard_normal((H//s + 3, W//s + 3)).astype(np.float32)
        f_ = cv2.resize(n, (W + 3*s, H + 3*s), interpolation=cv2.INTER_CUBIC)[s:s + H]
        k_ = min(2*s, W//4); w_ = ((np.arange(k_) + 0.5)/k_).astype(np.float32)[None, :]     # second check (C): the west edge fades
        g_ = f_[:, s:s + W].copy(); g_[:, :k_] = (1 - w_)*f_[:, s + W:s + W + k_] + w_*g_[:, :k_]   # into the east edge's continuation
        o += a*g_
    return o
wrapd = lambda m, **k: ndi.distance_transform_edt(np.concatenate([m[:, -400:], m, m[:, :400]], 1), **k)
def dist(m):
    return wrapd(~m)[:, 400:400 + W]*KM
# ---------- the five zones of the map ----------
ZC = np.array([[197, 240, 253], [172, 219, 251], [118, 213, 245], [136, 194, 240], [113, 171, 216]], float)
ZL = [0, 200, 1000, 4000, 6000]; ZH = [200, 1000, 4000, 6000, 11000]
NMs = NM[..., :3].astype(np.float32)
best_ = np.full((H, W), 1e9, np.float32); Z = np.zeros((H, W), np.int8)
for k_, c_ in enumerate(ZC):
    d_ = ((NMs - c_.astype(np.float32))**2).sum(-1); m_ = d_ < best_; best_[m_] = d_[m_]; Z[m_] = k_
class _D: pass
dz = _D(); dz.min = lambda axis: best_
SEA = ~LANDICE
ok = SEA & (best_ < 30**2) & ~ndi.binary_dilation(LANDICE, iterations=3)        # the coast line is drawn dark and antialiased
_, (iy, ix) = ndi.distance_transform_edt(~ok, return_indices=True); Z = Z[iy, ix]          # lines and labels at sea take the zone round them
Z = ndi.median_filter(Z, 3).astype(np.int8); Z[~SEA] = -1
# the hadal zone is the trench floors: specks of its colour along the coast lines are antialiasing
_dl0 = ndi.distance_transform_edt(np.concatenate([~LANDICE[:, -50:], ~LANDICE, ~LANDICE[:, :50]], 1))[:, 50:50 + W]*KM
_h = (Z == 4) & (_dl0 > 25); _lb, _n = ndi.label(_h); _sz = ndi.sum(area, _lb, np.arange(1, _n + 1))
_keep = np.zeros(_n + 1, bool); _keep[1:] = _sz > 4000
Z[(Z == 4) & ~_keep[_lb]] = 3
# ---------- the model ----------
d_oc = np.where(AGE < 20, 2600 + 365*np.sqrt(np.clip(AGE, 0, None)), 5651 - 2473*np.exp(-0.0278*AGE))
dl = dist(LANDICE)
d_ct = np.where(dl < 120, 60 + 1.2*dl, np.where(dl < 260, 200 + (dl - 120)*20, 3000 + (dl - 260)*6))      # shelf, slope, rise
oc_w = np.clip((dl - 150)/250, 0, 1)*OM
MOD = oc_w*d_oc + (1 - oc_w)*np.minimum(d_ct, d_oc)
# trenches
tr = np.zeros((H, W), np.uint8); RID = np.zeros((H, W), np.uint8); FZ = np.zeros((H, W), np.uint8)
TSEG = []
for s in out:
    p = s['p']; cls = s['cls']
    for i in range(len(p) - 1):
        a_, b_ = p[i], p[i + 1]
        if abs(a_[0] - b_[0]) > W/2: continue
        tgt = {'C': tr, 'D': RID, 'T': FZ}[cls[i]]
        cv2.line(tgt, (int(a_[0]) % W, int(a_[1])), (int(b_[0]) % W, int(b_[1])), 1, 1)
for r_ in D['IRIFT']:
    pp = np.array(r_['pts'])
    for i in range(len(pp) - 1): cv2.line(RID, (int(pp[i][0]) % W, int(pp[i][1])), (int(pp[i + 1][0]) % W, int(pp[i + 1][1])), 1, 1)
dT = dist(tr > 0); dR = dist(RID > 0); dF = dist(FZ > 0)
MOD = MOD + 3800*np.exp(-(dT/45)**2)*(SEA & (dl > 40)) - 1500*np.exp(-(dT/160)**2)*(SEA & (dl > 40))*0.25
MOD = MOD - 600*np.exp(-(dR/25)**2)*OM                                                         # axial highs
MOD = MOD + 350*np.exp(-(dF/12)**2)*OM                                                         # fracture-zone troughs
# hotspot swells and seamount chains
hs = np.zeros((H, W), np.uint8); SMT = []
for h_ in HOT:
    tk = np.array([[q[1], q[2]] for q in h_['track'] if q[0] <= 70])
    for i in range(len(tk) - 1): cv2.line(hs, (int(tk[i][0]) % W, int(tk[i][1])), (int(tk[i + 1][0]) % W, int(tk[i + 1][1])), 1, 2)
dH = dist(hs > 0)
MOD = MOD - 1100*np.exp(-(dH/300)**2)*OM
# seamounts along the tracks and scattered over old ocean floor
SM = np.zeros((H, W), np.float32)
for h_ in HOT:
    for q in h_['track'][::6]:
        x, y = int(q[1]) % W, int(np.clip(q[2], 0, H - 1))
        if SEA[y, x] and q[0] <= 70: SM[y, x] = 2600 + 1200*rng.random(); SMT.append((x, y, h_['name']))
for _ in range(1400):
    y, x = rng.integers(0, H), rng.integers(0, W)
    if SEA[y, x] and OM[y, x] and dl[y, x] > 300 and AGE[y, x] > 20: SM[y, x] = 900 + 1700*rng.random()**2
SM = ndi.maximum_filter(SM, 3); SM = ndi.gaussian_filter(SM, 2.2)*9
LIPm = np.zeros((H, W), np.uint8)
for l in LIPS: cv2.fillPoly(LIPm, [np.round(np.array(l['poly'])).astype(np.int32).reshape(-1, 1, 2)], 1)
MOD = MOD - SM - 1800*ndi.gaussian_filter(LIPm.astype(np.float32), 6)*SEA
MOD = MOD + 180*fbm([40, 12, 4], [1.0, 0.6, 0.35], 25)*OM                                       # abyssal hills
# ---------- into the zones of the map ----------
lo = np.array(ZL, float)[np.clip(Z, 0, 4)]; hi = np.array(ZH, float)[np.clip(Z, 0, 4)]
hi = np.where(Z == 4, 11000, hi)
DEP = np.clip(MOD, lo + 0.02*(hi - lo), hi - 0.02*(hi - lo))
for _ in range(2):
    DEP = ndi.gaussian_filter(DEP, 1.2, mode=('nearest', 'wrap')); DEP = np.clip(DEP, lo + 1, hi - 1)
DEP[~SEA] = 0
# trench floors in the hadal zone of the map: the deepest
hadal = SEA & (Z == 4)
DEP = np.where(hadal, np.clip(6000 + (DEP - 6000)*1.0 + 3500*np.exp(-(dT/35)**2), 6001, 10950), DEP)
DEP = np.where(SEA, DEP, 0).astype(np.float32)
print('zones', [round(float(area[Z == k].sum()/1e6), 1) for k in range(5)], 'max', DEP.max())
# ---------- derived: gradient, residual depth, geomorphic provinces ----------
gy, gx = np.gradient(DEP); GRAD = np.degrees(np.arctan(np.hypot(gx/(KM*1000*CL), gy/(KM*1000))))
RES = np.where(OM & SEA & (dl > 350), d_oc - DEP, np.nan)                                                     # positive: shallower than its age predicts
GEO = np.zeros((H, W), np.int8) - 1
GEO[SEA] = 3                                                                                    # abyss (hills)
GEO[SEA & (DEP < 200) & (dl < 400)] = 0                                                          # shelf
GEO[SEA & (DEP >= 200) & (DEP < 3000) & ~OM] = 1                                                 # slope
GEO[SEA & (DEP >= 3000) & ~OM] = 2                                                               # rise
GS = ndi.uniform_filter(GRAD, 15)
abyss = SEA & OM & (Z == 3)
flat = GS < np.percentile(GS[abyss], 35)
GEO[abyss & flat & (dl < 1500) & (dR > 400) & (AGE > 25)] = 4                                           # abyssal plain
GEO[SEA & OM & (dR < 220)] = 5                                                                   # ridge
GEO[SEA & ((LIPm > 0) | ((Z <= 2) & OM & (dl > 300) & (dR > 220) & (SM < 600)))] = 6              # plateau
GEO[SEA & (SM > 700)] = 7                                                                        # seamounts
GEO[hadal | (SEA & (dT < 60) & (DEP > 5500))] = 8                                                # trench
GEON = ['Continental shelf', 'Continental slope', 'Continental rise', 'Abyss (abyssal hills)', 'Abyssal plain', 'Mid-ocean ridge', 'Plateau and rise', 'Seamount and guyot', 'Trench (hadal)']
# ---------- names ----------
SEAS = [g for g in GN if g['kind'] in ('sea', 'ocean') and 'Lake' not in g['name'] and 'Sanctuary' not in g['name']]
LANDN_ = [g for g in GN if g['kind'] == 'land']
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
def wd(x1, x2): d_ = abs(x1 - x2); return min(d_, W - d_)
def nearest(L, x, y): return min(L, key=lambda g: wd(g['x'], x)**2 + (g['y'] - y)**2)
def spec(nm):
    for t in (' Ocean', ' Sea', ' Bay', ' Bight', ' Strait', ' Passage'): nm = nm.replace(t, '')
    nm = nm.split(' (')[0]
    for w_ in (' Range', ' Mountains', ' Mts.', ' Mts', ' Island Chain', ' Islands', ' Desert', ' Peninsula', ' Plateau', ' Basin'): nm = nm.replace(w_, '')
    return nm.replace('Gulf of ', '').replace('Baie d\'', '').replace('Bahia del ', '')
def nation_near(x, y, r=60):
    win = NAT[max(y - r, 0):y + r, max(x - r, 0):x + r]; v = win[win > 0]
    return NATN[int(np.bincount(v).argmax()) - 1] if v.size else None
OCN = [g for g in GN if g['kind'] == 'ocean']
FEAT = []; used = set()
def add(name, kind, x, y, **k):
    base = name; n = 2
    while name in used: name = f"{base} {['', '', 'II', 'III', 'IV', 'V'][min(n, 5)]}"; n += 1
    used.add(name); FEAT.append(dict(name=name, kind=kind, x=float(x), y=float(y), **k)); return name
# mid-ocean ridges: runs of divergent boundary under the sea, named after the ocean
RUNS = []
for s_ in out:
    p = s_['p']; cls = np.array(s_['cls']); i = 0
    while i < len(cls):
        j = i
        while j < len(cls) and cls[j] == 'D': j += 1
        if j - i >= 40:
            seg = p[i:j]; sea_ = SEA[seg[:, 1].astype(int).clip(0, H - 1), seg[:, 0].astype(int) % W]
            if sea_.mean() > 0.8: RUNS.append((seg, s_))
        i = max(j, i + 1)
RIDGES = {}
for seg, s_ in RUNS:
    m_ = seg[len(seg)//2]; o_ = nearest(OCN, m_[0], m_[1]); oc = spec(o_['name'])
    L_ = float(np.sum(np.hypot(*np.diff(seg, axis=0).T))*KM)
    RIDGES.setdefault(oc, []).append((L_, seg, s_))
RNAME = {}
for oc, L in RIDGES.items():
    L.sort(key=lambda q: -q[0])
    for r, (L_, seg, s_) in enumerate(L[:2]):
        if L_ < 1500: continue
        vn = np.abs(np.array(s_['vn'])).mean() if 'vn' in s_ else 4.0
        gen = 'Rise' if vn > 7 else 'Ridge'
        pa, pb = NAMES[s_['a']].replace(' Plate', ''), NAMES[s_['b']].replace(' Plate', '')
        nm = ((f"Mid-{oc} {gen}" if ' ' not in oc else f"{oc} {gen}") if r == 0 else f"{pa}–{pb} {gen}")
        if nm in used: nm = f"{pa}–{pb} {gen}"
        if nm in used: nm = f"{['North', 'South'][int(seg[len(seg)//2][1] > H/2)]} {pa}–{pb} {gen}"
        d_ = DEP[seg[:, 1].astype(int).clip(0, H - 1), seg[:, 0].astype(int) % W]
        m_ = seg[len(seg)//2]
        add(nm, 'Mid-ocean ridge', m_[0], m_[1], depth=float(np.percentile(d_, 50)), length=L_, pts=seg[::4].tolist(), rate=float(vn))
# trenches: connected hadal zones along a subduction zone
lab_, n_ = ndi.label(ndi.binary_closing(hadal, iterations=3))
for k in range(1, n_ + 1):
    m = lab_ == k
    if area[m].sum() < 15000: continue
    yy_, xx_ = np.nonzero(m); i = np.argmax(np.where(m, DEP, 0)[yy_, xx_]); y0, x0 = yy_[i], xx_[i]
    nt = nation_near(int(x0), int(y0), 120); lf = nearest(LANDN_, x0, y0)
    nm = (nt.replace('-', ' ') if nt else spec(lf['name'])) + ' Trench'
    if nm in used: nm = spec(nearest(SEAS, x0, y0)['name']) + ' Trench'
    if nm in used: nm = spec(lf['name']) + ' Trench'
    L_ = float(max(np.ptp(xx_), np.ptp(yy_))*KM)
    nm = add(nm, 'Trench', xx_.mean(), yy_.mean(), depth=float(DEP[y0, x0]), length=L_, deep=[float(x0), float(y0)])
    FEAT[-1]['deepname'] = nm.replace(' Trench', ' Deep')
# abyssal plains: wide flat floors of the deepest-but-one zone
pl, n_ = ndi.label(ndi.binary_opening(GEO == 4, iterations=2))
sz = ndi.sum(area, pl, np.arange(1, n_ + 1))
for k in np.argsort(-sz)[:14]:
    if sz[k] < 200000: break
    m = pl == k + 1; yy_, xx_ = np.nonzero(m); cy, cx = yy_.mean(), xx_.mean()
    if not m[int(cy), int(cx)]: i = np.argmin((yy_ - cy)**2 + (xx_ - cx)**2); cy, cx = yy_[i], xx_[i]
    g = nearest(SEAS, cx, cy)
    add(spec(g['name']) + ' Abyssal Plain', 'Abyssal plain', cx, cy, depth=float(np.median(DEP[m])), area=float(sz[k]))
# plateaus
pt, n_ = ndi.label(ndi.binary_opening(GEO == 6, iterations=2))
sz = ndi.sum(area, pt, np.arange(1, n_ + 1))
for k in np.argsort(-sz)[:8]:
    if sz[k] < 150000: break
    m = pt == k + 1; yy_, xx_ = np.nonzero(m); cy, cx = yy_.mean(), xx_.mean()
    g = nearest(SEAS + LANDN_, cx, cy); add(spec(g['name']) + ' Plateau', 'Plateau', cx, cy, depth=float(np.percentile(DEP[m], 10)), area=float(sz[k]))
# seamount chains: the hotspot tracks under the sea
for h_ in HOT:
    tk = [(q[1] % W, q[2]) for q in h_['track'] if q[0] <= 70 and SEA[int(np.clip(q[2], 0, H - 1)), int(q[1]) % W]]
    if len(tk) < 12: continue
    nm = h_['name'].replace(' Hotspot', '').replace(' Plume', '').replace(' Ridge', '')
    mid = tk[len(tk)//2]; gen = 'Seamounts' if len(tk) < 60 else 'Seamount Chain'
    xs = np.array(tk)
    add(f"{nm} {gen}", 'Seamount chain', mid[0], mid[1], depth=float(min(DEP[int(np.clip(y, 0, H - 1)), int(x)] for x, y in tk)), length=float(len(tk)*0.5*h_['speed']*10), pts=xs[::3].tolist())
# fracture zones: the longest transforms at sea
TF = []
for s in out:
    p = s['p']; cls = np.array(s['cls']); i = 0
    while i < len(cls):
        j = i
        while j < len(cls) and cls[j] == 'T': j += 1
        if j - i >= 25:
            seg = p[i:j]; sea_ = SEA[seg[:, 1].astype(int).clip(0, H - 1), seg[:, 0].astype(int) % W].mean()
            if sea_ > 0.9: TF.append(seg)
        i = max(j, i + 1)
TF = sorted(TF, key=len, reverse=True)[:10]
for seg in TF:
    m_ = seg[len(seg)//2]; g = nearest(SEAS + LANDN_, m_[0], m_[1])
    add(spec(g['name']) + ' Fracture Zone', 'Fracture zone', m_[0], m_[1], length=float(len(seg)*np.mean(np.hypot(*np.diff(seg, axis=0).T))*KM), pts=seg[::3].tolist())
# names of the map kept as undersea features
for g in GN:
    if g['name'] in ('DragonRyders Deep',):
        x0, y0 = int(g['x']), int(g['y']); w_ = DEP[max(y0 - 30, 0):y0 + 30, max(x0 - 30, 0):x0 + 30]
        add(g['name'], 'Deep', g['x'], g['y'], depth=float(w_.max()), canon=True)
for f in FEAT: print(f['kind'], '|', f['name'], round(f.get('depth', 0)))
# ---------- oceans ----------
OC = {}
for g in OCN: OC.setdefault(g['name'], []).append(g)
seeds = np.zeros((H, W), np.int16); onames = list(OC)
for k, nm in enumerate(onames, 1):
    for g in OC[nm]: cv2.circle(seeds, (int(g['x']), int(g['y'])), 3, k, -1)
_, (iy, ix) = ndi.distance_transform_edt(seeds == 0, return_indices=True); OID = np.where(SEA, seeds[iy, ix], 0)
OS = []
for k, nm in enumerate(onames, 1):
    m = OID == k; a = area[m]
    i = np.argmax(np.where(m, DEP, 0)); y0, x0 = np.unravel_index(i, DEP.shape)
    OS.append(dict(name=nm, area=float(a.sum()), mean=float((DEP[m]*a).sum()/a.sum()), max=float(DEP[y0, x0]), vol=float((DEP[m]/1000*a).sum())))
TOT = dict(area=float(area[SEA].sum()), mean=float((DEP*area)[SEA].sum()/area[SEA].sum()), vol=float((DEP/1000*area)[SEA].sum()), max=float(DEP.max()),
           zones=[float(area[Z == k].sum()) for k in range(5)], geo=[float(area[GEO == k].sum()) for k in range(9)])
y0, x0 = np.unravel_index(np.argmax(DEP), DEP.shape); TOT['deepest'] = dict(x=int(x0), y=int(y0), depth=float(DEP[y0, x0]))
print(TOT['mean'], TOT['max'], TOT['area']/1e6)
for o in OS: print(o)
np.savez_compressed('bathy.npz', depth=np.round(DEP).astype(np.int16), zone=Z, geo=GEO, grad=np.round(GRAD*100).astype(np.int16),
                    res=np.nan_to_num(np.round(RES), nan=-32768).astype(np.int16), ocean=OID.astype(np.int8))
json.dump(dict(features=FEAT, oceans=OS, total=TOT, geo_names=GEON, zone_bounds=[ZL, ZH]), open('bathy.json', 'w'), ensure_ascii=False)
print(f'done {time.time()-t0:.0f} s')
