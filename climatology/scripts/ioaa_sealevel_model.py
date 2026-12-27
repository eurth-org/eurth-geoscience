"""IOAA Climate Atlas of Eurth, Plate 16: sea level and coastal vulnerability (in the manner of the NOAA Sea Level Rise
Viewer and the USGS Coastal Vulnerability Index).
- Rate of sea-level rise relative to the land, 1993-2026: global mean 3.4 mm a year (satellite altimetry era; the
  warming of Plate 12 and the melt of Plate 8b), plus the ocean's own pattern (warm gyres and the western boundary
  currents of Plate 4b rise faster), minus the vertical motion of the land: glacial isostatic adjustment (the crust
  still rising where the ice sheets of Plate 11 stood, up to 10 mm a year, and the peripheral bulge sinking around them,
  Peltier, 2004) and the sinking of deltas (compaction of young sediment, 3-8 mm a year, Syvitski and others, 2009).
- Land at risk with +1 m: land below 1 m above the mean higher high water (half the spring range of Plate 15) that
  connects to the sea; low elevation coastal zone below 10 m (McGranahan and others, 2007).
- Deltas: river mouths of the IGS map (SIM 2026-8 rivers) on alluvial and deltaic deposits (Qa) with land below 10 m.
- Coastal vulnerability index (Thieler and Hammar-Klose, 1999): six variables ranked 1 (very low) to 5 (very high):
  geomorphology (rock coasts 1 ... deltas and beaches 5, from the geologic map), coastal slope (from the relief),
  relative sea-level rise, mean wave height (from the wind of Plate 3b), tidal range (Plate 15: microtidal coasts are
  more exposed) and storm surge (Plate 10b); CVI = sqrt(product/6), in quartiles of the coast.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
H, W = 2000, 4000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
km = 180/H*111.2
L8 = np.load('lv_new.npy') >= 1
LAND = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0; SEA = ~LAND
E = np.load('ioaa_elev.npy').astype(np.float32)
up2 = lambda A, it=cv2.INTER_LINEAR: cv2.resize(A.astype(np.float32), (W, H), interpolation=it)
rng = np.random.default_rng(16)
# ---------------------------------------------------------------- vertical land motion
LG = np.load('ioaa_lgm.npz'); THK = up2(LG['thk']); ICE_L = up2(LG['ice'].astype(np.float32)) > 0.5
PERM = cv2.resize(np.load('ioaa_snow.npz')['perm'].astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
gone = np.where(ICE_L & ~PERM, THK, 0)                                  # ice that has melted since the glacial maximum
GIA = 10.0*ndi.gaussian_filter(gone, 15)/3000
dmarg = geodist(~(~ICE_L), 4000.0)
BULGE = -1.5*np.exp(-((dmarg - 400)/250)**2)*(~ICE_L)*(ndi.gaussian_filter(gone, 40) > 50)
VLM = (GIA + BULGE).astype(np.float32)                                  # mm a year, + up
# ---------------------------------------------------------------- deltas
GU = cv2.resize(np.load('../geounits.npy'), (W, H), interpolation=cv2.INTER_NEAREST)
UDEF = json.load(open('../geounits.json')); code = [u[0] for u in UDEF]
QA = GU == code.index('Qa') + 1
REC = json.load(open('delta_record_2026.json'))['deltas']               # review F107: the published deltas and their rates of sinking
KEPT = []                                                               # a published delta on ice-age deposits keeps its ground, whole
for r_ in REC:
    if 'runs' in r_:
        k_ = np.zeros((H, W), bool); KEPT.append((k_, r_))
        for y_, a_, b_ in r_['runs']: k_[y_, a_:b_] = True
        QA |= k_
RIV8 = np.load('../geo_rivers8.npy')
RIV = RIV8.reshape(H, 2, W, 2).any(axis=(1, 3))
dsea = geodist(~(LAND), 4000.0)
mouth = RIV & (dsea <= 12)
lab, n = ndi.label(ndi.binary_dilation(mouth, iterations=3))
NAT = np.load('../nations.npy'); NATN = json.load(open('../nations_oil.json'))['names']
PL = json.load(open('../map_places_2026.json'))['places']
plx = np.array([p['x'] for p in PL]); ply = np.array([p['y'] for p in PL])
DELTA = np.zeros((H, W), np.int16); deltas = []
for i in range(1, n + 1):
    ys, xs = np.nonzero(lab == i); cy, cx = int(ys.mean()), int(xs.mean())
    win = (slice(max(cy - 30, 0), min(cy + 31, H)), slice(max(cx - 30, 0), min(cx + 31, W)))
    sub = LAND[win] & QA[win] & (E[win] < 10) & (dsea[win] < 150)
    if sub.sum() < 30: continue
    reg = np.zeros((H, W), bool); reg[win] = sub
    lb, nb = ndi.label(reg); keep = np.unique(lb[ys, xs]); keep = keep[keep > 0]
    if len(keep) == 0:
        keep = [np.argmax(np.bincount(lb[win].ravel())[1:]) + 1] if nb else []
    reg = np.isin(lb, keep); rec = None
    for k_, r_ in KEPT:
        if (reg & k_).any(): reg |= k_; rec = r_
    reg &= DELTA == 0
    A = float(area[reg].sum())
    if A < 4000: continue
    d2 = (plx - cx)**2 + (ply - cy)**2; k = int(np.argmin(d2))
    nn = NAT[reg].ravel(); nn = nn[nn > 0]; nat = NATN[int(np.bincount(nn).argmax()) - 1] if len(nn) else ''
    FEAT = json.load(open('map_features_2026.json')); SUBS_ = [(q['x']/2, q['y']/2, q['name']) for q in FEAT['sub-continents'] + FEAT['continents']]
    nm = PL[k]['name'] if d2[k] < 80**2 else (nat or min(SUBS_, key=lambda q: (q[0] - cx)**2 + (q[1] - cy)**2)[2])
    deltas.append(dict(name=f"{nm} Delta", nation=nat, area_km2=A, x=float(cx), y=float(cy), lat=float(lat[cy]), lon=float(lon[cx]), id=len(deltas) + 1, rec=rec))
    DELTA[reg & (DELTA == 0)] = len(deltas)
sink = [0.0]
for d in deltas:                                                        # the published rate; a new delta draws its own, from its place alone
    q_ = d['rec'] or min(REC, key=lambda r_: (r_['x'] - d['x'])**2 + (r_['y'] - d['y'])**2)
    if d['rec'] or np.hypot(q_['x'] - d['x'], q_['y'] - d['y']) <= 12: d['name'] = q_['name']    # and the published name (review F159)
    sink.append(q_['sink_mm'] if d.pop('rec') or np.hypot(q_['x'] - d['x'], q_['y'] - d['y']) <= 12
                else 3 + 5*np.random.default_rng([16, int(d['y'])//25, int(d['x'])//25]).random())
rng.random(50)                                                          # keeps the ocean's pattern below as published (49 deltas were drawn before it)
SUBS = np.where(DELTA > 0, -np.array(sink)[DELTA], 0).astype(np.float32)
SUBS = ndi.gaussian_filter(SUBS, 2)
# ---------------------------------------------------------------- sea-level rise
CU = np.load('ioaa_curr.npz')
psi = cv2.resize(np.nan_to_num(CU['psi']).astype(np.float32), (W, H))
nz = ndi.gaussian_filter(rng.normal(0, 1, (H, W)), 40, mode=('nearest', 'wrap')); nz /= nz.std()
ocean = 3.4 + 1.2*np.tanh(np.sign(lat)[:, None]*psi/30) + 0.6*nz      # review K5: higher rise in the subtropical gyres of both hemispheres
ocean = ndi.gaussian_filter(ocean, 6, mode=('nearest', 'wrap'))
RSLR = (ocean - VLM - SUBS).astype(np.float32)                           # relative, mm a year
# ---------------------------------------------------------------- inundation with +1 m
TD = np.load('ioaa_tide.npz'); _sp = np.nan_to_num(TD['spring'].astype(np.float32))
_, (_ty, _tx) = ndi.distance_transform_edt(~(_sp > 0), return_indices=True)    # review K4: the nearest wet cell, as Plates 15 and 22 do
SPR = cv2.resize(_sp[_ty, _tx], (W, H), interpolation=cv2.INTER_LINEAR)
_, (iy, ix) = ndi.distance_transform_edt(LAND, return_indices=True)
MHHW = 0.5*SPR[iy, ix]
low1 = LAND & (E < 1.0 + MHHW) & (dsea <= 200)
seed = ndi.binary_dilation(SEA, iterations=1)
labl, nl = ndi.label(low1 | SEA)
conn = np.isin(labl, np.unique(labl[SEA]))
RISK1 = low1 & conn
LECZ = LAND & (E < 10) & (dsea <= 200)
# ---------------------------------------------------------------- coastal vulnerability index
COAST = LAND & ndi.binary_dilation(SEA, iterations=1)
geo = np.full((H, W), 3, np.int8)
for c_, r_ in (('Ar', 1), ('Pt', 1), ('Mzi', 1), ('Czv', 2), ('Mzb', 2), ('Pzo', 2), ('Mzo', 2), ('Czo', 3), ('Pzs', 3), ('Mzs', 3), ('Ns', 4), ('Qg', 4), ('Qe', 5), ('Qa', 5)):
    geo[GU == code.index(c_) + 1] = r_
geo[DELTA > 0] = 5
slope = np.hypot(*np.gradient(ndi.gaussian_filter(np.where(LAND, E, 0), 2)))/ (km*1000)*100        # % (per cent rise)
s_r = 6 - np.digitize(slope, [0.02, 0.05, 0.12, 0.3])                    # gentle = 5
r_r = 1 + np.digitize(RSLR, [1.8, 2.5, 3.0, 3.4])
WS = np.load('ioaa_wind.npz'); wind = cv2.resize((0.5*(WS['sj'] + WS['su'])).astype(np.float32), (W, H))     # review K5: the mean speed, storms included, not the mean vector wind
_, (jy, jx) = ndi.distance_transform_edt(~(SEA & (geodist(~(SEA), 4000.0) > 30)), return_indices=True)
wave = 0.024*wind[jy, jx]**2                                            # significant wave height, m (fully developed: 0.024 U^2)
w_r = 1 + np.digitize(wave, [0.55, 0.85, 1.05, 1.25])
t_r = 5 - np.digitize(2*MHHW, [1, 2, 4, 6])                              # microtidal 5 ... macrotidal 1
RK = np.load('ioaa_cyclone_risk.npz'); surge = cv2.resize(RK['surge'].astype(np.float32), (W, H), interpolation=cv2.INTER_NEAREST)
surge = ndi.maximum_filter(surge, 5)
u_r = 1 + np.digitize(surge, [0.3, 0.8, 1.5, 2.5])
CVI = np.sqrt(geo.astype(float)*s_r*r_r*w_r*t_r*u_r/6)
q = np.percentile(CVI[COAST], [25, 50, 75])
CVC = np.where(COAST, 1 + np.digitize(CVI, q), 0).astype(np.int8)       # 1 low ... 4 very high
# ---------------------------------------------------------------- stats
landA = float(area[LAND].sum())
NAT2 = cv2.resize(NAT.astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST) if NAT.shape != (H, W) else NAT
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT2 == i); A = float(area[mm].sum())
    if A < 2e4: continue
    r1 = float(area[mm & RISK1].sum()); lz = float(area[mm & LECZ].sum())
    cm = mm & COAST
    nat.append(dict(name=nm, risk_km2=r1, risk_pct=100*r1/A, lecz_km2=lz, vh=100*float((cm & (CVC == 4)).sum())/max(cm.sum(), 1), rslr=float(np.median(RSLR[cm])) if cm.any() else 0))
for d in deltas:
    m = DELTA == d['id']
    d['risk_km2'] = float(area[m & RISK1].sum()); d['low5_km2'] = float(area[m & (E < 5)].sum()); d['subs'] = float(-np.median(SUBS[m])); d['rslr'] = float(np.median(RSLR[m]))
deltas.sort(key=lambda d: -d['area_km2'])
seen = {}
for d in deltas:
    seen[d['name']] = seen.get(d['name'], 0) + 1
    if seen[d['name']] > 1: d['name'] = d['name'].replace(' Delta', f" Delta {['II', 'III', 'IV', 'V', 'VI'][min(seen[d['name']] - 2, 4)]}")
places = []
for p in PL:
    x, y = int(p['x']), int(p['y'])
    if not (0 <= x < W and 0 <= y < H) or not LAND[y, x] or dsea[y, x] > 15: continue
    nb = NAT2[max(y-3, 0):y+4, max(x-3, 0):x+4].ravel(); nb = nb[nb > 0]; nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    places.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', elev=float(E[y, x]), rslr=float(RSLR[y, x]), cvi=int(max(CVC[max(y-2,0):y+3, max(x-2,0):x+3].max(), 1)),
                       risk=bool(RISK1[max(y-2,0):y+3, max(x-2,0):x+3].any())))
st = dict(gmsl=3.4, rslr_coast_median=float(np.median(RSLR[COAST])), risk_km2=float(area[RISK1].sum()), lecz_km2=float(area[LECZ].sum()), lecz_pct=100*float(area[LECZ].sum())/landA,
          gia_max=float(VLM.max()), bulge_min=float(BULGE.min()), deltas=deltas[:12], n_deltas=len(deltas),
          nations=sorted(nat, key=lambda d: -d['risk_km2'])[:12], places=sorted([p for p in places if p['elev'] < 5], key=lambda d: d['elev'])[:14],
          cvi_q=[float(v) for v in q], earth=dict(src='NOAA, IPCC AR6; McGranahan and others (2007)', gmsl=3.3, lecz_pct=2.2, gia_hudson=10))
np.savez_compressed('ioaa_sealevel.npz', wave=np.where(SEA, 0.024*wind**2, 0).astype(np.float32), rslr=RSLR, vlm=VLM, risk1=RISK1, lecz=LECZ, cvc=CVC, delta=DELTA, coast=COAST)
json.dump(dict(stats=st), open('ioaa_sealevel.json', 'w'), indent=1, ensure_ascii=False)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items() if not isinstance(v, (list, dict))})
print('deltas', [(d['name'], d['nation'], round(d['area_km2']/1e3, 1), round(d['subs'], 1)) for d in deltas[:12]])
print('nations', [(d['name'], round(d['risk_km2']/1e3, 1), round(d['vh'])) for d in st['nations']])
print('places', [(d['name'], d['nation'], round(d['elev'], 1), round(d['rslr'], 1), d['cvi']) for d in st['places']])
