# SIM 2026-28 - Lakes and wetlands of Eurth, after the Global Lakes and Wetlands Database (Lehner and
# Doll, 2004; GLWD v2, Lehner and others, 2025) and the lake-origin classes of Hutchinson (1957).
# 1. Lakes: the inland waters of the IGS base map. Origin from the geology: tectonic (rifts, grabens and
#    the troughs along plate boundaries, SIM 2026-1 and 2026-9), glacial (inside the ice of the last glacial
#    maximum, SIM 2026-22), volcanic (calderas and craters, SIM 2026-2), basin lakes of the dry interiors
#    (endorheic, SIM 2026-27), fluvial (floodplains) and coastal lagoons. Depth from the origin, the size
#    and the relief round the lake (after the depth-area relations of Messager and others, 2016).
# 2. Wetlands: peatlands (bogs and fens), freshwater marshes and swamps, floodplain wetlands, deltas,
#    mangroves and saline marshes and playas, from the soils (SIM 2026-23), surficial deposits (SIM 2026-21),
#    biomes (IOAA Plate 6), climate and the river network (SIM 2026-27).
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
rng = np.random.default_rng(2828)
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
LAND = landm | ice; WAT = ~LAND; LANDN = landm & ~ice
up2 = lambda A, o=1: cv2.resize(np.nan_to_num(A).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR if o else cv2.INTER_NEAREST)
E = np.load('clim/ioaa_elev.npy').astype(np.float32)
AI = up2(np.load('clim/ioaa_prec.npz')['ai']); TANN = np.nan_to_num(np.load('clim/ioaa_t.npz')['ann'].astype(np.float32), nan=10)
P = np.load('provinces.npy'); PDEF = json.load(open('provinces_def.json')); PI = {p[0]: i + 1 for i, p in enumerate(PDEF)}
GL = np.load('glacial.npz'); LGM = GL['lgm_ice']; PF = GL['permafrost']
SF = np.load('surficial.npz'); SU = SF['units']
SO = np.load('soils.npz'); ORD = SO['orders']
BA = np.load('basins.npz'); QA = BA['qa'].astype(np.float32); SINK = BA['sink']
BIO = np.load('clim/ioaa_biome.npz')['bio'][::2, ::2]
PEAT = np.load('peat.npy')
V = json.load(open('volc.json'))['V']
GN = json.load(open('geo_names_2026.json'))['labels']
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
CITY = json.load(open('cities_2026.json'))['cities']
GLJ = json.load(open('glacial.json'))
# plate boundaries
bnd = np.zeros((H, W), np.uint8)
for s in out:
    p = s['p']
    for i in range(len(p) - 1):
        if abs(p[i][0] - p[i + 1][0]) < W/2: cv2.line(bnd, (int(p[i][0]) % W, int(p[i][1])), (int(p[i + 1][0]) % W, int(p[i + 1][1])), 1, 1)
dB = ndi.distance_transform_edt(bnd == 0)*KM
vm = np.zeros((H, W), np.uint8)
for v in V:
    if v.get('land'): cv2.circle(vm, (int(v['x']) % W, int(np.clip(v['y'], 0, H - 1))), 1, 1, -1)
dV = ndi.distance_transform_edt(vm == 0)*KM
# ---------- 1. lakes ----------
lab, n = ndi.label(WAT)
for y in np.nonzero(WAT[:, 0] & WAT[:, -1])[0]:
    a_, b_ = lab[y, 0], lab[y, -1]
    if a_ != b_: lab[lab == b_] = a_
szw = ndi.sum(area, lab, np.arange(n + 1))
OCEAN = np.isin(lab, np.nonzero(szw > 2.0e6)[0]) & WAT
INL = WAT & ~OCEAN
il, ni = ndi.label(INL)
dcoast = ndi.distance_transform_edt(~OCEAN)*KM
mx = ndi.maximum_filter(E, size=9); RELIEF = mx - ndi.minimum_filter(np.where(LAND, E, 1e4), size=9)
LNAMES = [g for g in GN if any(w in g['name'] for w in ('Lake', 'See'))] + [dict(name='Lake Sinora', x=1050.0, y=1440.0)]
ORIG = ['Tectonic', 'Glacial', 'Volcanic', 'Interior basin', 'Fluvial', 'Coastal lagoon', 'Canal-linked']
LAKES = []; LK = np.zeros((H, W), np.int16); LO = np.zeros((H, W), np.int8)
objs = ndi.find_objects(il)
for k in range(1, ni + 1):
    sl = objs[k - 1]; m = il[sl] == k; a = float(area[sl][m].sum())
    if a < 150: continue
    ys, xs = np.nonzero(m); ys = ys + sl[0].start; xs = xs + sl[1].start
    cy, cx = float(ys.mean()), float(xs.mean())
    ring = ndi.binary_dilation(il == k, iterations=4) & LAND & ~(il == k)
    ai = float(np.median(AI[ring])) if ring.any() else 1.0
    prov = np.bincount(P[ring], minlength=len(PDEF) + 1) if ring.any() else np.zeros(len(PDEF) + 1)
    rift = prov[PI['RF']] > 0.2*prov.sum() or dB[ys, xs].min() < 60
    glac = LGM[ys, xs].mean() > 0.5
    volc = dV[ys, xs].min() < 25 and a < 15000
    rel = float(np.percentile(RELIEF[ring], 75)) if ring.any() else 100
    endo = bool(SINK[ys, xs].any())
    coast = dcoast[ys, xs].min() < 25 and a < 20000
    if volc: o = 2
    elif rift: o = 0
    elif glac: o = 1
    elif coast: o = 5
    elif endo and ai < 0.55: o = 3
    elif a < 3000: o = 4
    else: o = 0 if rel > 800 else (1 if TANN[ys, xs].mean() < 2 else 3)
    # depth: depth-area relations by origin, deepened by the relief round the lake
    base = {0: 160, 1: 45, 2: 120, 3: 9, 4: 6, 5: 4, 6: 30}[o]
    expo = {0: 0.22, 1: 0.18, 2: 0.12, 3: 0.18, 4: 0.10, 5: 0.10, 6: 0.15}[o]
    zmax = base*(a/1000)**expo*np.clip(0.6 + rel/1500, 0.6, 2.2)*np.exp(rng.normal(0, 0.15))
    if o == 0: zmax = min(zmax, 1700)
    zmean = zmax*{0: 0.42, 1: 0.38, 2: 0.45, 3: 0.35, 4: 0.40, 5: 0.40, 6: 0.4}[o]
    nm, canon = None, False
    for g in LNAMES:
        if np.min((xs - g['x'])**2 + (ys - g['y'])**2) < 30**2: nm, canon = g['name'], True
    if nm is None:
        for g in GLJ['lakes']:
            pass
    nt = {}
    for kk in np.unique(NAT[ring]) if ring.any() else []:
        if kk > 0: nt[NATN[kk - 1]] = float((NAT[ring] == kk).mean())
    LAKES.append(dict(id=k, name=nm, canon=canon, x=cx, y=cy, area=a, origin=ORIG[o], zmax=float(zmax), zmean=float(zmean),
                      vol=float(a*zmean/1000), endorheic=endo, saline=bool(endo and ai < 0.4), elev=float(np.median(E[ring])) if ring.any() else 0,
                      nations=sorted(nt, key=lambda q: -nt[q])))
    LK[ys, xs] = len(LAKES); LO[ys, xs] = o + 1
# names for the larger unnamed lakes: the nearest city (provisional)
CX = np.array([c['x'] for c in CITY]); CY = np.array([c['y'] for c in CITY]); used = set(l['name'] for l in LAKES if l['name'])
for l in sorted(LAKES, key=lambda l: -l['area']):
    if l['name'] or l['area'] < 2500: continue
    d = np.hypot(np.minimum(np.abs(CX - l['x']), W - np.abs(CX - l['x'])), CY - l['y']); j = int(np.argmin(d))
    lf = min([g for g in GN if g['kind'] == 'land' and '▲' not in g['name'] and 'River' not in g['name'] and 'Canal' not in g['name']], key=lambda g: min(abs(g['x'] - l['x']), W - abs(g['x'] - l['x']))**2 + (g['y'] - l['y'])**2)
    spec = lf['name'].split(' (')[0]
    for w_ in (' Mountains', ' Range', ' Desert', ' Mts.', ' Mts', ' Island Chain', ' Islands', ' Plateau', ' Basin', ' Peninsula'): spec = spec.replace(w_, '')
    nm = 'Lake ' + (CITY[j]['name'] if d[j] < 80 else (l['nations'][0].replace('-', ' ') if l['nations'] else spec))
    q = 2
    while nm in used: nm = nm.split(' (')[0] + f" ({['', '', 'II', 'III', 'IV', 'V'][min(q, 5)]})"; q += 1
    used.add(nm); l['name'] = nm; l['provisional'] = True
for l in LAKES:
    if l['name'] == 'Amber Lake': l['endorheic'] = False; l['saline'] = False; l['outflow'] = 'to the sea by the Canamo canals'   # linked to the sea (Canamo-Amber link)
print('lakes', len(LAKES), 'area Mkm2', round(sum(l['area'] for l in LAKES)/1e6, 2), 'volume km3', round(sum(l['vol'] for l in LAKES)))
for l in sorted(LAKES, key=lambda l: -l['area'])[:14]: print(l['name'], round(l['area']), l['origin'], round(l['zmax']), l['nations'][:2])
# ---------- 2. wetlands ----------
WT = np.zeros((H, W), np.int8)
slope = (ndi.maximum_filter(E, 3) - ndi.minimum_filter(np.where(LAND, E, 1e4), 3))
flat = slope < 60
nearwater = ndi.binary_dilation(INL | OCEAN, iterations=2)
river = QA > 300
fp = ndi.binary_dilation(river, iterations=3) & flat & LANDN & (SU == 1)
lowland = E < 600
WT[LANDN & flat & np.isin(BIO, (9,))] = 2                                       # freshwater marsh (flooded grasslands)
WT[LANDN & flat & lowland & (SU == 3) & (AI > 0.6)] = 2                          # marshes on lake beds of humid lands
WT[LANDN & (ORD == 2)] = 1                                                      # peatland (Histosols)
WT[LANDN & PEAT] = 1
bor = LANDN & flat & lowland & (AI > 0.75) & np.isin(BIO, (6, 11)) & np.isin(SU, (7, 8, 3, 1))
WT[bor & ((PF >= 1) | (SU == 3) | (ndi.uniform_filter(rng.random((H, W)).astype(np.float32), 9) > 0.5))] = 1   # boreal and tundra mires on drift
patch = ndi.uniform_filter(rng.random((H, W)).astype(np.float32), 7) > 0.5
WT[LANDN & flat & lowland & (TANN < 8) & (TANN > -8) & (AI > 1.0) & np.isin(SU, (7, 8, 3, 1)) & patch & (WT == 0)] = 1   # raised bogs and fens of cool humid lowlands
WT[LANDN & flat & lowland & (AI > 0.6) & ndi.binary_dilation(INL, iterations=3) & (WT == 0)] = 2                        # lake-shore marshes
WT[LANDN & flat & (SU == 4) & (AI > 0.6) & (dcoast < 30) & (WT == 0)] = 2                                               # coastal marshes
WT[fp & (AI > 0.4) & (WT == 0)] = 3                                             # floodplain wetland
swamp = LANDN & flat & lowland & (AI > 1.2) & (TANN > 20) & np.isin(SU, (1, 3))
WT[swamp & (WT == 0)] = 2                                                       # swamp forest
WT[LANDN & (SU == 4) & ndi.binary_dilation(QA > 1500, iterations=12) & (dcoast < 150)] = 4   # deltas
WT[LANDN & (dcoast < 15) & (TANN > 23) & (np.isin(BIO, (14,)) | ((SU == 4) & (AI > 0.8)))] = 5   # mangroves
sinknear = ndi.binary_dilation(SINK, iterations=30)
WT[LANDN & flat & lowland & (SU == 3) & (AI < 0.3) & sinknear] = 6               # saline marsh, salt pan, playa
WT[~LANDN] = 0
WT = ndi.median_filter(WT, 3); WT[~LANDN] = 0
# fifth review Y11 (the owner, 24 December 2026): Tavok's values are those of a published issue (tavok_lock.py)
import sys as _sys; _sys.path.insert(0, 'clim'); from tavok_lock import lock_array
WT = lock_array(WT, 'lakes', 'wetland', 'clim/')
WTN = ['Peatland (bog and fen)', 'Freshwater marsh and swamp', 'Floodplain wetland', 'Delta', 'Mangrove', 'Saline marsh, salt pan and playa']
WA = [float(area[WT == k].sum()) for k in range(1, 7)]
print('wetlands Mkm2', [round(a/1e6, 2) for a in WA], 'total', round(sum(WA)/1e6, 2))
# share of the land under lakes and wetlands, 2-degree cells
cell = 44
wl = ((WT > 0) | INL).astype(np.float32)*area; tl = (LAND | INL).astype(np.float32)*area
fr = cv2.resize(cv2.resize(wl, (W//cell, H//cell), interpolation=cv2.INTER_AREA)/np.maximum(cv2.resize(tl, (W//cell, H//cell), interpolation=cv2.INTER_AREA), 1e-6), (W, H), interpolation=cv2.INTER_LINEAR)
FRAC = np.where(LAND | INL, fr, np.nan)
FRAC = lock_array(np.nan_to_num(FRAC, nan=-1).astype(np.float32), 'lakes', 'frac', 'clim/')
# carbon in peatlands (soil organic carbon of SIM 2026-23 where peat lies)
SOC = SO['soc'].astype(np.float32)
PC = lock_array(np.where(WT == 1, SOC, 0), 'lakes', 'peat_c', 'clim/'); PEATC = float((PC*area*100).sum()/1e9)
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    wa = np.bincount(WT[m], weights=area[m], minlength=7)
    la = float(sum(l['area']*(1.0 if len(l['nations']) == 1 else 0.5) for l in LAKES if l['nations'] and l['nations'][0] == nm))
    tot = float(wa[1:].sum())
    if tot + la > 0: NT.append(dict(name=nm, wet=tot, lakes=la, share=float((tot + la)/area[m].sum()), dom=WTN[int(np.argmax(wa[1:]))] if tot > 0 else None))
np.savez_compressed('lakes.npz', lake=LK, origin=LO, wetland=WT, frac=np.nan_to_num(FRAC, nan=-1).astype(np.float32), peat_c=np.round(PC).astype(np.int16))
json.dump(dict(lakes=LAKES, origins=ORIG, wetlands=WTN, wet_km2=WA, peat_pg=PEATC, nations=NT,
               total=dict(lakes_km2=float(area[INL].sum()), nlakes=len(LAKES), vol=float(sum(l['vol'] for l in LAKES)), land=float(area[LAND].sum()))),
          open('lakes.json', 'w'), ensure_ascii=False)
print('peat carbon Pg', round(PEATC))
for nn in sorted(NT, key=lambda n: -(n['wet'] + n['lakes']))[:10]: print(nn['name'], round((nn['wet'] + nn['lakes'])/1e3), nn['dom'])
print(f'done {time.time()-t0:.0f} s')
