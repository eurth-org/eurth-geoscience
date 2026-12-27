# SIM 2026-21 - Surficial geology and karst of Eurth, after the USGS maps of surficial materials
# (Soller and others, 2009) and of karst (Weary and Doctor, 2014).
# 1. Quaternary deposits and other surficial materials: alluvium, alluvial fans, lake and playa
#    deposits, coastal and deltaic deposits, dune sand, loess, glacial till and outwash (inside and
#    at the margin of the ice of the last glacial maximum, IOAA Plate 11), volcanic deposits,
#    residuum on bedrock (thick where the climate is warm and wet), thin residuum and bare rock, ice.
# 2. Karst: carbonate rocks of the platform cover (the karst aquifers of SIM 2026-16), by climate;
#    evaporite karst in dry basins; volcanic pseudokarst (lava tubes) in young basalts; main caves.
# 3. Depth to bedrock (after Pelletier and others, 2016) and thickness of the Quaternary deposits.
import numpy as np, json, time, re
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
rng = np.random.default_rng(2121)
KM = 10.0075; LANDN = landm & ~ice; LAND = landm | ice
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
up2 = lambda A, o=1: ndi.zoom(np.concatenate([A[:, -2:], A, A[:, :2]], 1), 2, order=o)[:H, 4:4 + W]
E = np.load('clim/ioaa_elev.npy').astype(np.float32); GU = np.load('geounits.npy'); HC = np.load('hydro_cls.npy'); SED = np.load('sediment.npy')
LV = np.load('clim/lv_new.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
PR = np.nan_to_num(up2(np.load('clim/ioaa_prec.npz')['ann'].astype(np.float32)), nan=800.0)
AI = np.nan_to_num(up2(np.load('clim/ioaa_prec.npz')['ai'].astype(np.float32)), nan=1.0)
TT = np.load('clim/ioaa_t.npz'); _ta = TT['ann'].astype(np.float32)          # review O1: 'ann' is already 2000 x 4000
TANN = np.nan_to_num(_ta if _ta.shape == (H, W) else up2(_ta), nan=10.0)
LG = np.load('clim/ioaa_lgm.npz'); LGMICE = up2(LG['ice'].astype(np.uint8), 0) > 0; LGMLAKE = up2(LG['lake'].astype(np.uint8), 0) > 0
DU = np.load('clim/ioaa_dust.npz'); ST = up2(DU['stype'].astype(np.uint8), 0); DEP = np.nan_to_num(up2(DU['dep'].astype(np.float32)))
riv = np.load('geo_rivers8.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
CITY = json.load(open('cities_2026.json'))['cities']; VOLC = json.load(open('volc.json'))['V']
print('TANN', TT.files[0], float(np.nanmin(TANN)), float(np.nanmax(TANN)))
mx = ndi.maximum_filter(E, size=(3, 3), mode=('nearest', 'wrap')); mn = ndi.minimum_filter(E, size=(3, 3), mode=('nearest', 'wrap'))
REL = mx - mn; SLOPE = 32*(1 - np.exp(-REL/1300.0))
coast = ndi.distance_transform_edt(LAND)*KM
arid = AI < 0.2; semi = (AI >= 0.2) & (AI < 0.5)
# ---------- 1. surficial units ----------
UNITS = ['Alluvium and floodplain deposits', 'Alluvial fans and pediment gravels', 'Lake and playa deposits', 'Coastal and deltaic deposits',
         'Dune sand', 'Loess', 'Glacial till', 'Glacial outwash', 'Volcanic deposits (lava fields and ash)', 'Thick residuum (saprolite, laterite)',
         'Thin residuum and bare rock', 'Glaciers and ice sheets']
S = np.zeros((H, W), np.uint8)
humid = AI >= 0.65
S[LANDN] = 11
S[LANDN & (SLOPE < 14) & humid & (TANN > 16)] = 10                        # deep tropical weathering
S[LANDN & (SLOPE < 8) & ~arid & (TANN <= 16)] = 10
lgm_margin = ndi.binary_dilation(LGMICE, iterations=15) & ~LGMICE          # 150 km outside the ice
S[LANDN & LGMICE & (SLOPE < 18)] = 7
S[LANDN & (GU == 9)] = 7
S[LANDN & lgm_margin & (SLOPE < 10)] = 8
# loess: downwind belt beyond the outwash in cool dry-to-subhumid plains, and downwind of the deserts
loessbelt = ndi.binary_dilation(LGMICE, iterations=60) & ~ndi.binary_dilation(LGMICE, iterations=15)
S[LANDN & loessbelt & (SLOPE < 8) & (AI < 1.0) & (np.abs(lat)[:, None] > 30) & ~np.isin(S, (7,))] = 6
S[LANDN & (DEP > np.percentile(DEP[LANDN], 88)) & (SLOPE < 8) & ~arid & ~np.isin(S, (7, 8))] = 6
S[LANDN & ((ST == 1) | (GU == 8)) & arid] = 5
S[LANDN & (ST == 2)] = 3
fan = LANDN & (arid | semi) & (SLOPE < 8) & (ndi.maximum_filter(SLOPE, 9) > 16)
S[fan] = 2
alluv = LANDN & ndi.binary_dilation(riv, iterations=1) & (LV <= 2) & (SLOPE < 12)
S[alluv | (LANDN & (GU == 7) & (coast > 60))] = 1
S[LANDN & (GU == 7) & (coast <= 60) & (LV == 1) & (SED > 2)] = 4            # deltas
S[LANDN & (LV == 1) & (coast <= 15) & (SLOPE < 3) & np.isin(GU, (7, 10)) & ~np.isin(S, (7,))] = 4   # beaches, barriers, marshes
S[LANDN & ((GU == 22) | LGMLAKE) & ~(GU == 22)] = 3
volc = np.zeros((H, W), bool)
for v in VOLC:
    if v['setting'] in ('extinct',): continue
    y0, x0 = int(np.clip(v['y'], 0, H - 1)), int(v['x']) % W
    volc[max(y0 - 3, 0):y0 + 4, max(x0 - 3, 0):x0 + 4] = True
S[LANDN & ((GU == 13) | volc)] = 9
S[ice] = 12
S[~LAND] = 0
# speckle clean-up on land (majority of 5 x 5, ice and coast kept)
best = S.copy(); bc = np.zeros((H, W), np.float32)
for v in range(1, 13):
    c = ndi.uniform_filter((S == v).astype(np.float32), 5, mode=('nearest', 'wrap')); m = c > bc; best[m] = v; bc[m] = c[m]
S = np.where(LANDN & ~np.isin(S, (4, 9)), best, S).astype(np.uint8); S[ice] = 12; S[~LAND] = 0
SH = {UNITS[i - 1]: float(area[S == i].sum()) for i in range(1, 13)}
print('units (Mkm2)', {k[:18]: round(v/1e6, 2) for k, v in SH.items()}, f'{time.time()-t0:.0f} s')
# ---------- 2. karst ----------
carb = LANDN & np.isin(GU, (11, 12)) & np.isin(HC, (4, 5))
ES = NATN.index('Esonice') + 1 if 'Esonice' in NATN else -1
carb |= LANDN & (GU == 16) & (HC == 4) & (NAT == ES)                       # Esonice's limestone (lore, SIM 2026-16)
K = np.zeros((H, W), np.uint8)
K[carb & (AI >= 0.5)] = 1                                                   # carbonate karst, humid
K[carb & (AI < 0.5)] = 2                                                    # carbonate karst, dry
evap = LANDN & (arid | semi) & np.isin(GU, (10, 11)) & (SED > 3.0) & ~carb & (ndi.uniform_filter((HC <= 3).astype(np.float32), 5) > 0.5)
K[evap] = 3
lava = LANDN & np.isin(GU, (13, 14)) & ~carb
K[lava] = 4
KUNITS = ['Carbonate karst, humid climate', 'Carbonate karst, dry climate', 'Evaporite karst (gypsum and salt)', 'Volcanic pseudokarst (lava tubes)']
print('karst (Mkm2)', [round(float(area[K == i].sum()/1e6), 2) for i in range(1, 5)])
# main caves: the largest karst areas, a cave at the heart of each
lab, n = ndi.label(K > 0, structure=np.ones((3, 3)))
sizes = ndi.sum(area*(PR/1000 + 0.3), lab, index=np.arange(1, n + 1))
order = np.argsort(-sizes)[:22] + 1
CAVES = []; used = set()
CX = np.array([c['x'] for c in CITY]); CY = np.array([c['y'] for c in CITY])
for li in order:
    m = lab == li; d = ndi.distance_transform_edt(np.pad(m, 1))[1:-1, 1:-1]
    y, x = np.unravel_index(int(np.argmax(d)), d.shape); kind = int(np.bincount(K[m]).argmax())
    a = float(area[m].sum()); rain = float(np.median(PR[m])); rel = float(np.percentile(ndi.maximum_filter(REL, 15)[m], 75))
    if kind == 4:
        L = 3 + 0.002*a**0.8; depth = 30 + 0.05*rel
    else:
        L = float(np.clip(4*(a/1e3)**0.6*(rain/1000)**0.7*rng.uniform(0.6, 1.4), 5, 650)); depth = float(np.clip(0.6*rel*rng.uniform(0.6, 1.2) + 80, 60, 2200))
        if kind == 3: L *= 0.35; depth = min(depth, 220)
    dd = np.hypot(((CX - x + W/2) % W - W/2)*np.cos(np.radians(90 - y/H*180)), CY - y)
    nm = None
    late = np.array([c['nation'] in ('Bovad', 'Halare') for c in CITY]); o_ = np.argsort(dd)     # review F159: a published cave keeps its name
    for k in list(o_[~late[o_]][:6]) + list(o_[late[o_]][:6]):
        base = CITY[k]['name'].split(',')[0]
        if any(w in base.split() for w in ('Sea', 'Ocean', 'Gulf', 'Bay', 'coast', 'port', 'Southern', 'Northern')): continue
        suf = 'Lava Tube' if kind == 4 else ('Abyss' if depth > 1200 else 'Caverns' if L > 150 else 'Cave')
        if base not in used and dd[k]*KM < 600: used.add(base); nm = f"{base} {suf}"; break
    if nm is None: continue
    CAVES.append(dict(name=nm, x=float(x) + 0.5, y=float(y) + 0.5, kind=KUNITS[kind - 1], length=round(L, 1), depth=round(depth), karst_km2=a,
                      nation=NATN[NAT[y, x] - 1] if NAT[y, x] > 0 else ''))
CAVES.sort(key=lambda c: -c['length'])
# ---------- 3. depth to bedrock and thickness of the Quaternary deposits ----------
weather = np.clip((TANN - 5)/20, 0, 1)*np.clip(AI, 0, 1.5)
DB = np.where(SLOPE > 20, 0.6, 1.0)*(1.5 + 35*weather*np.exp(-SLOPE/10))
QT = np.zeros((H, W), np.float32)
QT[S == 1] = 15 + 60*np.clip(SED[S == 1]/5, 0, 1); QT[S == 2] = 40 + 100*np.clip(SED[S == 2]/5, 0, 1)
QT[S == 3] = 20 + 80*np.clip(SED[S == 3]/5, 0, 1); QT[S == 4] = 30 + 150*np.clip(SED[S == 4]/6, 0, 1)
QT[S == 5] = 10 + 40*rng.random(int((S == 5).sum())); QT[S == 6] = 5 + 40*np.clip(DEP[S == 6]/np.percentile(DEP[LANDN], 99), 0, 1)
QT[S == 7] = 10 + 60*np.clip(1 - SLOPE[S == 7]/18, 0, 1); QT[S == 8] = 20 + 50*np.clip(1 - SLOPE[S == 8]/10, 0, 1); QT[S == 9] = 5 + 40*(S == 9)[S == 9]
QT = ndi.gaussian_filter(QT, 0.8)*LANDN
DB = np.where(np.isin(S, (1, 2, 3, 4, 5, 6, 7, 8)), np.maximum(DB, QT), DB); DB[~LANDN] = 0
for kname, A in (('depth to bedrock', DB), ('Quaternary thickness', QT)):
    a = A[LANDN]; print(kname, 'p50 %.1f p90 %.1f p99 %.1f' % tuple(np.percentile(a, [50, 90, 99])))
np.savez_compressed('surficial.npz', units=S, karst=K, depth_bedrock=DB.astype(np.float32), quat=QT.astype(np.float32))
json.dump(dict(units=UNITS, shares=SH, karst_units=KUNITS, karst_km2=[float(area[K == i].sum()) for i in range(1, 5)], caves=CAVES),
          open('surficial.json', 'w'), ensure_ascii=False)
for c in CAVES[:16]: print(c['name'], c['nation'], c['kind'], c['length'], c['depth'])
print(f'done {time.time()-t0:.0f} s')
