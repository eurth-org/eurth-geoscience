# SIM 2026-27 - River basins and discharge of Eurth, modelled on the river-basin maps and the streamflow
# records of the USGS Water Resources Mission Area and the Global Runoff Data Centre (GRDC).
# 1. Drainage: the land elevation of the IGS base map with the rivers of the political map cut into it,
#    drained to the sea by the priority-flood method (Barnes and others, 2014) and D8 flow directions; the
#    inland seas and lakes of arid basins are their sinks (endorheic basins), lakes in humid lands overflow.
# 2. Discharge: the runoff of IOAA Plate 2c accumulated down the network, in cubic metres a second.
# 3. River regime (after Parde, 1933, and Haines and others, 1988): monthly runoff from the monthly
#    precipitation and temperature of the IOAA atlas with a degree-day snowpack and glacier melt; glacial,
#    nival, nivo-pluvial, pluvial (oceanic, tropical, Mediterranean) and intermittent regimes.
# 4. Names: those of the political map; the other rivers take, provisionally, the name of the city at
#    their mouth (or of the nation there).
import numpy as np, json, time, cv2, numba, os
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from basin_hydro import priority_carve, d8, accumulate
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
up2 = lambda A, o=1: cv2.resize(np.nan_to_num(A).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR if o else cv2.INTER_NEAREST)
E = np.load('clim/ioaa_elev.npy').astype(np.float64)
LAND = landm | ice; WAT = ~LAND
riv = np.load('geo_rivers8.npy').reshape(H, 2, W, 2).max(axis=(1, 3)) > 0
RZ = np.load('clim/ioaa_recharge.npz'); RUN = np.where(LAND, np.clip(up2(RZ['run']), 0, None), 0)
# fifth review Y11 (the owner, 24 December 2026): Tavok's values are those of a published issue (tavok_lock.py)
# the runoff before it is routed, so that the rivers carry it and the tables count it
import sys as _sys; _sys.path.insert(0, 'clim'); from tavok_lock import lock_array
RUN = lock_array(RUN, 'basins', 'runoff', 'clim/')
AI = up2(np.load('clim/ioaa_prec.npz')['ai'])
SN = np.load('clim/ioaa_snow.npz'); GLAC = SN['glac'] & LAND
GN = json.load(open('geo_names_2026.json'))['labels']
CITY = json.load(open('cities_2026.json'))['cities']
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
# ---------- 1. sinks ----------
lab, n = ndi.label(WAT)
for y in np.nonzero(WAT[:, 0] & WAT[:, -1])[0]:
    a_, b_ = lab[y, 0], lab[y, -1]
    if a_ != b_: lab[lab == b_] = a_
szw = ndi.sum(area, lab, np.arange(n + 1))
OCEAN = np.isin(lab, np.nonzero(szw > 2.0e6)[0]) & WAT
INLAND = WAT & ~OCEAN
il, ni = ndi.label(INLAND); LAKES = []
SINK = OCEAN.copy()
# fifth review Y5: a lake near its limit opened or closed with small changes of the rain, and with it a large basin
# entered or left the list and the others moved a number: which lakes are closed is a record, as published
LREC = None if (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')) else json.load(open('basins_record_2026.json'))['lakes']
for k in range(1, ni + 1):
    m = il == k; a = float(area[m].sum())
    if a < 3000: continue
    ai = float(np.median(AI[ndi.binary_dilation(m, iterations=6) & LAND])) if (ndi.binary_dilation(m, iterations=6) & LAND).any() else 1
    endo = ai < 0.55 or a > 300000
    ys, xs = np.nonzero(m)
    if LREC:
        near_ = [l for l in LREC if np.hypot(l['x'] - xs.mean(), l['y'] - ys.mean()) < 3 and abs(l['area']/a - 1) < 0.05]
        if len(near_) != 1: raise SystemExit(f'basins_record_2026.json does not know the lake at {xs.mean():.0f}, {ys.mean():.0f} ({a:.0f} km2): the base map has changed; IGS_NEW_RECORD=1 makes a new record')
        endo = near_[0]['endorheic']
    LAKES.append(dict(id=k, area=a, x=float(xs.mean()), y=float(ys.mean()), endorheic=bool(endo)))
    if endo: SINK |= m
lake_open = INLAND & ~SINK
print('inland waters', len(LAKES), 'endorheic', sum(l['endorheic'] for l in LAKES))
# ---------- drainage ----------
Q = RUN/1000*area*1e6/31.557e6                                                       # m3/s generated in each cell
# review O5: a lake stays closed only if it can evaporate what flows in (about 1.5 m a year over the lake, as for the
# Earth's large closed lakes); a lake whose inflow is larger overflows and its basin drains on to the sea
EVAP_M = 1.5
for _pass in range(3):
    E2 = np.where(SINK, -1.0, E) + np.random.default_rng(2727).random((H, W))*0.5
    E2[riv & ~SINK] -= 120.0; E2[lake_open] = np.minimum(E2[lake_open], 1.0)
    F = priority_carve(E2, SINK, 1e-3)
    F[SINK] = -1e4                                                                   # the sinks lie below every river mouth
    REC = d8(F, SINK)
    QA = accumulate(F, REC, Q); AA = accumulate(F, REC, area*~SINK)
    _r = REC.ravel(); _src = (_r >= 0) & ~SINK.ravel()
    _lk = np.zeros(H*W, np.int64); _lk[_src] = il.ravel()[_r[_src]]
    INFLOW = np.bincount(_lk[_src], weights=QA.ravel()[_src], minlength=ni + 1)
    opened = []
    for l in LAKES:
        cap = l['area']*1e6*EVAP_M/31.557e6                                         # m3/s the lake can evaporate
        l['inflow'] = float(INFLOW[l['id']])
        if LREC:
            if l['endorheic'] and l['area'] <= 300000 and l['inflow'] > cap: print('lake', l['id'], 'is closed by the record; its inflow would open it:', round(l['inflow']), 'm3/s of', round(cap))
        elif l['endorheic'] and l['area'] <= 300000 and l['inflow'] > cap:
            l['endorheic'] = False; opened.append(l['id'])
    if not opened: break
    for k in opened: SINK[il == k] = False
    lake_open = INLAND & ~SINK
    print('lakes opened by their inflow:', opened)
@numba.njit
def outlets(order, rec):
    out = -np.ones(rec.size, np.int64)
    for i in order:
        r = rec[i]
        out[i] = i if r < 0 else (out[r] if out[r] >= 0 else r)
    return out
# Tavok's rivers keep their published discharge; a river that mostly drains other lands (as the one along the border)
# keeps the model's along its whole course, so that it does not jump from cell to cell at the border (review D11)
_tv = np.zeros((H, W), bool); _d = np.load('clim/tavok_lock.npz'); _b = _d['box4']; _tv[_b[0]:_b[1], _b[2]:_b[3]] = _d['mask4']
_own = accumulate(F, REC, Q*_tv) > 0.5*QA
QA = lock_array(QA, 'basins', 'qa', 'clim/', inside=_own)
order = np.argsort(F.ravel(), kind='stable')
REC2 = np.where(SINK.ravel()[np.clip(REC, 0, None)] & (REC >= 0), -1, REC)          # a cell draining into a sink is its basin's mouth
OUT = outlets(order, REC2).reshape(H, W); OUT[SINK] = -1
print('drainage', f'{time.time()-t0:.0f} s')
# ---------- basins ----------
mouths, inv = np.unique(OUT[OUT >= 0], return_inverse=True)
barea = np.bincount(inv, weights=(area*~ice)[OUT >= 0])                              # ice sheets calve: no river basin
bq = QA.ravel()[mouths]
BIGI = np.argsort(-barea)[:40]
BASIN = np.zeros((H, W), np.int16)
@numba.njit
def mainstem(start, rec_flat, qa_flat, W, H):
    # walk upstream along the largest tributary
    donors_count = 0
    path = [start]; cur = start
    for _ in range(20000):
        y = cur//W; x = cur % W; best = -1; bq = -1.0
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                if dy == 0 and dx == 0: continue
                yy = y + dy; xx = (x + dx) % W
                if yy < 0 or yy >= H: continue
                j = yy*W + xx
                if rec_flat[j] == cur and qa_flat[j] > bq: bq = qa_flat[j]; best = j
        if best < 0: break
        path.append(best); cur = best
    return path
def sinkname(i):
    y, x = divmod(int(i), W); nb_ = REC.ravel()[i]
    if nb_ >= 0:
        yy, xx = divmod(int(nb_), W)
        if OCEAN[yy, xx]: return 'ocean', None
        for l in LAKES:
            if il[yy, xx] == l['id']: return 'lake', l['id']
    return 'ocean', None
OCN = [g for g in GN if g['kind'] in ('ocean', 'sea')]
def wd(a, b): d = abs(a - b); return min(d, W - d)
def nearest(L, x, y): return min(L, key=lambda g: wd(g['x'], x)**2 + (g['y'] - y)**2)
CANON = []
try:
    src = os.environ.get('EURTH_MAP_LABELS', '')                                     # optional: geo-labels.json of the interactive map
    CANON = [dict(name=g['name'], x=g['x']/2, y=g['y']/2) for g in json.load(open(src)) if g.get('kind') == 'river'] if src and os.path.exists(src) else json.load(open('river_names_2026.json'))['rivers']
except Exception: CANON = []
json.dump(dict(note='River names of the political map (labels of the cartographers), 4000x2000 grid', rivers=CANON), open('river_names_2026.json', 'w'), ensure_ascii=False)
CX = np.array([c['x'] for c in CITY]); CY = np.array([c['y'] for c in CITY])
RIVERS = []; used = set()
for r, k in enumerate(BIGI, 1):
    mi = int(mouths[k]); m = OUT == mi
    BASIN[m & ~ice] = r
    path = np.array(mainstem(mi, REC.ravel(), QA.ravel(), W, H))
    py, px = np.divmod(path, W)
    st = np.hypot(np.minimum(np.abs(np.diff(px)), W - np.abs(np.diff(px)))*CL[py[1:], 0], np.diff(py))*KM
    L_ = float(st.sum())
    my, mx = divmod(mi, W)
    nm = None
    for c_ in CANON:
        if (np.minimum(np.abs(px - c_['x']), W - np.abs(px - c_['x']))**2 + (py - c_['y'])**2).min() < 15**2: nm = c_['name']; prov = False
    if nm is None:
        d = np.hypot(np.minimum(np.abs(CX - mx), W - np.abs(CX - mx)), CY - my); j = int(np.argmin(d))
        if d[j] < 30: nm = CITY[j]['name'] + ' River'
        else:
            nt = NAT[my, mx] or (np.bincount(NAT[m][NAT[m] > 0]).argmax() if (NAT[m] > 0).any() else 0)
            nm = (NATN[nt - 1].replace('-', ' ') + ' River') if nt else nearest([g for g in GN if g['kind'] == 'land' and '▲' not in g['name']], mx, my)['name'].split(' (')[0].replace(' Island Chain', '').replace(' Islands', '').replace(' Mountains', '').replace(' Range', '').replace(' Desert', '').replace(' Mts.', '').replace(' Mts', '') + ' River'
        prov = True
        b_ = nm; q_ = 2
        while nm in used: nm = b_.replace(' River', f' River {["", "", "II", "III", "IV"][min(q_, 4)]}'); q_ += 1
    used.add(nm)
    kind, lid = sinkname(mi)
    sea = nearest(OCN, mx, my)['name'] if kind == 'ocean' else None
    if kind == 'lake':
        lk = [l for l in LAKES if l['id'] == lid][0]; cand = [g for g in GN if 'Lake' in g['name']]
        g_ = nearest(cand, lk['x'], lk['y']) if cand else None
        sea = g_['name'] if g_ and wd(g_['x'], lk['x'])**2 + (g_['y'] - lk['y'])**2 < 60**2 else ('an inland sea' if lk['area'] > 200000 else 'an inland lake')
    nt = {}
    for kk in np.unique(NAT[m]):
        if kk > 0:
            sh = float(area[m & (NAT == kk)].sum()/barea[k])
            if sh > 0.04: nt[NATN[kk - 1]] = sh
    RIVERS.append(dict(n=r, name=nm, provisional=prov, mouth=[float(mx), float(my)], area=float(barea[k]), q=float(bq[k]), length=L_,
                       sea=sea, endorheic=kind == 'lake', lake=lid, nations=sorted(nt, key=lambda q: -nt[q]), path=np.stack([px, py], 1)[::3].tolist()))
print('basins', len(RIVERS), f'{time.time()-t0:.0f} s')
# ---------- 3. regime ----------
PM = np.load('clim/ioaa_prec_mon.npz')['mon'].astype(np.float32); TM = np.load('clim/ioaa_t.npz')['mon'].astype(np.float32)
PM = np.nan_to_num(PM); TM = np.nan_to_num(TM, nan=10)
pack = np.zeros(PM.shape[1:], np.float32); LIQ = np.zeros_like(PM); MELT = np.zeros_like(PM)
glac2 = cv2.resize(GLAC.astype(np.uint8), (PM.shape[2], PM.shape[1]), interpolation=cv2.INTER_AREA) > 0
for rep in range(2):
    for mth in range(12):
        T = TM[mth]; P = PM[mth]
        snow = np.where(T < 0, P, 0); rain = P - snow
        pack += snow; melt = np.minimum(pack, np.clip(T, 0, None)*3.0*30); pack -= melt
        gm = np.where(glac2 & (T > 0), T*3.0*30*0.6, 0)
        LIQ[mth] = rain + melt + gm; MELT[mth] = melt + gm
tot = LIQ.sum(0) + 1e-6; SNOWF = MELT.sum(0)/tot
pk = np.argmax(LIQ, 0); CV = LIQ.std(0)/(LIQ.mean(0) + 1e-6)
runc = cv2.resize(RUN, (PM.shape[2], PM.shape[1]), interpolation=cv2.INTER_AREA)
tann = TM.mean(0); north = (np.arange(PM.shape[1]) < PM.shape[1]/2)[:, None]
summer = np.where(north, np.isin(pk, (5, 6, 7, 8)), np.isin(pk, (11, 0, 1, 2)))
winter = np.where(north, np.isin(pk, (10, 11, 0, 1, 2)), np.isin(pk, (4, 5, 6, 7, 8)))
REG = np.zeros(PM.shape[1:], np.int8)
REG[:] = 4                                                                 # pluvial oceanic
REG[(tann > 18) & (CV > 0.45)] = 5                                         # pluvial tropical
REG[winter & (CV > 0.6) & (tann <= 18)] = 6                                # pluvial Mediterranean (winter rains)
REG[SNOWF > 0.25] = 3                                                      # nivo-pluvial
REG[SNOWF > 0.5] = 2                                                       # nival
REG[glac2 | (ndi.uniform_filter(glac2.astype(np.float32), 5) > 0.3)] = 1   # glacial
REG[runc < 15] = 7                                                         # intermittent
REGN = ['Glacial', 'Nival (snowmelt)', 'Nivo-pluvial', 'Pluvial oceanic', 'Pluvial tropical', 'Pluvial Mediterranean', 'Intermittent']
REGF = cv2.resize(REG, (W, H), interpolation=cv2.INTER_NEAREST); REGF[~LAND] = 0; REGF[ice] = 0       # ice sheets calve, they feed no rivers
REGF = lock_array(REGF, 'basins', 'regime', 'clim/')
# basin regime from the basin's own hydrograph
LIQF = np.stack([cv2.resize(LIQ[m_]*(runc/np.maximum(tot, 1)), (W, H), interpolation=cv2.INTER_NEAREST) for m_ in range(12)])
MELF = np.stack([cv2.resize(MELT[m_]*(runc/np.maximum(tot, 1)), (W, H), interpolation=cv2.INTER_NEAREST) for m_ in range(12)])
GLF = GLAC
TANF = cv2.resize(tann, (W, H), interpolation=cv2.INTER_LINEAR)
for rv in RIVERS:
    m = BASIN == rv['n']; w = area[m]
    hyd = (LIQF[:, m]*w).sum(1); mel = (MELF[:, m]*w).sum(1); s = mel.sum()/(hyd.sum() + 1e-9)
    hy = hyd/hyd.sum() if hyd.sum() > 0 else hyd
    gs = float((GLF[m]*w).sum()/w.sum()); my = rv['mouth'][1]
    cv = float(hy.std()/(hy.mean() + 1e-9)); p = int(np.argmax(hy))
    if rv['q'] < 200 and float((RUN[m]*w).sum()/w.sum()) < 10: reg = 'Intermittent'
    elif gs > 0.03: reg = 'Glacial'
    elif s > 0.5: reg = 'Nival (snowmelt)'
    elif s > 0.25: reg = 'Nivo-pluvial'
    elif float((TANF[m]*w).sum()/w.sum()) > 18 and cv > 0.45: reg = 'Pluvial tropical'
    elif any(hy[q_] == hy.max() for q_ in ((10, 11, 0, 1, 2) if my < H/2 else (4, 5, 6, 7, 8))) and cv > 0.6: reg = 'Pluvial Mediterranean'
    else: reg = 'Pluvial oceanic'
    rv.update(regime=reg, hydrograph=[float(v) for v in hy], snow=float(s), glacier=gs, peak=p)
# ---------- ocean drainage ----------
OD = np.zeros((H, W), np.int8)
OCEANS = [g for g in GN if g['kind'] == 'ocean']
seeds = np.zeros((H, W), np.int16); onames = sorted(set(g['name'] for g in OCEANS))
for g in OCEANS: cv2.circle(seeds, (int(g['x']), int(g['y'])), 3, onames.index(g['name']) + 1, -1)
_, (iy, ix) = ndi.distance_transform_edt(seeds == 0, return_indices=True); OID = seeds[iy, ix]
mo = OUT.ravel(); val = np.zeros(H*W, np.int8)
ok = mo >= 0
rec_m = REC.ravel()[np.clip(mo, 0, None)]
endo = ok & ((rec_m < 0) | ~OCEAN.ravel()[np.clip(rec_m, 0, None)])
ocid = OID.ravel()[np.clip(rec_m, 0, None)]
val[ok] = ocid[ok]; val[endo] = len(onames) + 1
OD = val.reshape(H, W); OD[~LAND] = 0; OD[ice] = 0
ODN = onames + ['Endorheic (inland drainage)']
ODS = []
for k, nm in enumerate(ODN, 1):
    m = OD == k
    ODS.append(dict(name=nm, area=float(area[m].sum()), q=float((Q*m).sum()), km3=float((Q*m).sum()*31.557e6/1e9)))
TOT = dict(q=float(Q[LAND].sum()), km3=float(Q[LAND].sum()*31.557e6/1e9), land=float(area[LAND].sum()), regimes=REGN,
           reg_km2=[float(area[REGF == k].sum()) for k in range(1, 8)])
print('total discharge km3/a', round(TOT['km3']))
for o in ODS: print(o['name'], round(o['area']/1e6, 1), round(o['km3']))
np.savez_compressed('basins.npz', basin=BASIN, qa=np.round(np.clip(QA, 0, 3e5)).astype(np.int32), regime=REGF, drain=OD, runoff=np.round(RUN).astype(np.int16), sink=SINK)
if LREC is None: json.dump(dict(note='Closed and open lakes of the river basins, kept from run to run (fifth review Y5)', lakes=[dict(x=round(l['x'], 2), y=round(l['y'], 2), area=round(l['area']), endorheic=l['endorheic']) for l in LAKES]), open('basins_record_2026.json', 'w'), indent=0)
json.dump(dict(rivers=RIVERS, lakes=LAKES, ocean_drainage=ODS, total=TOT), open('basins.json', 'w'), ensure_ascii=False)
for rv in sorted(RIVERS, key=lambda r: -r['q'])[:15]: print(rv['n'], rv['name'], round(rv['area']/1e6, 2), round(rv['q']), round(rv['length']), rv['regime'], rv['sea'], rv['nations'][:2])
print(f'done {time.time()-t0:.0f} s')
