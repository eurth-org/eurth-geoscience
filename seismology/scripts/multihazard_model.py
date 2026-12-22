# SIM 2026-31 - Multi-hazard map of Eurth, after the Natural Disaster Hotspots of Dilley and others (2005),
# the Global Assessment Report of UNDRR and the multi-hazard indices of the INFORM Risk Index.
# Each hazard of the IGS and IOAA maps is scored 0-10 on fixed thresholds of its physical intensity:
#   earthquakes  - peak ground acceleration with 10 % chance in 50 years, with the site (SIM 2026-17a, -17b)
#   volcanoes    - ashfall and the reach of the eruptions of the dangerous volcanoes (SIM 2026-18)
#   tsunamis     - maximum-credible tsunami run-up on the low coasts (SIM 2026-7)
#   cyclones     - 100-year wind of the tropical cyclones (IOAA Plate 10b)
#   floods       - the 100- and 500-year river and coastal flood zones (SIM 2026-29)
#   landslides   - landslide susceptibility and earthquake-triggered landslides (SIM 2026-19)
# The multi-hazard index is half the highest score and half the mean of the three highest, 0-10; with the
# number of hazards that reach "high" (6 or more), the main hazard, and the people exposed (SIM 2026-30).
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
LAND = landm | ice; LANDN = landm & ~ice
rs = lambda A, o=1: cv2.resize(np.nan_to_num(np.asarray(A, np.float32)), (W, H), interpolation=cv2.INTER_LINEAR if o else cv2.INTER_NEAREST)
step = lambda v, b, s: np.select([v >= x for x in b[::-1]], s[::-1], 0).astype(np.float32)
E = np.load('clim/ioaa_elev.npy').astype(np.float32)
# earthquakes
PGA = rs(np.load('shaking.npz')['pga475'])*np.load('site.npz')['fpga']
S_EQ = step(PGA, [0.02, 0.05, 0.1, 0.2, 0.3, 0.45], [1, 3, 5, 7, 8.5, 10])
# volcanoes
VJ = json.load(open('volchaz.json'))['volcanoes']; VZ = np.load('volchaz.npz')
ash = rs(VZ['ash']); prox = np.zeros((H, W), np.float32)
lvl = {'Very high': 10, 'High': 8, 'Moderate': 6, 'Low': 4, 'Very low': 2}
yy, xx = np.mgrid[0:H, 0:W]
for v in VJ:
    sc = lvl.get(v['level'], 2); x0, y0 = int(v['x']) % W, int(np.clip(v['y'], 0, H - 1))
    r = int(5*(25 + 6*sc)/KM) + 1; rx = int(r/max(float(CL[y0, 0]), 0.1)) + 1       # review N3: a window wide enough for the
    ys, xs = slice(max(y0 - r, 0), min(y0 + r + 1, H)), np.arange(x0 - rx, x0 + rx + 1) % W   # fall-off (a disc, not a square)
    d = np.hypot((yy[ys, :][:, xs] - y0)*1.0, (np.arange(-rx, rx + 1)[None, :]*CL[ys]))*KM
    prox[ys, xs] = np.maximum(prox[ys, xs], sc*np.exp(-d/(25 + 6*sc)))
S_VO = np.maximum(prox, step(ash, [0.002, 0.005, 0.01, 0.02, 0.04], [2, 4, 6, 8, 10]))
# tsunamis
RU = rs(np.load('tsu_runup.npy')); sea = ~LAND
dC = ndi.distance_transform_edt(~sea)*KM
_, (iy, ix) = ndi.distance_transform_edt(RU <= 0, return_indices=True); RUN = RU[iy, ix]
inund = LANDN & (dC < 25) & (E < RUN*1.2)
S_TS = np.where(inund | (LANDN & (dC < 12)), step(RUN, [0.5, 1, 2, 4, 8], [2, 4, 6, 8, 10]), 0)
# cyclones
V100 = rs(np.load('clim/ioaa_cyclone_risk.npz')['v100'])
S_CY = step(V100, [33, 38, 43, 50, 58, 65], [2, 4, 5, 7, 8.5, 10])*LANDN
# floods
FZ = np.load('flood.npz')['zone']
S_FL = np.select([np.isin(FZ, (1, 3)), np.isin(FZ, (2, 4))], [8, 5], 0).astype(np.float32)
S_FL = np.maximum(S_FL, ndi.grey_dilation(S_FL, size=3)*0.5)
# landslides
GR = np.load('ground.npz')
S_LS = np.maximum(step(GR['sus_class'].astype(np.float32), [1, 2, 3, 4], [2, 4, 7, 10]), step(GR['eq_landslide'], [0.01, 0.03, 0.06, 0.1], [3, 5, 7, 9]))
HZ = np.stack([S_EQ, S_VO, S_TS, S_CY, S_FL, S_LS])*LANDN
HN = ['Earthquake', 'Volcano', 'Tsunami', 'Tropical cyclone', 'Flood', 'Landslide']
srt = np.sort(HZ, 0)[::-1]
MHI = (0.5*srt[0] + 0.5*srt[:3].mean(0))*LANDN
NHI = (HZ >= 6).sum(0).astype(np.int8)*LANDN
DOM = np.where(srt[0] >= 3, np.argmax(HZ, 0) + 1, 0).astype(np.int8)*LANDN
MB = [0, 1, 2.5, 4, 6, 10.01]; MCLN = ['Very low', 'Low', 'Moderate', 'High', 'Very high']
MCL = np.where(LANDN, np.digitize(MHI, MB[1:-1]), -1).astype(np.int8)
print('MHI classes Mkm2', [round(float(area[MCL == k].sum()/1e6), 1) for k in range(5)], 'hazards >=6 at least 2:', round(float(area[NHI >= 2].sum()/1e6), 2))
for k, nm in enumerate(HN): print(nm, 'high Mkm2', round(float(area[HZ[k] >= 6].sum()/1e6), 2))
# ---------- exposure ----------
LCZ = np.load('landcover.npz'); DENS = LCZ['density'].astype(np.float32)
PEOP = DENS*area
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
CITY = json.load(open('cities_2026.json'))['cities']
CJ = []
for c in CITY:
    x, y = int(c['x']) % W, int(np.clip(c['y'], 0, H - 1))
    if not LANDN[y, x]:
        w = LANDN[max(y - 2, 0):y + 3, max(x - 2, 0):x + 3]
        if not w.any(): continue
        dy, dx = np.argwhere(w)[0]; y, x = max(y - 2, 0) + dy, max(x - 2, 0) + dx
    hz = HZ[:, y, x]
    CJ.append(dict(name=c['name'], nation=c['nation'], capital=bool(c.get('capital')), mhi=float(MHI[y, x]), scores=[float(v) for v in hz],
                   high=[HN[k] for k in np.argsort(-hz) if hz[k] >= 6]))
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    a = float(area[m].sum()); pe = float(PEOP[m].sum())
    hi = m & (MCL >= 3)
    mh = [float((area[m]*(HZ[k][m] >= 6)).sum()/a) for k in range(6)]
    NT.append(dict(name=nm, mhi=float((MHI[m]*area[m]).sum()/a), high=float(area[hi].sum()/a), people=pe, people_high=float(PEOP[hi].sum()),
                   main=[HN[k] for k in np.argsort(mh)[::-1] if mh[k] > 0.02][:3]))
TOT = dict(mcl_km2=[float(area[MCL == k].sum()) for k in range(5)], hz_high=[float(area[HZ[k] >= 6].sum()) for k in range(6)], land=float(area[LANDN].sum()),
           people=float(PEOP.sum()), people_by_class=[float(PEOP[MCL == k].sum()) for k in range(5)])
np.savez_compressed('multihazard.npz', mhi=np.round(MHI*10).astype(np.int16), nhigh=NHI, dominant=DOM, scores=np.round(HZ*10).astype(np.int16))
json.dump(dict(hazards=HN, classes=MCLN, bounds=MB, cities=CJ, nations=NT, total=TOT), open('multihazard.json', 'w'), ensure_ascii=False)
for c in sorted(CJ, key=lambda c: -c['mhi'])[:12]: print(c['name'], c['nation'], round(c['mhi'], 1), c['high'])
for n in sorted(NT, key=lambda n: -n['people_high'])[:10]: print(n['name'], round(n['mhi'], 1), round(100*n['high']), round(n['people_high']/1e6, 1), n['main'])
print('people in high/very high', round((TOT['people_by_class'][3] + TOT['people_by_class'][4])/1e6), 'M of', round(TOT['people']/1e6), f'{time.time()-t0:.0f} s')
