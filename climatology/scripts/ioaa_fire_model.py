"""IOAA Climate Atlas of Eurth, Plate 20: wildfires.

1. Fire weather: the Canadian Forest Fire Weather Index System (Van Wagner, 1987), used by the EFFIS and the US Forest
   Service's partners, run day by day (C core ioaa_fwi_core.c) over five years of stochastic daily weather made from
   the monthly normals: temperature of Plate 1 with a day-to-day spread of 3 C (persistence 0.7) and a diurnal range
   from 7 C (wet) to 16 C (dry); noon humidity from the dew point; noon wind from the winds of Plate 3b (Weibull,
   shape 2); wet days and amounts from the rains of Plate 2b (two-state Markov chain). The codes start again after
   frozen days. Danger classes of the EFFIS: very high 21.3-38, extreme 38 or more.
2. Burned area: monthly fraction burned = c x fuel x DSR^0.7, with the daily severity rating DSR = 0.0272 FWI^1.77 and the
   fuel of the biome (Plate 6; relative burn rates after GFED4s, Giglio and others, 2013), limited where little grows
   (1 - exp(-P/700 mm)); at most half a cell in a year. Total scaled to the Earth's about 4.5 million km2 a year by the
   fire-weighted area of the biomes against the Earth's biome areas (Olson and others, 2001).
3. Fire regions: the ecoregions of Plate 6, with their fire season (the months at 30 % or more of the peak month's
   burning, around the peak).
4. Fire regime: grass and savanna fires, shrubland fires, surface fires in forests, crown fires in conifer and boreal
   forests, rare fires (wet forests, tundra). Return interval: one over the fraction burned in a year.
"""
import numpy as np, json, cv2, ctypes, os, subprocess
from concurrent.futures import ThreadPoolExecutor
from scipy import ndimage as ndi
from ioaa_ingredients import month, H, W, lat, LAT, area, LAND, SEA, ELV, sm, TM, PM
HERE = os.path.dirname(os.path.realpath(__file__)); SO = '/tmp/ioaa_fwi_core.so'
subprocess.run(['gcc', '-O3', '-shared', '-fPIC', os.path.join(HERE, 'ioaa_fwi_core.c'), '-o', SO, '-lm'], check=True)
lib = ctypes.CDLL(SO); fp = np.ctypeslib.ndpointer(np.float32, flags='C_CONTIGUOUS')
lib.run.argtypes = [ctypes.c_int, fp, fp, fp, fp, fp, ctypes.c_int, ctypes.c_uint, np.ctypeslib.ndpointer(np.uint32, flags='C_CONTIGUOUS'), fp, fp, fp, fp]
MON = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
WSPD = np.load('ioaa_wind.npz'); SJ, SU = WSPD['sj'], WSPD['su']
SPD = np.stack([0.5*(SJ + SU) + 0.5*(SJ - SU)*np.cos(2*np.pi*m/12) for m in range(12)])
TD = np.stack([month(m)['Td'] for m in range(12)])
BIO = cv2.resize(np.load('ioaa_biome.npz')['bio'], (W, H), interpolation=cv2.INTER_NEAREST)
PANN = np.load('ioaa_prec.npz')['ann']
cells = np.nonzero(LAND & (BIO != 15))
n = len(cells[0]); print('cells', n)
g = lambda A: np.ascontiguousarray(np.nan_to_num(A[:, cells[0], cells[1]].T.astype(np.float32)))
T_, Td_, P_, U_ = g(TM), g(np.minimum(TD, TM)), g(PM), g(SPD)
la = np.ascontiguousarray(LAT[cells].astype(np.float32))
CS = np.ascontiguousarray((cells[0]*W + cells[1]).astype(np.uint32))      # third review W8: a seed per cell, by its place
fwi = np.zeros((n, 12), np.float32); dsr = np.zeros_like(fwi); d21 = np.zeros(n, np.float32); d38 = np.zeros(n, np.float32)
YEARS = 5; parts = np.array_split(np.arange(n), 2)
def job(k):
    ix = parts[k]; s0, s1 = ix[0], ix[-1] + 1
    o = [np.zeros((s1 - s0, 12), np.float32), np.zeros((s1 - s0, 12), np.float32), np.zeros(s1 - s0, np.float32), np.zeros(s1 - s0, np.float32)]
    lib.run(s1 - s0, T_[s0:s1].copy(), Td_[s0:s1].copy(), P_[s0:s1].copy(), U_[s0:s1].copy(), la[s0:s1].copy(), YEARS, 1234, CS[s0:s1].copy(), *o)
    return s0, s1, o
with ThreadPoolExecutor(2) as ex:
    for s0, s1, o in ex.map(job, range(2)):
        fwi[s0:s1], dsr[s0:s1], d21[s0:s1], d38[s0:s1] = o
def grid(v, nm=None):
    o = np.zeros((H, W) if v.ndim == 1 else (v.shape[1], H, W), np.float32)
    if v.ndim == 1: o[cells] = v
    else: o[:, cells[0], cells[1]] = v.T
    return o
FWIm = grid(fwi); DSRm = grid(dsr); D21 = sm(grid(d21), 0.7)*LAND; D38 = sm(grid(d38), 0.7)*LAND
FWIMAX = FWIm.max(0)
# ---------- burned area ----------
BF = {1: 0.12, 2: 1.0, 3: 0.5, 4: 0.25, 5: 0.6, 6: 0.55, 7: 2.5, 8: 1.0, 9: 1.0, 10: 0.5, 11: 0.1, 12: 0.8, 13: 0.05, 14: 0.02, 15: 0.0}
bf = np.zeros((H, W), np.float32)
for k, v in BF.items(): bf[BIO == k] = v
bf = sm(bf, 1.0)*LAND
fuel = bf*(1 - np.exp(-np.nan_to_num(PANN)/700))
BAm = fuel[None]*np.maximum(DSRm, 0)**0.7
EARTH = {1: 19.9, 2: 3.0, 3: 0.7, 4: 12.8, 5: 4.1, 6: 15.1, 7: 20.3, 8: 10.1, 9: 1.1, 10: 5.2, 11: 11.6, 12: 3.2, 13: 27.9, 14: 0.35}
wE = sum(BF[k]*v for k, v in EARTH.items())*1e6
wU = float(sum(BF[k]*area[LAND & (BIO == k)].sum() for k in BF))
TARGET = 4.5e6*wU/wE
for it in range(6):
    BA = np.minimum(BAm.sum(0), 0.5)
    tot = float((BA*area).sum())
    BAm *= TARGET/tot
BAm = np.minimum(BAm, 0.5*BAm/np.maximum(BAm.sum(0), 1e-12))
BA = BAm.sum(0)*LAND; tot = float((BA*area).sum())
print('target M km2', round(TARGET/1e6, 2), 'got', round(tot/1e6, 2))
PEAKF = np.argmax(np.stack([sm(x, 2.0) for x in BAm]), 0).astype(np.int8)
SEASON = (BAm >= 0.15*BAm.max(0, keepdims=True)) & (BA[None] > 1e-3)   # months of the fire season
RET = np.where(BA > 1e-5, 1/np.maximum(BA, 1e-9), np.inf)
# regime
REG = np.zeros((H, W), np.int8)
fire = BA > 2e-4
# review L3: tundra burns as grass; deserts only where fuel allows
grassb = np.isin(BIO, [7, 8, 9, 10, 11]) | (BIO == 13) & (BA > 2e-3); shrub = BIO == 12; surf = np.isin(BIO, [1, 2, 3, 4, 14]); crown = np.isin(BIO, [5, 6])
REG[fire & grassb] = 1; REG[fire & shrub] = 2; REG[fire & surf] = 3; REG[fire & crown] = 4
REG[LAND & (BIO != 15) & ~fire] = 5
REG[fire & surf & (BIO == 1) & (BA < 2e-3)] = 5
REG[LAND & (BIO != 15) & (REG == 0)] = 5                                     # second check S2: a desert that burns a little has rare fires
RN = ['', 'Savanna and grassland fires', 'Shrubland fires', 'Surface fires in forests', 'Crown fires in conifer and boreal forests', 'Rare fires']
# fourth review X11, review D30 (AGENTS.md rule 1): Tavok's fire fields as published, before the statistics are taken
from tavok_lock import lock_array, lock_file
_l = lambda a, k: lock_array(a, 'fire', k)
D21, D38, FWIm, FWIMAX = _l(D21, 'd21'), _l(D38, 'd38'), _l(FWIm, 'fwim'), _l(FWIMAX, 'fwimax')
BA, PEAKF, REG = _l(BA, 'ba'), _l(PEAKF, 'peak'), _l(REG, 'reg'); tot = float((BA*area).sum())
# ---------- fire regions ----------
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
FEAT = json.load(open('map_features_2026.json')); subs = [(q['x']/4, q['y']/4, q['name']) for q in FEAT['sub-continents']]
ECO = cv2.resize(np.load('ioaa_biome.npz')['eco'], (W, H), interpolation=cv2.INTER_NEAREST)
ECOS = {e['id']: e for e in json.load(open('ioaa_biome.json'))['ecoregions']}
regs = []; FR = np.zeros((H, W), np.int16)
def season(ms):
    pk = int(np.argmax(ms)); on = ms >= 0.3*ms.max()
    if on.all(): return pk, None, None
    a = b = pk
    while on[(a - 1) % 12]: a -= 1
    while on[(b + 1) % 12]: b += 1
    return pk, MON[a % 12], MON[b % 12]
for i, e in ECOS.items():
    mm = LAND & (ECO == i); A = float(area[mm].sum())
    if A < 50e3: continue
    burn = float((BA*area)[mm].sum())
    if burn < 2e3: continue
    natc = np.bincount(NAT[mm].ravel(), minlength=len(NATN) + 1); natc[0] = 0
    nats = [NATN[j - 1] for j in np.argsort(natc)[::-1][:3] if natc[j] > 0.1*mm.sum()]
    rc = np.bincount(REG[mm].ravel(), minlength=6)[1:5]; rk = int(np.argmax(rc)) + 1
    ms = BAm[:, mm] @ area[mm]
    pk, a_, b_ = season(ms)
    regs.append(dict(name=e['name'], nations=nats, regime=RN[rk], area_km2=A, burned_km2=burn, pct=100*burn/A, ret=A/max(burn, 1),
                     peak=MON[pk], start=a_, end=b_, fwi=float(FWIMAX[mm].mean()), d21=float((D21*area)[mm].sum()/A), x=e['x']/4, y=e['y']/4, id=i))
regs.sort(key=lambda d: -d['burned_km2'])
for j, d in enumerate(regs, 1): FR[LAND & (ECO == d['id'])] = j; d['eco'] = d['id']; d['id'] = j
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    nat.append(dict(name=nm, burned_km2=float((BA*area)[mm].sum()), pct=100*float((BA*area)[mm].sum())/A, d21=float((D21*area)[mm].sum()/A)))
PL = json.load(open('../map_places_2026.json'))['places']
places = []
for p in PL:
    x, y = int(p['x']/2), int(p['y']/2)
    if not (0 <= x < W and 0 <= y < H) or not LAND[y, x]: continue
    nn = int(NAT[y, x])
    places.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', ba=float(BA[max(y-3,0):y+4, max(x-3,0):x+4].mean()), d21=float(D21[y, x]), d38=float(D38[y, x]), fwimax=float(FWIMAX[y, x]), peak=MON[int(PEAKF[y, x])]))
landA = float(area[LAND].sum())
st = dict(burned_Mkm2=tot/1e6, earth_Mkm2=4.5, burned_pct=100*tot/landA, regime_km2={RN[k]: float(area[REG == k].sum()) for k in range(1, 6)},
          d21_land=float((D21*area)[LAND].sum()/landA), d21_max=float(D21.max()),
          regions=regs, nations=sorted(nat, key=lambda d: -d['burned_km2'])[:12], places=sorted(places, key=lambda d: -d['ba'])[:12],
          savanna_share=100*float((BA*area)[LAND & (BIO == 7)].sum())/tot)
json.dump(dict(stats=st), open('ioaa_fire.json', 'w'), indent=1, ensure_ascii=False)
np.savez_compressed('ioaa_fire.npz', d21=D21.astype(np.float32), d38=D38.astype(np.float32), fwim=FWIm.astype(np.float16), fwimax=FWIMAX.astype(np.float32),
                    ba=BA.astype(np.float32), peak=PEAKF, reg=REG, fr=FR, season=np.packbits(SEASON, axis=0))
print('regions', len(regs), [(d['name'], d['nations'][:1], round(d['burned_km2']/1e3), round(d['ret'], 1), d['start'], d['end'], d['regime'][:6]) for d in regs[:16]])
print('nations', [(d['name'], round(d['burned_km2']/1e3)) for d in st['nations'][:8]])
print('places', [(p['name'], p['nation'], round(100*p['ba'], 1), round(p['d21']), p['peak']) for p in st['places'][:12]])
print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in st.items() if not isinstance(v, list)})

# the season's packed bits and the region numbers
lock_file('ioaa_fire.npz', 'fire', done=('d21', 'd38', 'fwim', 'fwimax', 'ba', 'peak', 'reg'))
