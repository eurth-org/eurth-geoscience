"""IOAA Climate Atlas of Eurth, Plate 19: dust and sandstorms.

1. Erodible surface (Ginoux and others, 2001; Prospero and others, 2002): bare ground falls with the aridity index of
   Plate 7a (none above 0.35); the surface depends on the IGS geology: aeolian sand seas (Qe) and alluvial basins (Qa)
   emit most, stony and rocky deserts little; topographic lows within 10 degrees ((zmax - z)/(zmax - zmin))^5 collect
   the fine alluvium of old lakes and playas (the Bodele and the Tarim on the Earth). No emission from ice, lakes, snow
   cover or frozen ground (monthly mean below -2 C).
2. Threshold of wind erosion (Gillette, 1980; Fecan and others, 1999): 6.5 m/s at 10 m on dry ground, up to 11 m/s on
   wet ground (the month's rain of Plate 2b, with evaporation of Plate 7a).
3. Winds: monthly surface winds of Plate 3b, with a Weibull distribution of shape 2 (hourly winds) and 1.6 for the
   daily maximum. Emission F = C S u^2 (u - ut) integrated over the distribution (Marticorena and Bergametti, 1995).
   Convective outflows (haboobs, Plate 9b storms over dry ground with a high cloud base) add gust days.
4. Calibration: the Earth emits about 1,700 Tg a year of dust smaller than 10 um (Kok and others, 2021, PM10 part);
   Eurth's total scales with its arid and hyper-arid land against the Earth's.
5. A sandstorm day (WMO: visibility below 1 km in raised dust) is a day whose maximum wind passes ut + 3 m/s over
   erodible ground, counted within 60 km of a point. Dust-haze days: days with dust optical depth above 0.5, from a
   lognormal day-to-day spread (sigma 0.9) of the monthly transport.
6. Transport: two size bins (coarse, 60 % of the mass, settling life 2 days; fine, 10 days), semi-Lagrangian
   advection by the wind of the dust layer (2-4 km: the surface wind plus part of the upper flow of Plate 3c away from
   the deep tropics), diffusion, wet removal by the month's rain (a fifteenth of the rain in mm a day, per day); three years of spin-up. Dust optical depth with
   mass extinction 0.9 m2/g (fine) and 0.3 m2/g (coarse). Deposition to the oceans feeds the plankton with iron.
"""
import numpy as np, json, cv2, math
from scipy import ndimage as ndi
from scipy.special import gamma as G
from ioaa_ingredients import month, H, W, lat, lon, LAT, area, LAND, SEA, ELV, sm, kmy, kmx, USF, VSF, UUP, VUP, TM, PM
AR = np.load('ioaa_arid.npz'); AI = np.nan_to_num(AR['ai'], nan=9.0); ARC = AR['arc']
ELV = np.nan_to_num(ELV)
GU = cv2.resize(np.load('../geounits.npy').astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST)
GN = [g[0] for g in json.load(open('../geounits.json'))]
gid = lambda c: GN.index(c) + 1                                  # review L1: geounits.npy numbers the units from 1
QE = GU == gid('Qe'); QA = GU == gid('Qa'); ICE = (GU == gid('ICE')) | (GU == gid('LK'))
WSPD = np.load('ioaa_wind.npz'); SJ, SU = WSPD['sj'], WSPD['su']
SPD = [0.5*(SJ + SU) + 0.5*(SJ - SU)*np.cos(2*np.pi*m/12) for m in range(12)]
MON = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
# ---------- 1. erodible surface ----------
bare = np.clip(1 - AI/0.35, 0, 1)**1.6*LAND*(~ICE)
# Ginoux topographic source within ~10 degrees (block min/max at quarter resolution)
Eq = cv2.resize(np.where(LAND, ELV, np.nan).astype(np.float32), (W//4, H//4), interpolation=cv2.INTER_AREA)
Eq = np.where(np.isnan(Eq), 0, Eq)
k = 14
zmax = ndi.maximum_filter(Eq, size=k, mode='wrap'); zmin = ndi.minimum_filter(np.where(Eq <= 0, 1e4, Eq), size=k, mode='wrap')
gin = np.clip((zmax - Eq)/np.maximum(zmax - zmin, 50), 0, 1)**5
GIN = cv2.resize(gin, (W, H), interpolation=cv2.INTER_LINEAR)
surf = np.where(QE, 0.75, np.where(QA, 0.85, 0.22))
surf = np.maximum(surf, 0.22 + 0.78*GIN*(QA | ~QE))
S = np.nan_to_num(sm(bare*surf, 0.8))*LAND
# source type for panel C: 1 sand sea, 2 basin and playa, 3 stony desert, 4 semi-arid soils
STYPE = np.zeros((H, W), np.int8)
act = S > 0.02
STYPE[act & (AI >= 0.12)] = 4
STYPE[act & (AI < 0.12)] = 3
STYPE[act & (AI < 0.2) & ((QA & (GIN > 0.25)) | (GIN > 0.55))] = 2
STYPE[act & QE & (AI < 0.2)] = 1
# ---------- 2-3. emission and storm days ----------
ug = np.linspace(0, 40, 161)[:, None, None].astype(np.float32); du = ug[1, 0, 0] - ug[0, 0, 0]
def weib_pdf(c, kk):
    x = ug/c
    return (kk/c)*x**(kk - 1)*np.exp(-x**kk)
EM = np.zeros((12, H, W), np.float32); SD = np.zeros_like(EM); HB = np.zeros_like(EM); UT = np.zeros_like(EM)
for m in range(12):
    g = month(m)
    T = TM[m]; P = PM[m]
    pet = np.clip(25*np.maximum(T, 0)**0.9 + 5, 5, None)           # rough monthly evaporation demand, mm
    wet = np.clip(P/pet, 0, 2)
    ut = 6.5 + 4.5*np.clip(wet/1.0, 0, 1)
    frozen = (T < -2) | (ELV > 5200)
    Sm = S*(~frozen)
    U = np.maximum(SPD[m], 0.5)
    rows = range(0, H, 100)
    for r0 in rows:
        sl = slice(r0, r0 + 100)
        c = (U[sl]/G(1 + 1/2.0))[None]; f = weib_pdf(c, 2.0)
        uts = ut[sl][None]
        EM[m, sl] = (np.where(ug > uts, ug**2*(ug - uts), 0)*f).sum(0)*du
        cmx = 1.55*U[sl]/G(1 + 1/1.6)
        SD[m, sl] = np.exp(-((ut[sl] + 3.0)/cmx)**1.6)                 # probability that the day's peak wind lifts a storm
    EM[m] = np.nan_to_num(EM[m])*Sm
    hab = g['storms']*np.clip((g['LCL'] - 1200)/1500, 0, 1)*np.clip(1 - wet, 0, 1)
    HB[m] = np.nan_to_num(hab)*Sm
    SD[m] = np.nan_to_num(SD[m])*np.clip(Sm/0.35, 0, 1)
    UT[m] = ut
HB *= 1.0/max(float(np.percentile(HB.sum(0)[LAND], 99.9)), 1e-9)       # normalised: about 12 haboob days at the peak
SDAYS_m = 30.4*np.clip(SD + 0.4*HB*12/30.4, 0, 1)               # review L2: 12 haboob days a year at the peak
# storm days counted within 60 km: a gentle smoothing
SDAYS_m = np.stack([sm(x, 1.2) for x in SDAYS_m])*LAND
SDAYS_m *= 95/float(np.percentile(SDAYS_m.sum(0)[LAND], 99.97))       # calibration: the worst places about 90-100 days a year (Bodele, Sistan)
SDAYS = SDAYS_m.sum(0); SPEAK = np.argmax(SDAYS_m, 0).astype(np.int8)
# emission calibration
landA = float(area[LAND].sum())
arid_E = float(area[LAND & (ARC >= 0) & (ARC <= 1)].sum())
arid_Earth = (6.6 + 10.6)/100*149e6
TOTAL = 1700*arid_E/arid_Earth                                         # Tg a year
EM *= TOTAL*1e12/float((EM.sum(0)*area*1e6).sum())                     # g/m2 per month
EMA = EM.sum(0)
print('total emission Tg/yr', round(TOTAL), 'arid area M km2', round(arid_E/1e6, 2))
# ---------- 6. transport ----------
h, w = H//4, W//4
latq = cv2.resize(LAT.astype(np.float32), (w, h), interpolation=cv2.INTER_AREA)
coslat = np.clip(np.cos(np.radians(latq)), 0.08, 1)
areaq = cv2.resize(area.astype(np.float32), (w, h), interpolation=cv2.INTER_AREA)*16
q = lambda A: cv2.resize(A.astype(np.float32), (w, h), interpolation=cv2.INTER_AREA)
R = 6.371e6; dt = 3*3600.0; dx = 2*np.pi*R/w; dy = np.pi*R/h
gy, gx = np.mgrid[0:h, 0:w].astype(np.float32)
wgt = 0.3*np.clip((np.abs(latq) - 12)/18, 0, 1)
TAU = dict(c=2.0*86400, f=10*86400); FR = dict(c=0.6, f=0.4); MEE = dict(c=0.3, f=0.9)
B = {k: np.zeros((h, w), np.float32) for k in TAU}
BUR = np.zeros((12, 2, h, w), np.float32); DEP = np.zeros((12, h, w), np.float32)
UD = []; VD = []
for m in range(12):
    us, vs, uu, vu = [np.nan_to_num(q(a_)) for a_ in (USF[m], VSF[m], UUP[m], VUP[m])]
    UD.append(1.1*us + wgt*(uu - us)); VD.append(1.1*vs + wgt*(vu - vs))
nsteps = int(30.4*86400/dt)
for yr in range(4):
    for m in range(12):
        u, v = UD[m], VD[m]
        mx = (gx - u*dt/(dx*coslat)).astype(np.float32); my = (gy + v*dt/dy).astype(np.float32)   # row 0 is the north
        src = q(EM[m])/(30.4*86400)                                   # g/m2/s
        Pd = np.nan_to_num(q(PM[m]))/30.4                                            # mm/day
        lw = np.clip(Pd/15.0, 0, 1)/86400                              # wet removal, 1/s
        dep = np.zeros((h, w), np.float32); bur = np.zeros((2, h, w), np.float32)
        for s in range(nsteps):
            for j, kk in enumerate(('c', 'f')):
                x = cv2.remap(B[kk], mx, my, cv2.INTER_LINEAR, borderMode=cv2.BORDER_WRAP)
                x = cv2.GaussianBlur(np.concatenate([x[:, -4:], x, x[:, :4]], 1), (0, 0), 0.6, borderType=cv2.BORDER_REFLECT)[:, 4:-4]   # review C: wraps at the date line
                lam = 1/TAU[kk] + lw
                x = x*np.exp(-lam*dt) + FR[kk]*src*dt
                dep += x*(1 - np.exp(-lam*dt))
                B[kk] = x; bur[j] += x
        BUR[m] = bur/nsteps; DEP[m] = dep
up4 = lambda A: cv2.resize(A.astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR)
AODm = np.stack([up4(MEE['c']*BUR[m, 0] + MEE['f']*BUR[m, 1]) for m in range(12)])
AOD = AODm.mean(0); DEPA = up4(DEP.sum(0))
glob = float((AOD*area).sum()/area.sum())
print('global mean DAOD', round(glob, 4), 'max', float(AOD.max()), 'deposition max g/m2/yr', float(DEPA.max()))
from scipy.stats import norm
sig = 0.9
HAZE = np.zeros((H, W), np.float32)
for m in range(12):
    mu = np.log(np.maximum(AODm[m], 1e-5)) - sig**2/2
    HAZE += 30.4*(1 - norm.cdf((np.log(0.5) - mu)/sig))
AODJ = up4(np.mean([MEE['c']*BUR[m, 0] + MEE['f']*BUR[m, 1] for m in (11, 0, 1)], 0))
AODU = up4(np.mean([MEE['c']*BUR[m, 0] + MEE['f']*BUR[m, 1] for m in (5, 6, 7)], 0))
UDJ = up4(np.mean([UD[m] for m in (11, 0, 1)], 0)); VDJ = up4(np.mean([VD[m] for m in (11, 0, 1)], 0))
UDU = up4(np.mean([UD[m] for m in (5, 6, 7)], 0)); VDU = up4(np.mean([VD[m] for m in (5, 6, 7)], 0))
# ---------- deserts ----------
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
FEAT = json.load(open('map_features_2026.json'))
subs = [(q_['x']/4, q_['y']/4, q_['name']) for q_ in FEAT['sub-continents']]
namedl = [(q_['x']/4, q_['y']/4, q_['name']) for q_ in FEAT['mountain labels'] if 'Desert' in q_['name']]
srcm = ndi.binary_closing(ndi.gaussian_filter(EMA, 2) > np.percentile(EMA[LAND], 88), iterations=3) & LAND
lab, n = ndi.label(srcm)
des = []; DES = np.zeros((H, W), np.int16)
for i in range(1, n + 1):
    mm = lab == i; A = float(area[mm].sum())
    if A < 100e3: continue
    cy, cx = ndi.center_of_mass(mm)
    natc = np.bincount(NAT[mm].ravel(), minlength=len(NATN) + 1); natc[0] = 0
    nats = [NATN[j - 1] for j in np.argsort(natc)[::-1][:3] if natc[j] > 0.08*mm.sum()]
    nm = None
    for (x_, y_, t) in namedl:
        if 0 <= int(y_) < H and 0 <= int(x_) < W and lab[int(y_), int(x_)] == i: nm = t
        elif nm is None and np.hypot(x_ - cx, y_ - cy) < 60: nm = t
    sb = min(subs, key=lambda q_: np.hypot(q_[0] - cx, q_[1] - cy))[2]
    if nm is None: nm = f"{nats[0] if nats else sb} Desert"
    emi = float((EMA*area*1e6)[mm].sum()/1e12)
    mon = SDAYS_m[:, mm].mean(1); pk = int(np.argmax(mon)); srt = np.argsort(mon)[::-1][:3]
    erg = 100*float(area[mm & (STYPE == 1)].sum()/A)
    des.append(dict(name=nm, nations=nats, sub=sb, area_km2=A, emis_Tg=emi, days_max=float(np.percentile(SDAYS[mm], 98)), days_mean=float((SDAYS*area)[mm].sum()/A),
                    peak=MON[pk], season=[MON[j] for j in sorted(srt)], erg_pct=erg, x=float(cx), y=float(cy), id=i))
des.sort(key=lambda d: -d['emis_Tg'])
seen = {}
for d in des:
    seen[d['name']] = seen.get(d['name'], 0) + 1
    if seen[d['name']] > 1: d['name'] = d['name'].replace(' Desert', '') + ' Desert ' + ['II', 'III', 'IV', 'V', 'VI', 'VII'][seen[d['name']] - 2]
# the names of record (desert_names_2026.json): a new border does not rename a published desert (nations of 26-12-2026)
_rec = json.load(open('desert_names_2026.json'))['deserts']; _pairs = sorted((np.hypot(r['x'] - d['x'], r['y'] - d['y']), i, k) for i, d in enumerate(des) for k, r in enumerate(_rec))
_new, _used = {}, set()
for q_, i, k in _pairs:
    if q_ <= 20 and i not in _new and k not in _used: _new[i] = _rec[k]['name']; _used.add(k)
_all = {r['name'] for r in _rec}
for i, d in enumerate(des):
    nm = _new.get(i, d['name'])
    if i not in _new and nm in _all:                                      # a new desert does not take a name of record
        b_ = d['sub'] + ' Desert'; nm = next(t for t in [b_] + [f'{b_} {k}' for k in range(2, 99)] if t not in _all)
    _all.add(nm); d['name'] = nm
for j, d in enumerate(des, 1): DES[lab == d['id']] = j; d['id'] = j
# ---------- places and nations ----------
PL = json.load(open('../map_places_2026.json'))['places']
places = []
for p in PL:
    x, y = int(p['x']/2), int(p['y']/2)
    if not (0 <= x < W and 0 <= y < H): continue
    nn = int(NAT[y, x])
    places.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', storm=float(SDAYS[y, x]), haze=float(HAZE[y, x]), aod=float(AOD[y, x]),
                       peak=MON[int(SPEAK[y, x])]))
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    nat.append(dict(name=nm, storm=float((SDAYS*area)[mm].sum()/A), storm_max=float(SDAYS[mm].max()), emis_Tg=float((EMA*area*1e6)[mm].sum()/1e12),
                    haze=float((HAZE*area)[mm].sum()/A)))
oceA = float(area[SEA].sum())
st = dict(total_Tg=TOTAL, earth_Tg=1700, arid_Mkm2=arid_E/1e6, daod=glob, daod_earth=0.03, daod_max=float(AOD.max()),
          dep_ocean_Tg=float((DEPA*area*1e6)[SEA].sum()/1e12), dep_ocean_pct=100*float((DEPA*area*1e6)[SEA].sum()/max((DEPA*area*1e6).sum(), 1)),
          storm_max=float(SDAYS.max()), src_km2=float(area[STYPE > 0].sum()), stype_km2={k_: float(area[STYPE == j].sum()) for j, k_ in enumerate(['', 'sand sea', 'basin', 'stony', 'semi-arid'], 0) if j},
          deserts=des, nations=sorted(nat, key=lambda d: -d['emis_Tg'])[:12],
          places=sorted([p for p in places if p['storm'] >= 2], key=lambda d: -d['storm'])[:12],
          haze_places=sorted(places, key=lambda d: -d['haze'])[:8])
json.dump(dict(stats=st), open('ioaa_dust.json', 'w'), indent=1, ensure_ascii=False)
np.savez_compressed('ioaa_dust.npz', days=SDAYS.astype(np.float32), peak=SPEAK, aod=AOD.astype(np.float32), aodj=AODJ.astype(np.float32), aodu=AODU.astype(np.float32),
                    udj=UDJ, vdj=VDJ, udu=UDU, vdu=VDU, dep=DEPA.astype(np.float32), emis=EMA.astype(np.float32), stype=STYPE, des=DES, haze=HAZE.astype(np.float32), S=S.astype(np.float32))
print('deserts', [(d['name'], d['nations'][:1], round(d['area_km2']/1e3), round(d['emis_Tg']), round(d['days_max']), d['peak']) for d in des[:14]])
print('places', [(p['name'], p['nation'], round(p['storm']), round(p['haze'])) for p in st['places']])
print('haze', [(p['name'], round(p['haze']), round(p['aod'], 2)) for p in st['haze_places']])
print({k_: (round(v, 3) if isinstance(v, float) else v) for k_, v in st.items() if not isinstance(v, list)})
