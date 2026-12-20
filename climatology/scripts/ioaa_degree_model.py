"""IOAA Climate Atlas of Eurth, Plate 14: degree days and growing season (in the manner of the NOAA Climate Normals
1991-2020 products and the USDA Plant Hardiness Zone Map).
- Daily temperatures: the monthly normals of Plate 1 brought to the true relief (lapse rate 6.5 C/km, 2000 x 4000 grid),
  interpolated through the year in 5-day steps, with a day-to-day spread of 2-5.5 C (more inland, as in Plate 8a); daily
  minimum = mean - half the diurnal range of Plate 1c. Each sum is the expected value over the spread of the days.
- Heating and cooling degree days: base 18.3 C (65 F, the NOAA base), in C-days.
- Growing degree days: base 10 C (50 F), in C-days.
- Frost-free season: days of the year whose minimum is more likely above than below 0 C (the median season between the
  last spring frost and the first autumn frost); growing season: days with a mean of 5 C or more.
- Plant hardiness zones (USDA, 10 F bands of the mean annual extreme minimum): the extreme minimum of the year is the
  coldest-month mean minimum lowered by 55 % of the distance to the absolute minimum of Plate 1c (New York: -15 C).
- Crop thresholds (growing degree days above 10 C, frost-free days, zone): maize 1,400 GDD and 120 days, rice 2,000 GDD
  and 130 days, cotton 2,200 GDD and 180 days, wine grapes 1,000 GDD (Winkler region I) and zone 6, citrus zone 9 and
  2,000 GDD, coffee and cocoa zone 11 and no frost.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
from scipy.special import erf
H, W = 2000, 4000
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
L8 = np.load('lv_new.npy') >= 1
LAND = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
E = np.load('ioaa_elev.npy').astype(np.float32)
TMc = np.load('ioaa_t.npz')['mon'].astype(np.float32)
Ec = cv2.resize(E, (2000, 1000), interpolation=cv2.INTER_AREA); dE = E - cv2.resize(Ec, (W, H))
TM = np.stack([cv2.resize(m, (W, H)) for m in TMc]) - 0.0065*dE*LAND
TX = np.load('ioaa_t_ext.npz'); TWm = np.load('ioaa_t.npz')['warm'].astype(np.float32)
DTR = np.clip(2*(TX['tmax'].astype(np.float32) - TWm), 2, 20)
EXTMIN = TX['tmin'].astype(np.float32) - 0.55*(TX['tmin'].astype(np.float32) - TX['amin'].astype(np.float32)) - 0.0065*dE*LAND
rng_ = TM.max(0) - TM.min(0); SD = np.clip(2.0 + 0.06*rng_, 2.0, 5.5).astype(np.float32)
MID = np.array([15.5, 45, 74.5, 105, 135.5, 166, 196.5, 227.5, 258, 288.5, 319, 349.5])
Phi = lambda z: 0.5*(1 + erf(z/np.sqrt(2)))
phi = lambda z: np.exp(-0.5*z*z)/np.sqrt(2*np.pi)
def emax(mu, s):                                                      # E[max(X, 0)], X ~ N(mu, s)
    z = mu/s; return s*phi(z) + mu*Phi(z)
HDD = np.zeros((H, W), np.float32); CDD = np.zeros_like(HDD); GDD = np.zeros_like(HDD); FF = np.zeros_like(HDD); GS = np.zeros_like(HDD); FD = np.zeros_like(HDD)
for k in range(73):
    d = 2.5 + 5*k
    j = np.searchsorted(MID, d); a, b = (j - 1) % 12, j % 12
    da = MID[a] - (365 if j == 0 else 0); db = MID[b] + (365 if j == 12 else 0)
    w = (d - da)/(db - da); T = TM[a]*(1 - w) + TM[b]*w
    HDD += 5*emax(18.3 - T, SD); CDD += 5*emax(T - 18.3, SD); GDD += 5*emax(T - 10, SD)
    pf = Phi((0 - (T - DTR/2))/SD)
    FF += 5*(pf < 0.5); FD += 5*pf; GS += 5*(T >= 5)
for A_ in (HDD, CDD, GDD, FF, GS, FD): A_[~LAND] = 0
ZONE = np.clip(np.floor((EXTMIN*9/5 + 32 + 60)/10) + 1, 1, 13).astype(np.int8)*LAND
PERM = cv2.resize(np.load('ioaa_snow.npz')['perm'].astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
for A_ in (GDD, FF, GS): A_[PERM] = 0
CROPS = [('Maize', (GDD >= 1400) & (FF >= 120)), ('Rice', (GDD >= 2000) & (FF >= 130)), ('Cotton', (GDD >= 2200) & (FF >= 180)),
         ('Wine grapes', (GDD >= 1000) & (ZONE >= 6) & (GDD <= 2600)), ('Citrus', (ZONE >= 9) & (GDD >= 2000)), ('Coffee and cocoa', (ZONE >= 11) & (FF >= 365))]
landA = float(area[LAND].sum())
crops = [dict(name=n, km2=float(area[LAND & ~PERM & m].sum()), pct=100*float(area[LAND & ~PERM & m].sum())/landA) for n, m in CROPS]
NATN = json.load(open('../nations_oil.json'))['names']
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    f = lambda F: float((F*area)[mm].sum()/A)
    nat.append(dict(name=nm, hdd=f(HDD), cdd=f(CDD), gdd=f(GDD), ff=f(FF), zone=int(np.round(np.median(ZONE[mm])))))
PL = json.load(open('../map_places_2026.json'))['places']
pl = []
for p in PL:
    x, y = int(p['x']), int(p['y'])
    if not (0 <= x < W and 0 <= y < H) or not LAND[y, x] or p['name'] in ('Mountai', 'Mouniuins', 'Black'): continue
    nb = NAT[max(y-3, 0):y+4, max(x-3, 0):x+4].ravel(); nb = nb[nb > 0]; nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    pl.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', hdd=float(HDD[y, x]), cdd=float(CDD[y, x]), gdd=float(GDD[y, x]), ff=float(FF[y, x]), zone=int(ZONE[y, x])))
caps = [q for q in json.load(open('../map_labels.json'))['places'] if q.get('capital')]
capn = {q['name'] for q in caps}
st = dict(hdd_land=float((HDD*area)[LAND].sum()/landA), cdd_land=float((CDD*area)[LAND].sum()/landA), gdd_land=float((GDD*area)[LAND & ~PERM].sum()/area[LAND & ~PERM].sum()),
          frostfree_pct=100*float(area[LAND & (FF >= 365)].sum()/landA), crops=crops,
          zones={int(z): 100*float(area[LAND & (ZONE == z)].sum()/landA) for z in range(1, 14)},
          nations_hdd=sorted(nat, key=lambda d: -d['hdd'])[:8], nations_cdd=sorted(nat, key=lambda d: -d['cdd'])[:8],
          places=[d for d in pl if d['name'] in capn][:16] or pl[:16],
          earth=dict(src='NOAA Climate Normals 1991-2020; USDA 2023', nyc_hdd=2600, nyc_cdd=670, miami_cdd=2500, minneapolis_hdd=4200))
np.savez_compressed('ioaa_degree.npz', hdd=HDD, cdd=CDD, gdd=GDD, ff=FF.astype(np.int16), gs=GS.astype(np.int16), zone=ZONE, fd=FD.astype(np.float16))
json.dump(dict(stats=st), open('ioaa_degree.json', 'w'), indent=1, ensure_ascii=False)
print({k: round(v, 1) for k, v in st.items() if isinstance(v, float)})
print([(c['name'], round(c['pct'], 1)) for c in crops]); print(st['zones'])
print('hdd', [(d['name'], round(d['hdd'])) for d in st['nations_hdd']]); print('cdd', [(d['name'], round(d['cdd'])) for d in st['nations_cdd']])
print('places', [(d['name'], d['nation'], round(d['hdd']), round(d['cdd']), round(d['gdd']), round(d['ff']), d['zone']) for d in st['places']])
