"""IOAA Climate Atlas of Eurth, Plate 17: space weather and aurorae.

The San is identical to the Sun, so the solar cycle, the solar wind and the NOAA space-weather scales are those of the
Earth (Space Weather Prediction Center). The main field of Eurth is taken as a centred, tilted dipole like the Earth's
(IGRF 2020: geomagnetic north pole at 80.65 N 72.68 W, tilt 9.35 degrees; geomag_pole.json, so that the lore can move it);
the crustal anomalies of the IGS magnetic map (SIM 2026-5) do not shift the aurorae.
- Auroral oval (after Starkov, 1994, and the OVATION model of the SWPC): equatorward edge on the night side at a magnetic
  latitude of 66.5 - 2.0 Kp degrees (65 at Kp 1, 57 at Kp 5, 48 at Kp 9), poleward edge at 75 - 0.6 Kp; the dayside oval
  lies about 8 degrees nearer the pole. Aurora low on the horizon is seen up to about 7 degrees of latitude equatorward
  of the edge (the SWPC view line).
- Storm climate: the share of days whose highest Kp reaches each level, from the NOAA G scale (days per 11-year cycle:
  G1 Kp 5, 900; G2 Kp 6, 360; G3 Kp 7, 130; G4 Kp 8, 60; G5 Kp 9, 4) and lower levels (Kp 4 on about 40 % of days, Kp 3
  on 65 %, Kp 2 on 87 %), interpolated in the logarithm.
- Aurora nights: for each month, nights with at least two hours of darkness (sun 12 degrees or more below the
  horizon) x clear sky (relative sunshine of Plate 13) x share of days with the Kp that brings the oval overhead.
- Power grids: geomagnetically induced currents grow with the auroral electrojet overhead in strong storms (Kp 7 or
  more for the oval's latitude; weaker in the polar cap) and with the resistivity of the ground: crystalline shields
  (Archean, Proterozoic: Boteler and Pirjola, 1998) most, thick sedimentary basins least (geologic map, SIM 2026-8),
  and near the sea (coast effect).
- GPS and radio: ionospheric scintillation is strongest in the crests of the equatorial anomaly (10-20 degrees of
  magnetic latitude, after sunset), in the auroral zone and in the polar cap; weakest at middle latitudes.
"""
import numpy as np, json, cv2, os
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
POLE = json.load(open('geomag_pole.json')) if os.path.exists('geomag_pole.json') else dict(lat=80.65, lon=-72.68)
pla, plo = np.radians(POLE['lat']), np.radians(POLE['lon'])
la, lo = np.radians(LAT), np.radians(LON)
MLAT = np.degrees(np.arcsin(np.sin(la)*np.sin(pla) + np.cos(la)*np.cos(pla)*np.cos(lo - plo)))
AM = np.abs(MLAT)
# daily-maximum Kp climate (share of days reaching each level)
KP = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9], float)
PD = np.array([1.0, 0.97, 0.87, 0.65, 0.40, 900/4018, 360/4018, 130/4018, 60/4018, 4/4018])
def p_day(k):
    k = np.clip(k, 0, 9.5)
    return np.exp(np.interp(k, KP, np.log(PD), right=np.log(PD[-1]) - 2*(k.max() - 9) if np.ndim(k) else None))
def p_day(k):
    k = np.clip(np.asarray(k, float), 0, 9.0)
    return np.exp(np.interp(k, KP, np.log(PD)))
kp_need = (66.5 - AM)/2.0                                          # Kp that brings the night-side oval overhead
kp_view = (66.5 - 7 - AM)/2.0                                       # ... low on the horizon
capw = np.clip((AM - 72)/6, 0, 1)                                   # polar cap: aurora weaker and rarer overhead (review J10: a gradual change)
P_over = (1 - capw)*p_day(np.maximum(kp_need, 0)) + capw*0.25
P_view = (1 - capw)*p_day(np.maximum(kp_view, 0)) + capw*0.35
# darkness and clear sky by month
MIDJ = np.array([15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349]); DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
SOL = np.load('ioaa_solar.npz')
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32); PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
f_st = np.clip((np.abs(LAT) - 30)/30, 0, 1)
NIGHTS_O = np.zeros((H, W), np.float32); NIGHTS_V = np.zeros((H, W), np.float32); DARKN = np.zeros((H, W), np.float32)
for m, J in enumerate(MIDJ):
    dec = np.radians(23.44)*np.sin(2*np.pi*(J + 284)/365)
    c = (np.sin(np.radians(-12)) - np.sin(la)*np.sin(dec))/(np.cos(la)*np.cos(dec))
    dark_h = 24 - 24/np.pi*np.arccos(np.clip(c, -1, 1))                 # hours with the sun 12 degrees below the horizon
    darkok = np.clip((dark_h - 1)/2, 0, 1)
    P = np.maximum(PM[m], 0); T = TM[m]
    s = np.clip(0.90 - 0.30*np.log1p(P/(1 + np.maximum(T, 0)/8)/12) - 0.22*f_st*np.clip(P/40, 0, 1), 0.12, 0.92)   # Plate 13
    NIGHTS_O += DAYS[m]*darkok*s*P_over; NIGHTS_V += DAYS[m]*darkok*s*P_view; DARKN += DAYS[m]*darkok
# power-grid risk
GU = cv2.resize(np.load('../geounits.npy'), (W, H), interpolation=cv2.INTER_NEAREST)
UDEF = json.load(open('../geounits.json')); code = [u[0] for u in UDEF]
RES = {'Ar': 1.0, 'Pt': 1.0, 'Mzi': 0.75, 'Pzo': 0.7, 'Mzo': 0.6, 'Czo': 0.45, 'Czv': 0.5, 'Mzb': 0.5, 'Qg': 0.55, 'Qe': 0.4,
       'Ns': 0.3, 'Mzs': 0.35, 'Pzs': 0.4, 'Qa': 0.25, 'ICE': 0.0, 'LK': 0.3}
R = np.full((H, W), 0.4, np.float32)
for k_, v in RES.items():
    if k_ in code: R[GU == code.index(k_) + 1] = v
R = ndi.uniform_filter(R, 5)
dsea = geodist(~(LAND), 4000.0)
R *= 1 + 0.25*np.exp(-dsea/100)
E = p_day(np.maximum(kp_need, 7.0))/p_day(7.0)                      # strong storms that bring the electrojet overhead
E *= np.where(AM > 72, np.exp(-(AM - 72)/6), 1)*(0.65 + 0.35*np.exp(-((AM - 62)/7)**2))   # review J9: the electrojet is strongest at 55-65 degrees
GIC = np.where(LAND, R*E, 0).astype(np.float32)
GCLS = np.digitize(GIC, [0.08, 0.2, 0.45, 0.75]).astype(np.int8)*LAND        # 0 very low ... 4 very high
# scintillation (GPS) risk index
EIA = np.maximum(np.exp(-((AM - 15)/6)**2), 0.75*np.exp(-(AM/10)**2))   # review J8: the trough between the crests is shallow
AUR = np.exp(-((AM - 67)/6)**2); CAP = np.clip((AM - 72)/6, 0, 1)*0.8
SCI = np.maximum.reduce([EIA, AUR*0.9, CAP])
SCLS = np.digitize(SCI, [0.25, 0.5, 0.75]).astype(np.int8)
# ovals (equatorward night-side edges) for Kp 2, 5, 7, 9 and the view line for Kp 5 and 9
OV = {k: float(66.5 - 2.0*k) for k in (2, 5, 7, 9)}
NATN = json.load(open('../nations_oil.json'))['names']
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    nat.append(dict(name=nm, nights=float((NIGHTS_O*area)[mm].sum()/A), nights_view=float((NIGHTS_V*area)[mm].sum()/A),
                    mlat=float((MLAT*area)[mm].sum()/A), gic=float((GIC*area)[mm].sum()/A), gic_high=100*float(area[mm & (GCLS >= 3)].sum()/A)))
PL = json.load(open('../map_places_2026.json'))['places']
JUNK = {'Mountai', 'Mouniuins', 'Black'}
names_ = [p['name'] for p in PL]
pl = []
for p in PL:
    if p['name'] in JUNK or len(p['name']) < 4 or any(o != p['name'] and o.startswith(p['name']) for o in names_): continue
    x, y = int(p['x']/2), int(p['y']/2)
    if not (0 <= x < W and 0 <= y < H): continue
    nb = NAT[max(y-2, 0):y+3, max(x-2, 0):x+3].ravel(); nb = nb[nb > 0]; nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    pl.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', nights=float(NIGHTS_O[y, x]), view=float(NIGHTS_V[y, x]),
                   mlat=float(MLAT[y, x]), kp=float(max(kp_need[y, x], 0))))
st = dict(pole=POLE, ovals=OV, nations_aurora=sorted(nat, key=lambda d: -d['nights'])[:12], nations_gic=sorted(nat, key=lambda d: -d['gic'])[:12],
          places=sorted(pl, key=lambda d: -d['nights'])[:12],
          places_kp=sorted([d for d in pl if 4.5 <= d['kp'] <= 9], key=lambda d: d['kp'])[:0])
np.savez_compressed('ioaa_space.npz', mlat=MLAT.astype(np.float32), nights=NIGHTS_O, view=NIGHTS_V, gic=GIC, gcls=GCLS, sci=SCI.astype(np.float32), scls=SCLS, kp=kp_need.astype(np.float32))
json.dump(dict(stats=st), open('ioaa_space.json', 'w'), indent=1, ensure_ascii=False)
print('aurora', [(d['name'], round(d['nights']), round(d['nights_view']), round(d['mlat'])) for d in st['nations_aurora']])
print('gic', [(d['name'], round(d['gic'], 2), round(d['gic_high'])) for d in st['nations_gic']])
print('places', [(d['name'], d['nation'], round(d['nights']), round(d['mlat'])) for d in st['places']])
print('max nights', float(NIGHTS_O.max()), float(NIGHTS_V.max()))
