"""IOAA Climate Atlas of Eurth, Plate 13: solar radiation and sunshine hours.

- Radiation at the top of the atmosphere, month by month (FAO-56, Allen and others, 1998): solar constant 1,361 W/m2,
  obliquity 23.44 degrees, eccentricity 0.0167, perihelion on 3 January (the orbit of the energy-balance model).
- Relative sunshine n/N from the monthly rain and temperature (Plates 1-2): s = 0.90 - 0.30 ln(1 + Pe/12) - 0.22 f s_P,
  Pe = P / (1 + T/8) (warm rain falls in short, heavy showers between sunny spells), f the cloudiness of the
  storm tracks poleward of 30 degrees (0 at 30, 1 at 60 degrees), s_P = min(P/40, 1); 0.12 to 0.92.
  Checks on the Earth: Sahara 0.88, Singapore 0.43, London 0.35-0.40 in the year.
- Global horizontal irradiation: Angstrom-Prescott, H = H0 (0.25 + 0.50 n/N), plus 3.5 % per km of height (thinner air).
- Sunshine hours: n/N x day length, summed over the year.
- Photovoltaic output (as the Global Solar Atlas, PVOUT, kWh per kWp a year): irradiation on a panel at the best tilt
  (gain 0.42 % per degree of latitude, scaled by the direct share of the light) x performance ratio 0.83, minus
  0.35 % per degree of cell temperature above 25 C (cell 20 C above the daytime air).
- Technical potential by nation: land below 3,000 m in deserts, grasslands, savannas, shrublands and Mediterranean
  scrub (Plate 6), 1 % of it covered at 50 MWp per km2; compared with the wind of Plate 3c.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32); PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]); MIDJ = np.array([15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349])
phi = np.radians(LAT)
H0 = np.zeros((12, H, W), np.float32); N = np.zeros((12, H, W), np.float32)
for m, J in enumerate(MIDJ):
    dr = 1 + 0.033*np.cos(2*np.pi*J/365); dec = np.radians(23.44)*np.sin(2*np.pi*(J + 284)/365)
    ws = np.arccos(np.clip(-np.tan(phi)*np.tan(dec), -1, 1))
    Ra = 24*60/np.pi*0.0820*(1361/1367)*dr*(ws*np.sin(phi)*np.sin(dec) + np.cos(phi)*np.cos(dec)*np.sin(ws))    # MJ/m2/day
    H0[m] = np.maximum(Ra, 0); N[m] = 24/np.pi*ws
f_st = np.clip((np.abs(LAT) - 30)/30, 0, 1)
# review J4: marine stratus and fog over cold upwelling coasts (Lima, the Atacama and Namib coasts), with or without
# rain: strongest on the coast and over the cold water, fading some 150 km inland
from geodist import geodist
_UP = np.nan_to_num(np.load('ioaa_curr.npz')['upm'].astype(np.float32), nan=0) > 0
FOG = np.exp(-(geodist(_UP, 600.0)/80.0)**2).astype(np.float32)
# second check S6: the stratus deck stands over dry coasts of the subtropics (Lima, the Atacama, the Namib), where the
# cold water meets a dry, stable air mass; elsewhere upwelling coasts are cloudy by their own rain
_PA = PM.sum(0)
FOG *= (np.clip((900 - _PA)/600, 0, 1)*np.clip((np.abs(LAT) - 5)/5, 0, 1)*np.clip((40 - np.abs(LAT))/8, 0, 1)).astype(np.float32)
S = np.zeros((12, H, W), np.float32)
for m in range(12):
    P = np.maximum(PM[m], 0); T = TM[m]
    Pe = P/(1 + np.maximum(T, 0)/8)
    S[m] = np.clip(0.90 - 0.30*np.log1p(Pe/12) - 0.22*f_st*np.clip(P/40, 0, 1) - 0.38*FOG, 0.12, 0.92)
alt = 1 + 0.035*np.clip(ELV, 0, 6000)/1000
GHId = H0*(0.25 + 0.50*S)*alt/3.6                                   # kWh/m2/day
GHI = (GHId*DAYS[:, None, None]).sum(0)                              # kWh/m2/year
SUN = (S*N*DAYS[:, None, None]).sum(0)                                # hours/year
s_ann = (S*N*DAYS[:, None, None]).sum(0)/np.maximum((N*DAYS[:, None, None]).sum(0), 1)
gain = 1 + 0.0042*np.abs(LAT)*(0.4 + 0.6*s_ann)
PVm = np.zeros((H, W), np.float32)
for m in range(12):
    tcell = TM[m] + 4 + 20
    PVm += GHId[m]*DAYS[m]*gain*0.83*np.clip(1 - 0.0035*(tcell - 25), 0.7, 1.1)
PVOUT = PVm
# technical potential
BIO = cv2.resize(np.load('ioaa_biome.npz')['bio'], (W, H), interpolation=cv2.INTER_NEAREST)
SUIT = LAND & (ELV < 3000) & np.isin(BIO, [7, 8, 10, 12, 13])
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
WE = {d['nation']: d for d in json.load(open('ioaa_upper.json'))['wind_energy']['nations']}
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    su = mm & SUIT
    gwp = float(area[su].sum())*0.01*50/1000
    twh = float((area*PVOUT)[su].sum())*0.01*50/1e6                    # MWp x kWh/kWp = MWh -> TWh
    nat.append(dict(name=nm, ghi=float((GHI*area)[mm].sum()/A), sun=float((SUN*area)[mm].sum()/A), pvout=float((PVOUT*area)[mm].sum()/A),
                    gwp=gwp, twh=twh, wind_twh=float(WE[nm]['twh']) if nm in WE else None))
PL = json.load(open('../map_places_2026.json'))['places']
pl = []
for p in PL:
    x, y = int(p['x']/2), int(p['y']/2)
    if not (0 <= x < W and 0 <= y < H) or not LAND[y, x]: continue
    nb = NAT[max(y-2, 0):y+3, max(x-2, 0):x+3].ravel(); nb = nb[nb > 0]; nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    pl.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', sun=float(SUN[y, x]), ghi=float(GHI[y, x]), lat=float(lat[y]),
                   best=int(np.argmax(S[:, y, x]*N[:, y, x])), worst=int(np.argmin(S[:, y, x]*N[:, y, x]))))
landA = float(area[LAND].sum())
st = dict(ghi_land=float((GHI*area)[LAND].sum()/landA), ghi_max=float(GHI[LAND].max()), ghi_min=float(GHI[LAND].min()),
          sun_land=float((SUN*area)[LAND].sum()/landA), sun_max=float(SUN[LAND].max()), sun_min=float(SUN[LAND].min()),
          pv_land=float((PVOUT*area)[LAND].sum()/landA), pv_max=float(PVOUT[LAND].max()),
          suit_km2=float(area[SUIT].sum()), gwp=sum(d['gwp'] for d in nat), twh=sum(d['twh'] for d in nat),
          wind_twh=float(json.load(open('ioaa_upper.json'))['wind_energy']['glob']['twh']),
          earth=dict(src='Global Solar Atlas (World Bank/Solargis, 2019)', ghi_max=2600, pv_max=2100, london_sun=1500, yuma_sun=4000),
          nations=sorted(nat, key=lambda d: -d['twh'])[:12], nations_sun=sorted(nat, key=lambda d: -d['sun'])[:8],
          nations_dull=sorted(nat, key=lambda d: d['sun'])[:8],
          places_sun=sorted(pl, key=lambda d: -d['sun'])[:10], places_dull=sorted(pl, key=lambda d: d['sun'])[:10])
np.savez_compressed('ioaa_solar.npz', ghi=GHI.astype(np.float32), sun=SUN.astype(np.float32), pvout=PVOUT.astype(np.float32),
                    ghid_jun=GHId[5].astype(np.float32), ghid_dec=GHId[11].astype(np.float32), suit=SUIT, s_ann=s_ann.astype(np.float32))
json.dump(dict(stats=st), open('ioaa_solar.json', 'w'), indent=1, ensure_ascii=False)
print({k: round(v) if isinstance(v, float) else v for k, v in st.items() if not isinstance(v, (list, dict))})
print([(d['name'], round(d['twh']), round(d['pvout'])) for d in st['nations']])
print('sunny', [(d['name'], round(d['sun'])) for d in st['places_sun']]); print('dull', [(d['name'], round(d['sun'])) for d in st['places_dull']])
# Earth-like checks at latitude bands
for la in (25, 51, 1):
    j = int((90 - la)/0.18); print(la, 'H0 annual kWh', round(float((H0[:, j, 0]*DAYS).sum()/3.6)))
