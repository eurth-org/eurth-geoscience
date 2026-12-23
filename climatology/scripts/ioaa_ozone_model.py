"""IOAA Climate Atlas of Eurth, Plate 18: ozone and UV index.

- Total ozone: the zonal climatology of the Earth before the ozone hole (TOMS/SBUV, Dobson units by latitude and month),
  since the San and the air of Eurth are those of the Earth; the Brewer-Dobson circulation piles ozone up at high
  latitudes in late winter and spring. A planetary wave (Fourier wave 1 at high latitudes) follows the land-sea
  contrast of the winter hemisphere.
- Ozone hole (normals 1991-2020, the years of the chlorofluorocarbons): it forms where a cold, isolated polar vortex
  holds polar stratospheric clouds through the winter. Antargis is a polar continent ringed by an open circumpolar ocean
  (Plate 4b), so its vortex is as strong as the Antarctic one: depletion of up to 55 % inside 65 S from August to November,
  deepest in early October; the vortex is pushed about 4 degrees off the pole, away from the widest
  land (planetary wave 1) (as the NOAA South Pole record: about 120-150 DU in 1991-2020). The northern vortex over the
  Argic Ocean is disturbed by the planetary waves of the ring of continents, as in the Arctic: losses a quarter as deep
  in February-April.
- UV index at solar noon under a clear sky (WHO, 2002; Madronich, 2007): UVI = 12.5 mu^2.42 (ozone/300)^-1.23, mu the
  cosine of the noon solar zenith angle, +7 % per km of height, +25 % over snow and ice (Plate 8a) and the mean
  monthly cloud factor 0.55 + 0.45 x relative sunshine (Plate 13) for the typical noon UV.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
LATN = np.array([90, 75, 60, 45, 30, 15, 0, -15, -30, -45, -60, -75, -90], float)
TAB = np.array([[420, 450, 460, 440, 400, 350, 320, 300, 290, 300, 340, 380],
                [410, 440, 450, 440, 400, 350, 320, 300, 290, 300, 330, 370],
                [390, 410, 420, 410, 380, 350, 320, 300, 290, 295, 320, 350],
                [350, 370, 380, 375, 360, 340, 320, 305, 295, 295, 310, 330],
                [290, 300, 310, 315, 310, 300, 295, 290, 285, 280, 280, 285],
                [255, 260, 265, 270, 270, 268, 265, 262, 260, 255, 252, 252],
                [250, 250, 255, 260, 262, 260, 258, 258, 260, 258, 255, 252],
                [255, 252, 250, 250, 252, 255, 260, 265, 270, 268, 262, 258],
                [280, 275, 272, 272, 276, 285, 295, 305, 310, 305, 295, 285],
                [315, 300, 290, 290, 300, 320, 345, 365, 375, 370, 350, 330],
                [320, 300, 290, 285, 290, 305, 330, 355, 370, 370, 355, 335],
                [310, 290, 280, 275, 275, 280, 290, 300, 310, 320, 320, 315],
                [300, 285, 275, 270, 270, 270, 275, 285, 300, 315, 315, 305]], float)
zon = np.stack([np.interp(-lat, -LATN, TAB[:, m]) for m in range(12)])          # 12 x H
# planetary wave 1 from the winter land-sea contrast poleward of 45 degrees
landfrac_lon = [ndi.gaussian_filter1d(LAND[(lat > 45)].mean(0).astype(float), 80, mode='wrap'), ndi.gaussian_filter1d(LAND[(lat < -45)].mean(0).astype(float), 80, mode='wrap')]
O3 = np.zeros((12, H, W), np.float32)
_lt = ndi.gaussian_filter1d(LAND[np.abs(lat) < 35].mean(0).astype(float), 60, mode='wrap'); wave_t = (_lt - _lt.mean())/max(_lt.std(), 1e-6)
# fourth check (ozone): a smooth field of about +-3 DU in latitude and longitude (the Earth's planetary waves and
# synoptic ridges), so no band edge runs along a parallel where the zonal waves are flat
_ON = ndi.gaussian_filter(np.random.default_rng(303).standard_normal((len(lat), W)).astype(np.float32), (6, 12), mode=('nearest', 'wrap'))
_ON = 3.0*_ON/_ON.std()
for m in range(12):
    base = zon[m][:, None]*np.ones((1, W))
    for h, sel in ((0, lat > 0), (1, lat < 0)):
        wint = (m in (11, 0, 1, 2, 3)) if h == 0 else (m in (5, 6, 7, 8, 9))
        lf = landfrac_lon[h]; wave = (lf - lf.mean())/max(lf.std(), 1e-6)
        amp = (25 if wint else 8)*np.clip((np.abs(lat[sel]) - 20)/50, 0, 1)**1.5   # review R9: from 20 degrees, so 25-40 is not flat
        base[sel] += amp[:, None]*np.tanh(wave[None, :]/2)
    # review A18: the tropics have a zonal wave too (the Earth's wave-1 of about +-5 DU between the Atlantic and the
    # Pacific, from the Walker circulation): more ozone over the subsiding oceans away from the convective continents
    base += (5.0*np.exp(-(lat/30.0)**2))[:, None]*np.tanh(-wave_t[None, :]/2)   # third check: a soft limit, no flat sectors
    O3[m] = base + _ON                                                   # fourth check: no sector flat along a parallel
# ozone hole
def vortex(edge, w=4): return 1/(1 + np.exp(-(np.abs(LAT) - edge)/w*np.sign(LAT)*np.sign(LAT)))
SH_SEAS = np.array([0, 0, 0, 0, 0, 0, 0.15, 0.55, 0.95, 1.0, 0.55, 0.15]); NH_SEAS = np.array([0.15, 0.5, 0.9, 0.6, 0.15, 0, 0, 0, 0, 0, 0, 0.0])
DEPTH_SH, DEPTH_NH = 0.55, 0.55*0.25
# the vortex is pushed off the pole toward the open ocean, away from the largest land (wave 1, 4 degrees)
lon_s = lon[int(np.argmax(landfrac_lon[1]))]; lon_n = lon[int(np.argmax(landfrac_lon[0]))]
edge_s = -65 - 4*np.cos(np.radians(LON - lon_s)); edge_n = 68 + 4*np.cos(np.radians(LON - lon_n))
vs = 1/(1 + np.exp((LAT - edge_s)/3.0)); vn = 1/(1 + np.exp(-(LAT - edge_n)/3.5))
for m in range(12):
    O3[m] *= (1 - DEPTH_SH*SH_SEAS[m]*vs - DEPTH_NH*NH_SEAS[m]*vn)
O3 = np.stack([ndi.gaussian_filter(o, (2, 6), mode=('nearest', 'wrap')) for o in O3]).astype(np.float32)
ANN = O3.mean(0)
hole = {m: float(area[(O3[m] < 220) & (LAT < -40)].sum()/1e6) for m in range(12)}
# UV index
MIDJ = np.array([15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349])
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
SNOW = np.load('ioaa_snow.npz'); pj = cv2.resize(SNOW['pjan'].astype(np.float32), (W, H), interpolation=cv2.INTER_AREA); pu = cv2.resize(SNOW['pjul'].astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
perm = cv2.resize(SNOW['perm'].astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32); PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
f_st = np.clip((np.abs(LAT) - 30)/30, 0, 1)
UVC = np.zeros((12, H, W), np.float32); UVT = np.zeros((12, H, W), np.float32)
for m, J in enumerate(MIDJ):
    dec = np.radians(23.44)*np.sin(2*np.pi*(J + 284)/365)
    mu = np.clip(np.cos(np.radians(LAT) - dec), 0, 1)
    uvi = 12.5*mu**2.42*(O3[m]/300)**-1.23*(1 + 0.07*np.clip(ELV, 0, 6000)/1000*LAND)
    snowf = np.where(LAND, np.maximum(perm, pj if m in (11, 0, 1, 2) else (pu if m in (5, 6, 7, 8) else 0.5*(pj + pu))), 0)
    uvi *= 1 + 0.25*np.clip(snowf, 0, 1)
    P = np.maximum(PM[m], 0); T = TM[m]
    s = np.clip(0.90 - 0.30*np.log1p(P/(1 + np.maximum(T, 0)/8)/12) - 0.22*f_st*np.clip(P/40, 0, 1), 0.12, 0.92)
    UVC[m] = uvi; UVT[m] = uvi*(0.55 + 0.45*s)
UVMAX = UVC.max(0)
# review J13: extreme days counted day by day, the typical noon UVI interpolated between the mid-months
_mid = np.array([15.5, 45, 74.5, 105, 135.5, 166, 196.5, 227.5, 258, 288.5, 319, 349.5])
EXTREME = np.zeros((H, W), np.float32)
for _d in range(365):
    _k = int(np.searchsorted(_mid, _d + 0.5)) % 12; _a = (_k - 1) % 12
    _da = _mid[_a] - (365 if _k == 0 else 0); _db = _mid[_k] + (365 if _k == 0 and _d + 0.5 > _mid[-1] else 0)
    if _k == 0 and _d + 0.5 > _mid[-1]: _da = _mid[-1]
    _w = float(np.clip((_d + 0.5 - _da)/max(_db - _da, 1e-6), 0, 1))
    EXTREME += ((1 - _w)*UVT[_a] + _w*UVT[_k]) >= 11
NATN = json.load(open('../nations_oil.json'))['names']
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    nat.append(dict(name=nm, uvmax=float(np.percentile(UVC.max(0)[mm], 95)), extreme=float((EXTREME*area)[mm].sum()/A), o3=float((ANN*area)[mm].sum()/A),
                    month=int(np.argmax((UVT[:, mm]*area[mm]).sum(1)))))
PL = json.load(open('../map_places_2026.json'))['places']
pl = []
for p in PL:
    x, y = int(p['x']/2), int(p['y']/2)
    if not (0 <= x < W and 0 <= y < H) or p['name'] in ('Mountai', 'Mouniuins', 'Black'): continue
    nb = NAT[max(y-2, 0):y+3, max(x-2, 0):x+3].ravel(); nb = nb[nb > 0]; nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    pl.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', uvmax=float(UVT[:, y, x].max()), jan=float(UVT[0, y, x]), jul=float(UVT[6, y, x]),
                   extreme=float(EXTREME[y, x]), lat=float(lat[y])))
st = dict(o3_mean=float((ANN*area).sum()/area.sum()), o3_min=float(O3.min()), o3_min_month=int(np.unravel_index(np.argmin(O3), O3.shape)[0]),
          o3_max=float(O3.max()), hole_km2=hole, hole_max=max(hole.values()), depth_sh=DEPTH_SH, depth_nh=DEPTH_NH,
          uv_max=float(UVC.max()), extreme_land=float((EXTREME*area)[LAND].sum()/area[LAND].sum()),
          earth=dict(src='NOAA GML; NASA Ozone Watch', hole_max_1991_2020=24.0, south_pole_oct_min=120, o3_mean=300),
          nations=sorted(nat, key=lambda d: -d['extreme'])[:12], places_high=sorted(pl, key=lambda d: -d['uvmax'])[:10])
np.savez_compressed('ioaa_ozone.npz', ann=ANN.astype(np.float32), oct=O3[9], mar=O3[2], sep=O3[8], uv_jan=UVT[0], uv_jul=UVT[6], uvc_jan=UVC[0], uvc_jul=UVC[6],
                    extreme=EXTREME.astype(np.float32), o3mon=O3.astype(np.float16))
json.dump(dict(stats=st), open('ioaa_ozone.json', 'w'), indent=1, ensure_ascii=False)
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in st.items() if not isinstance(v, (list, dict))})
print('hole', {k: round(v, 1) for k, v in hole.items()})
print([(d['name'], round(d['extreme']), round(d['uvmax'], 1)) for d in st['nations']])
print([(d['name'], d['nation'], round(d['uvmax'], 1)) for d in st['places_high']])
