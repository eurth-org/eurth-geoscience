"""IOAA Climate Atlas of Eurth, Plate 4c: deep circulation, salinity and fisheries.

Depth: oceanic crust from the age of the ocean floor (IGS SIM 2026-5; Stein and Stein 1992: 2600 + 365 sqrt(t) m
below 20 Myr, 5651 - 2473 exp(-0.0278 t) m above), continental crust under the sea as shelf (130 m within 150 km of
the coast) or marginal basin (600 m), smoothed over the slopes.
Sea surface salinity (no precipitation map yet): 34.7 + evaporation under the subtropical highs (Plate 3a) and over
warm seas - rain of the ITCZ and the storm tracks (Plates 3a, 3c) - river water off humid coasts (Koppen A, C, D)
- ice melt in the polar seas + concentration in enclosed seas among dry lands; global mean set to 34.7.
Deep water: winter surface density (Gill 1982 polynomial of SST of Plate 4a and SSS) of at least 27.75 kg/m3 above
1000 kg/m3 over deep water (open-ocean convection), and freezing seas on the Antargis and Argic shelves (bottom water
from brine rejection). Deep pathways: least-cost route from each source toward the other hemisphere, along the
western sides of the basins and over depths of at least 3000 m (deep western boundary currents).
Fisheries: an index of primary production (upwelling of Plate 4b, shelves, fronts, cold nutrient-rich seas;
oligotrophic subtropical gyres) set to the Earth's mean of about 140 g C/m2/yr; the marine catch, 79.7 Mt (FAO 2024,
year 2022), shared by production x shelf weight, within the national zones of nations.npy.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2, os, re
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
from skimage.graph import route_through_array

def opn(f): return f if os.path.exists(f) else '../' + f
SD = np.load('ioaa_sst.npz'); H, W = SD['ann'].shape
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
SEA = ~LAND
km = 180.0/H*111.2
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
# ---------------------------------------------------------------- depth
AGE = cv2.resize(np.load(opn('oceanage.npy')).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR)
OCR = cv2.resize(np.load(opn('oceanmask.npy')).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
dland = geodist(~(SEA), 4000.0)
d_oc = np.where(AGE < 20, 2600 + 365*np.sqrt(np.maximum(AGE, 0)), 5651 - 2473*np.exp(-0.0278*AGE))
d_cc = np.where(dland < 300, 130.0, 450.0)
DEP = np.where(OCR, d_oc, d_cc)
DEP = np.where(SEA, sm(np.where(SEA, DEP, 0), 4)/np.maximum(sm(SEA.astype(float), 4), 1e-3), 0)
DEP = np.where(SEA & (dland < 30), np.minimum(DEP, 60 + 4*dland), DEP)
# ---------------------------------------------------------------- salinity
SLP = np.load('ioaa_slp.npz'); UP = np.load('ioaa_upper.npz')
PA = (SLP['jan'].astype(float) + SLP['jul'].astype(float))/2
itcz = (SLP['itcz_jan'].astype(float) + SLP['itcz_jul'].astype(float))/2
K = kmap(W, H)
SA = np.where(SEA, SD['ann'].astype(float), np.nan); SAf = np.nan_to_num(SA, nan=10.0)
hs = np.clip((sm(PA, 10) - 1012)/8.0, 0, 1.5)
evap = np.clip((SAf - 10)/18.0, 0, 1)
itc = np.exp(-((LAT - itcz[None, :])/5.0)**2)
storm = np.clip(((UP['ej'].astype(float) + UP['eu'].astype(float))/2 - 0.4)/0.8, 0, 1)
humid = LAND & ~np.isin(K, [3, 4, 5, 6, 28, 29])
dh = geodist(~(~humid), 4000.0)
rflux = sm(humid.astype(float), 25)                                       # size of the humid land behind the coast
runoff = np.exp(-dh/250.0)*np.clip(rflux*3, 0, 1)*SEA
polar = np.clip((np.abs(LAT) - 60)/20, 0, 1)
WARMC = sm(cv2.resize(SD['warm'].astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST).astype(float), 1) if SD['warm'].shape != (H, W) else SD['warm'].astype(float)
salty = np.exp(-(geodist(~(WARMC < 0.5), 4000.0)/500.0)**2)          # warm currents carry salty water poleward
openness = sm(SEA.astype(float), 50)
arid = sm(np.isin(K, [3, 4, 5, 6]).astype(float), 25)
enclosed = np.clip((0.75 - openness)/0.35, 0, 1)*np.clip(arid*2.5, 0, 1)
S = 34.7 + 1.3*hs*evap + 0.5*evap - 1.1*itc - 0.8*storm - 2.6*runoff - 1.6*polar*(1 - 0.7*salty) + 4.0*enclosed + 0.8*salty*np.clip((np.abs(LAT) - 30)/20, 0, 1)
S = sm(np.where(SEA, S, 34.7), 3)
S -= float((S*cw)[SEA].sum()/cw[SEA].sum()) - 34.7
SSS = np.where(SEA, S, np.nan)
# ---------------------------------------------------------------- density and deep water
def sigma(T, S_): return 28.14 - 0.0735*T - 0.00469*T**2 + (0.802 - 0.002*T)*(S_ - 35)
SF, SG = SD['feb'].astype(float), SD['aug'].astype(float)
TW = np.where(LAT > 0, SF, SG)                                              # winter SST
SIGW = np.where(SEA, sigma(np.nan_to_num(TW, nan=0), S), np.nan)
freezing = SEA & (TW <= -1.6)
conv = SEA & (SIGW >= 27.75) & (DEP > 2000) & ~freezing & (np.abs(LAT) > 45)
bottom = SEA & freezing & (DEP < 1500) & (np.abs(LAT) > 55) & ndi.binary_dilation(LAND, iterations=8)
labels = json.load(open(opn('map_labels.json')))
def clean(n):
    n = re.sub(r'\(.*?\)', '', n).replace('*', '').strip(); n = re.sub(r'\s+', ' ', n).replace('- ', '')
    n = n.title() if n.isupper() else n
    for w in (' Sea', ' Bay', ' Bight', ' Lake', ' Strait', ' Passage', ' Deep'):
        if n.endswith(w): n = n[:-len(w)]
    n = re.sub(r"^(Gulf of|Lake|Baie d'|Bahia del) ?", '', n).strip()
    return n.split()[-1] if len(n.split()) > 2 else n
SEAS = [(clean(d['name']), d['x']*W/4000, d['y']*H/2000) for d in labels['seas'] if 'Unnamed' not in d['name'] and 'Sanctuary' not in d['name'] and 'Reef' not in d['name']]
def dist_km(x1, y1, x2, y2):
    la1, la2 = np.radians(90 - (y1 + 0.5)*180/H), np.radians(90 - (y2 + 0.5)*180/H)
    dl = np.radians((x2 - x1)*360/W); dl = (dl + np.pi) % (2*np.pi) - np.pi
    return 6371*np.arccos(np.clip(np.sin(la1)*np.sin(la2) + np.cos(la1)*np.cos(la2)*np.cos(dl), -1, 1))
used = set()
def sea_name(i, j):
    for n, x, y in sorted(SEAS, key=lambda t: dist_km(j, i, t[1], t[2])):
        if n not in used: used.add(n); return n
SOURCES = []
for M, kind in ((conv, 'convection'), (bottom, 'bottom')):
    lab, n = ndi.label(ndi.binary_closing(M, iterations=3))
    for k in range(1, n + 1):
        m = lab == k; a = float(area[m].sum())
        if a < 1.5e5: continue
        ii, jj = np.nonzero(m); c = np.argmax(np.nan_to_num(SIGW[ii, jj]))
        i0, j0 = int(ii[c]), int(jj[c])
        SOURCES.append(dict(kind=kind, i=i0, j=j0, lat=float(lat[i0]), lon=float(lon[j0]), area_km2=a,
                            sigma=float(np.nanmax(SIGW[m])), sss=float(np.nanmean(SSS[m])), sst=float(np.nanmean(TW[m]))))
SOURCES.sort(key=lambda s: -s['area_km2']*(s['sigma'] - 27))
SOURCES = SOURCES[:8]
for s_ in SOURCES:
    hemi = 'North' if s_['lat'] > 0 else 'South'
    s_['name'] = f"{sea_name(s_['i'], s_['j'])} {'Deep' if s_['kind'] == 'convection' else 'Bottom'} Water"
# ---------------------------------------------------------------- deep pathways
f = 4; Hs, Ws = H//f, W//f
sea_s = cv2.resize(SEA.astype(np.uint8), (Ws, Hs), interpolation=cv2.INTER_AREA) > 0.5
dep_s = cv2.resize(DEP.astype(np.float32), (Ws, Hs), interpolation=cv2.INTER_AREA)
land_s = ~sea_s
west = np.zeros((Hs, Ws), bool)
for k in range(1, 18): west |= np.roll(land_s, k, axis=1)                  # land within about 1300 km to the west
cost = np.where(sea_s, 1.0 + 6.0*(dep_s < 3000) + 4.0*(~west), 1e4)
lat_s = 90 - (np.arange(Hs) + 0.5)*180/Hs
PATHS = []
cost3 = np.concatenate([cost, cost, cost], 1)
for s_ in SOURCES:
    i0, j0 = s_['i']//f, s_['j']//f + Ws
    if s_['lat'] > 0:
        tgt = [(i, j) for i in range(Hs) if -50 < lat_s[i] < -40 for j in range(Ws, 2*Ws, 3) if sea_s[i, j - Ws] and dep_s[i, j - Ws] > 3500]
    else:
        tgt = [(i, j) for i in range(Hs) if 15 < lat_s[i] < 25 for j in range(Ws, 2*Ws, 3) if sea_s[i, j - Ws] and dep_s[i, j - Ws] > 3500]
    if not tgt: continue
    # nearest reachable target by a cheap first guess, then the least-cost route
    tgt.sort(key=lambda t: abs(t[1] - j0)); best = None
    for t in tgt[:6]:
        try:
            p, c = route_through_array(cost3, (i0, j0), t, fully_connected=True, geometric=True)
        except Exception:
            continue
        if best is None or c < best[1]: best = (p, c)
    if best is None or best[1] > 5e3: continue
    p = np.array(best[0]); p[:, 1] = (p[:, 1] - Ws) % Ws
    PATHS.append(dict(source=s_['name'], path=(p*f + f//2).tolist(), cost=float(best[1])))
# ---------------------------------------------------------------- productivity and fisheries
CJ = json.load(open('ioaa_curr.json')); CD = np.load('ioaa_curr.npz')
upa = np.maximum(CD['upj'], CD['upu']).astype(float)
upn = sm(np.clip(upa/1.0, 0, 1.5), 8)
shelf = (SEA & (DEP < 220)).astype(float); shelf_s = sm(shelf, 3)
front = sm(CD['fronts'].astype(float), 6)*4
icey = sm((SEA & (np.nan_to_num(TW, nan=0) <= -1.6)).astype(float), 3)
cold = np.clip((18 - np.nan_to_num(SA, nan=18))/14.0, 0, 1)*(1 - 0.8*np.clip((np.abs(LAT) - 70)/25, 0, 1))*(1 - 0.7*icey)   # review A15: the polar night dims it gradually; the ice term does the rest
gyre = np.clip(np.sign(LAT)*CD['psi'].astype(float)/40.0, 0, 1)*np.clip((np.abs(LAT) - 10)/8, 0, 1)*np.clip((50 - np.abs(LAT))/8, 0, 1)  # anticyclonic subtropical interior (review K2: PSI > 0 in the north)
NPP = 60 + 180*cold + 650*upn + 260*shelf_s + 120*np.clip(front, 0, 1) - 35*gyre
# third review W13: under perennial ice the field was a function of latitude alone (7,500 px of edge along 85.3 N); the
# ice-edge blooms and leads vary along the parallels, so a smooth field of about +-12 % is laid on the polar seas
_pz = sm(np.random.default_rng(85).standard_normal(NPP.shape).astype(np.float32), 12); _pz = _pz/max(float(_pz.std()), 1e-6)
NPP = NPP*(1 + 0.12*np.clip(_pz, -2.5, 2.5)*np.clip((np.abs(LAT) - 60)/15, 0, 1))
NPP = np.where(SEA, np.where(NPP < 45, 30 + 15*np.exp((NPP - 45)/15), NPP), np.nan)   # a soft floor at 30 (W13)
NPP *= 140.0/float((np.nan_to_num(NPP)*cw)[SEA].sum()/cw[SEA].sum())
catchw = np.where(SEA, (NPP/140.0)**1.6*(0.03 + 6.0*shelf_s + 3.0*np.exp(-dland/200.0))*area, 0)   # most of the catch is on shelves and near coasts (Earth: about 95 % within national zones)
CATCH = catchw/catchw.sum()*79.7e6                                          # tonnes per cell
NAT = cv2.resize(np.load(opn('nations.npy')).astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NAMES = json.load(open(opn('nations_oil.json')))['names']
tab = []
for k, n in enumerate(NAMES, 1):
    m = (NAT == k) & SEA
    if m.any(): tab.append(dict(nation=n, catch_mt=float(CATCH[m].sum()/1e6), npp=float(np.nanmean(NPP[m]))))
tab.sort(key=lambda d: -d['catch_mt'])
high_seas = float(CATCH[SEA & (NAT == 0)].sum()/1e6)
dens = sm(CATCH/area, 4); thr = np.nanpercentile(dens[SEA], 95)
lab, n = ndi.label(SEA & (dens >= thr))
GROUNDS = []
for k in range(1, n + 1):
    m = lab == k
    tot = float(CATCH[m].sum()/1e6)
    if tot < 0.8: continue
    ii, jj = np.nonzero(m); c = np.argmax(dens[ii, jj]); i0, j0 = int(ii[c]), int(jj[c])
    GROUNDS.append(dict(i=i0, j=j0, lat=float(lat[i0]), lon=float(lon[j0]), catch_mt=tot, area_km2=float(area[m].sum())))
GROUNDS.sort(key=lambda g: -g['catch_mt']); GROUNDS = GROUNDS[:10]
for g in GROUNDS:
    near_up = any(dist_km(g['j'], g['i'], u['j'], u['i']) < 1200 for u in CJ['upwelling'])
    g['type'] = 'upwelling' if near_up else ('shelf' if DEP[g['i'], g['j']] < 400 else 'front')
    g['name'] = f"{sea_name(g['i'], g['j'])} Grounds"
st = dict(sss_mean=float(np.nanmean(SSS)), sss_open_min=float(np.nanpercentile(SSS, 1)), sss_max=float(np.nanmax(SSS)),
          sss_max_at=[float(lat[np.nanargmax(SSS) // W]), float(lon[np.nanargmax(SSS) % W])], npp_mean=140.0,
          shelf_mkm2=float(area[SEA & (DEP < 220)].sum()/1e6), deep_mkm2=float(area[SEA & (DEP > 3000)].sum()/1e6),
          mean_depth=float((DEP*area)[SEA].sum()/area[SEA].sum()), catch_mt=79.7, high_seas_mt=high_seas,
          catch_in_zones_pct=100*(1 - high_seas/79.7))
np.savez_compressed('ioaa_deep.npz', depth=DEP.astype(np.float32), sss=SSS.astype(np.float32), sigw=SIGW.astype(np.float32),
                    npp=NPP.astype(np.float32), catch=(CATCH/area).astype(np.float32), conv=conv, bottom=bottom)
json.dump(dict(stats=st, sources=SOURCES, paths=PATHS, nations=tab, grounds=GROUNDS), open('ioaa_deep.json', 'w'), indent=1)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items()})
for s_ in SOURCES: print(f"  src {s_['name']:30s} {s_['kind']:10s} {s_['lat']:6.1f} {s_['lon']:7.1f} sigma {s_['sigma']:.2f} S {s_['sss']:.2f} T {s_['sst']:.1f} {s_['area_km2']/1e6:.2f} Mkm2")
print('  paths', [(p['source'], len(p['path'])) for p in PATHS])
for g in GROUNDS: print(f"  grd {g['name']:28s} {g['type']:9s} {g['catch_mt']:5.1f} Mt at {g['lat']:.0f},{g['lon']:.0f}")
for d in tab[:10]: print(f"  nat {d['nation']:22s} {d['catch_mt']:5.2f} Mt")
