"""IOAA Climate Atlas of Eurth, Plate 21: wind energy (with the Ionian Geological Survey).

Modelled on the Global Wind Atlas (DTU and World Bank) and the offshore assessments of NREL and the IEA.
Grid 4000 x 2000 (0.09 degrees).

- Wind at 10 m: the January and July surface winds of Plate 3b, averaged, capped as in Plate 3c (no climatological
  mean above about 10.5 m/s), smoothed.
- Wind at 100 m (hub height): power law v100 = v10 x 10^alpha, alpha from the land cover of IGS SIM 2026-30
  (forest 0.25, towns 0.30, crops and pasture 0.16, grassland and shrub 0.14, desert, tundra and ice 0.11, sea 0.11).
- Exposure: ridges and plateau edges speed the wind up, valleys and basins slow it, as the Global Wind Atlas's
  microscale step: x (1 + 0.20 tanh(TPI / 400 m)), TPI the height above the mean within about 50 km.
  Above 10 m/s the mean is eased towards 13 m/s, the highest annual means of the Earth (Patagonia, the Southern Ocean).
- Frequency of speeds: Weibull, shape k from the regime (2.0; +0.3 at sea; +0.5 in the trade winds of the open
  ocean; -0.2 on land; -0.3 in the monsoons; -0.2 in mountains; 1.5 to 3.2). Earth: k about 2 on land, 2.5 to 3
  in the trades.
- Power density 1/2 rho c^3 Gamma(1 + 3/k), rho from the height (scale height 8.5 km).
- Capacity factor: the power curve of a modern turbine of the class the site needs (IEC I, II, III on land;
  a 15 MW offshore machine at sea), cut-in 3, cut-out 25 m/s, integrated over the Weibull law, less 15 % of losses
  (wakes, availability, electrical).
- Technical potential on land: below 3,000 m, no ice, towns, wetlands, open water or protected areas (Plate 6),
  wind at 100 m of 6.5 m/s or more; a share of the land used by its cover (open land 15 %, crops 10 %,
  forest 3 %) at 5 MW per km2.
- Offshore: within 200 km of the coast, no sea ice in winter (Plate 3b), no reefs or marine reserves, wind of
  7.0 m/s or more; fixed foundations to 60 m of water, floating 60 to 1,000 m (depths from IGS SIM 2026-25);
  10 % of the fixed and 5 % of the floating area at 4 MW per km2; each sea cell to the nearest nation's coast.
- Seasonality: power of the January wind over the power of the July wind (cubes of the speeds).
"""
import numpy as np, json, cv2
from math import gamma
from scipy import ndimage as ndi
H, W = 2000, 4000
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
up = lambda A: cv2.resize(A.astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR)
LAND = np.load('lv_new.npy')[::2, ::2] >= 1
ELV = np.load('ioaa_elev.npy').astype(np.float32)
WD = np.load('ioaa_wind.npz')
def cap(S): return np.where(S > 8, 8 + 2.5*np.tanh((S - 8)/2.5), S)
SJ = up(ndi.gaussian_filter(cap(WD['sj'].astype(np.float32)), 1)); SU = up(ndi.gaussian_filter(cap(WD['su'].astype(np.float32)), 1))
S10 = (SJ + SU)/2
# review J2: sea ice of Plate 8b (15 % or more in the median of any month); WD['ice'] is the land ice only
SEAICE = cv2.resize((np.nan_to_num(np.load('ioaa_ice.npz')['med'].astype(np.float32)).max(0) >= 0.15).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
MONS = cv2.resize(WD['monsoon'].astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
LC = np.load('../landcover.npz')['cover']
# classes: 0 water, 1 ice, 2 urban, 3 barren, 4-7 forest, 8 shrub, 9 grass, 10 pasture, 11 crops, 12 wetland, 13 tundra
ALPHA_C = np.array([0.11, 0.11, 0.30, 0.11, 0.25, 0.25, 0.25, 0.25, 0.14, 0.14, 0.16, 0.16, 0.15, 0.11], np.float32)
ALPHA = np.where(LAND, ALPHA_C[np.clip(LC, 0, 13)], 0.11)
# exposure (TPI)
Es = cv2.resize(ELV, (W//4, H//4), interpolation=cv2.INTER_AREA)
mean50 = cv2.resize(cv2.GaussianBlur(Es, (0, 0), 3.5), (W, H), interpolation=cv2.INTER_LINEAR)
TPI = np.where(LAND, ELV - mean50, 0)
EXPO = 1 + 0.20*np.tanh(TPI/400)
# review J1: the 10 m wind of Plate 3 is that of open grassland; above a rough cover the wind at both heights is lower
# (the shear exponent is larger because the surface wind is slowed, not because the 100 m wind is faster): at 100 m
# about 10 % less over forest than over grass, a little more over bare ground
V100 = np.where(LAND, S10*10.0**0.14*10.0**(-0.4*(ALPHA - 0.14)), S10*10.0**0.11)*EXPO
V100 = np.where(V100 > 10, 10 + 3*np.tanh((V100 - 10)/3), V100)                 # Earth: annual means at hub height peak near 12-13 m/s
# review E19 (AGENTS.md rule 1): Tavok's values are those of the published issue of 24 December 2026 (tavok_lock.py)
from tavok_lock import lock_array
V100 = lock_array(V100, 'windpower', 'v100')
# Weibull shape
k = np.full((H, W), 2.0, np.float32)
k += np.where(~LAND, 0.3, -0.2)
trade = np.where(~LAND, np.clip((np.abs(LAT) - 4)/4, 0, 1)*np.clip((32 - np.abs(LAT))/8, 0, 1), 0)   # review A22: the trade-wind belt fades in and out
from geodist import geodist
dcoast = geodist(LAND, 400.0)                                                      # km from the coast, on the sphere (review D)
k += 0.5*trade*np.clip(dcoast/300, 0, 1)
k -= np.where(MONS, 0.3, 0)
rough = cv2.resize(cv2.resize(np.abs(ELV - mean50), (W//4, H//4), interpolation=cv2.INTER_AREA), (W, H))
k -= np.where(LAND, 0.2*np.clip(rough/600, 0, 1), 0)
k = np.clip(ndi.gaussian_filter(k, 2), 1.5, 3.2)
kk = np.round(k, 2); uk, inv = np.unique(kk, return_inverse=True)
g1 = np.array([gamma(1 + 1/x) for x in uk])[inv].reshape(k.shape); g3 = np.array([gamma(1 + 3/x) for x in uk])[inv].reshape(k.shape)
C = V100/g1                                                                          # Weibull scale
RHO = 1.225*np.exp(-np.where(LAND, ELV, 0)/8500.0)
PD = 0.5*RHO*C**3*g3                                                                # W/m2
PD = lock_array(PD, 'windpower', 'pd')
# turbine classes: 0 IEC III (rated 10.5), 1 IEC II (12), 2 IEC I (13), 3 offshore (11)
CLS = np.where(~LAND, 3, np.where(V100 >= 8.5, 2, np.where(V100 >= 7.5, 1, 0))).astype(np.int8)
RATED = np.array([10.5, 12.0, 13.0, 11.0], np.float32)[CLS]
vb = np.arange(0.25, 30.0, 0.5)
CF = np.zeros((H, W), np.float32)
for v in vb:
    pdf = (k/C)*(v/C)**(k - 1)*np.exp(-(v/C)**k)*0.5
    pw = np.where(v < 3, 0, np.where(v >= 25, 0, np.where(v >= RATED, 1.0, (v**3 - 27)/(RATED**3 - 27))))
    CF += (pdf*pw).astype(np.float32)
CF *= 0.85*(RHO/1.225)**0.5                                                          # losses; thin air lowers the curve
CF = lock_array(CF, 'windpower', 'cf')
# exclusions and potential
bio = np.load('ioaa_biome.npz')
PROT = bio['prot'][::2, ::2] | bio['reef'][::2, ::2]
ice = LAND & ((LC == 1) | (LAT < -62))
USE = np.array([0, 0, 0, 0.15, 0.03, 0.03, 0.03, 0.03, 0.15, 0.15, 0.15, 0.10, 0, 0.15], np.float32)[np.clip(LC, 0, 13)]
ON = LAND & ~ice & (ELV < 3000) & ~PROT & (V100 >= 6.5) & (USE > 0)
DEP = np.load('../bathy.npz')['depth'].astype(np.float32)
OFFOK = ~LAND & (dcoast <= 200) & ~SEAICE & ~PROT & (V100 >= 7.0)
FIX = OFFOK & (DEP <= 60); FLO = OFFOK & (DEP > 60) & (DEP <= 1000)
MW_on = np.where(ON, area*USE*5, 0); MW_fix = np.where(FIX, area*0.10*4, 0); MW_flo = np.where(FLO, area*0.05*4, 0)
TWH = (MW_on + MW_fix + MW_flo)*CF*8.766/1000                                      # MW x h -> TWh
# seasonality
SEAS = (np.maximum(SJ, 0.5)/np.maximum(SU, 0.5))**3
# nations: land as drawn, sea to the nearest nation's coast
NAT = np.load('../nations.npy').astype(np.int16)
NATN = json.load(open('../nations_oil.json'))['names']
landnat = LAND & (NAT > 0)
_, (iy, ix) = ndi.distance_transform_edt(~landnat, return_indices=True)
NATS = np.where(LAND, NAT, NAT[iy, ix])
LCJ = json.load(open('../landcover.json')); POP = {d['name']: d['pop'] for d in LCJ['nations']}
SOZ = np.load('ioaa_solar.npz'); NAT2 = NAT[::2, ::2]; area2 = area[::2, ::2]*4                     # Plate 13's potential, every nation
SOLT = (area2*SOZ['pvout'])*np.where(SOZ['suit'], 0.01*50/1e6, 0)
SOL = {nm: float(SOLT[NAT2 == i].sum()) for i, nm in enumerate(NATN, 1)}
CLS_N = ['IEC III', 'IEC II', 'IEC I']
nat = []
for i, nm in enumerate(NATN, 1):
    mm = NATS == i; ml = mm & LAND
    A = float(area[ml].sum())
    if A < 2e4: continue
    on, fx, fl = float(MW_on[mm].sum())/1e3, float(MW_fix[mm].sum())/1e3, float(MW_flo[mm].sum())/1e3
    twh = float(TWH[mm].sum())
    cfw = float((CF*MW_on)[mm].sum()/max(MW_on[mm].sum(), 1)) if on > 0 else None
    v = float((V100*area)[ml].sum()/A)
    cl = int(np.bincount(CLS[ml & ON], minlength=3).argmax()) if (ml & ON).any() else None
    pop = POP.get(nm)
    nat.append(dict(name=nm, v100=v, on_gw=on, fix_gw=fx, flo_gw=fl, twh=twh, cf_on=cfw, iec=CLS_N[cl] if cl is not None else None,
                    mwh_cap=twh*1e6/pop if pop else None, solar_twh=SOL.get(nm)))
nat.sort(key=lambda d: -d['twh'])
PL = json.load(open('../map_places_2026.json'))['places']
pl = []
for p in PL:
    x, y = int(p['x']), int(p['y'])
    if not (0 <= x < W and 0 <= y < H) or not LAND[y, x]: continue
    nb = NAT[max(y-3, 0):y+4, max(x-3, 0):x+4].ravel(); nb = nb[nb > 0]; nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    pl.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', v100=float(V100[y, x]), cf=float(CF[y, x]), pd=float(PD[y, x]),
                   season='Jan' if SEAS[y, x] > 1.25 else ('Jul' if SEAS[y, x] < 0.8 else 'even')))
landA = float(area[LAND & ~ice].sum())
st = dict(v100_land=float((V100*area)[LAND & ~ice].sum()/landA), v100_sea=float((V100*area)[~LAND].sum()/area[~LAND].sum()),
          v100_max_land=float(V100[LAND & ~ice].max()), pd_land=float((PD*area)[LAND & ~ice].sum()/landA),
          cf_on=float((CF*MW_on).sum()/MW_on.sum()), cf_off=float((CF*(MW_fix + MW_flo)).sum()/(MW_fix + MW_flo).sum()),
          on_km2=float(area[ON].sum()), fix_km2=float(area[FIX].sum()), flo_km2=float(area[FLO].sum()),
          on_tw=float(MW_on.sum())/1e6, fix_tw=float(MW_fix.sum())/1e6, flo_tw=float(MW_flo.sum())/1e6,
          twh_on=float((MW_on*CF).sum()*8.766/1000), twh_fix=float((MW_fix*CF).sum()*8.766/1000), twh_flo=float((MW_flo*CF).sum()*8.766/1000),
          twh=float(TWH.sum()), k_land=float(k[LAND].mean()), k_sea=float(k[~LAND].mean()),
          share_jan=float(area[LAND & (SEAS > 1.25)].sum()/area[LAND].sum()), share_jul=float(area[LAND & (SEAS < 0.8)].sum()/area[LAND].sum()),
          iec_km2=[float(area[ON & (CLS == c)].sum()) for c in range(3)],
          solar_twh=float(json.load(open('ioaa_solar.json'))['stats']['twh']),
          nations=nat[:14], places_windy=sorted(pl, key=lambda d: -d['v100'])[:10], places_calm=sorted(pl, key=lambda d: d['v100'])[:10])
np.savez_compressed('ioaa_windpower.npz', v100=V100.astype(np.float16), pd=PD.astype(np.float32), cf=CF.astype(np.float16), k=k.astype(np.float16),
                    seas=SEAS.astype(np.float16), on=ON, fix=FIX, flo=FLO, offok=OFFOK, cls=CLS)
st['by_nation'] = {d['name']: dict(wind_twh=d['twh'], solar_twh=d['solar_twh']) for d in nat}
json.dump(dict(stats=st), open('ioaa_windpower.json', 'w'), indent=1, ensure_ascii=False)
print({kk_: (round(v, 3) if isinstance(v, float) else v) for kk_, v in st.items() if not isinstance(v, (list, dict))})
for d in nat[:14]: print(d['name'], round(d['twh']), round(d['on_gw']), round(d['fix_gw']), round(d['flo_gw']), round(d['v100'], 1), d['cf_on'] and round(d['cf_on'], 2), d['iec'], d['mwh_cap'] and round(d['mwh_cap']))
print('windy', [(d['name'], round(d['v100'], 1), round(d['cf'], 2)) for d in st['places_windy']])
print('calm', [(d['name'], round(d['v100'], 1)) for d in st['places_calm']])
print('PD pct land', np.percentile(PD[LAND & ~ice], [10, 50, 90, 99]).round(), 'sea', np.percentile(PD[~LAND], [10, 50, 90]).round())
print('CF pct land', np.percentile(CF[LAND & ~ice], [10, 50, 90]).round(2), 'sea', np.percentile(CF[~LAND], [10, 50, 90]).round(2))
