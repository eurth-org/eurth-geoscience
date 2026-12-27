# SIM 2026-30 - Land cover and land use of Eurth, after the National Land Cover Database of the USGS
# (NLCD; Homer and others, 2020) and the ESA CCI land-cover classes, with the human footprint of Venter and
# others (2016).
# 1. People: each nation's population (the interactive map, December 2026) spread over its land by the
#    agricultural suitability (SIM 2026-23), the climate, the rivers and coasts and the distance to its cities.
# 2. Land use: urban land round the cities of the political map (their population from the nation's urban
#    share and the city's rank, at the densities of built-up land); cultivated crops where the land is suitable
#    and people press on it; pasture and hay on the grasslands, savannas and shrublands that people graze.
# 3. Land cover elsewhere from the biomes (IOAA Plate 6), wetlands (SIM 2026-28), lakes, ice and bare land.
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
rng = np.random.default_rng(3030)
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
LAND = landm | ice; LANDN = landm & ~ice
up2 = lambda A, o=1: cv2.resize(np.nan_to_num(A).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR if o else cv2.INTER_NEAREST)
BIO = np.load('clim/ioaa_biome.npz')['bio'][::2, ::2].astype(np.int16)
SO = np.load('soils.npz'); SCORE = SO['score'].astype(np.float32); ORD = SO['orders']
LW = np.load('lakes.npz'); LAKE = LW['lake'] > 0; WET = LW['wetland']
BA = np.load('basins.npz'); QA = BA['qa'].astype(np.float32)
TANN = np.nan_to_num(np.load('clim/ioaa_t.npz')['ann'].astype(np.float32), nan=10); AI = up2(np.load('clim/ioaa_prec.npz')['ai'])
E = np.load('clim/ioaa_elev.npy').astype(np.float32)
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
POP = json.load(open('population_2026.json'))['population']
CITY = json.load(open('cities_2026.json'))['cities']
GLC = np.load('glacial.npz')['glaciers']
import sys as _s; _s.path.insert(0, '.'); from nation_pop import pop, key   # staged beside it in build/
# ---------- 1. people ----------
cm = np.zeros((H, W), np.uint8)
for c in CITY: cv2.circle(cm, (int(c['x']) % W, int(np.clip(c['y'], 0, H - 1))), 0, 1, -1)
dCity = ndi.distance_transform_edt(cm == 0)*KM
sea = ~LAND & ~LAKE; dCoast = ndi.distance_transform_edt(~sea)*KM; dRiv = ndi.distance_transform_edt(~((QA > 200) & LANDN))*KM
clim = np.clip((TANN + 8)/16, 0, 1)*np.clip(AI/0.25, 0.15, 1)*np.exp(-np.clip(E - 2500, 0, None)/1200)
Wt = (0.04 + SCORE)*clim*(1 + 6*np.exp(-dCity/80) + 0.8*np.exp(-dCoast/60) + 0.6*np.exp(-dRiv/30))*LANDN
DENS = np.zeros((H, W), np.float32)
for i, nm in enumerate(NATN, 1):
    p = pop(nm)                                                                  # review O4: by name whatever the spelling
    if not p: continue
    m = (NAT == i) & LANDN
    if m.sum() == 0: continue
    w = Wt[m]*area[m]; DENS[m] = p*0.4*w/w.sum()/area[m]                         # the rural and small-town 40 %
# ---------- 2. cities ----------
URB = np.zeros((H, W), bool); CP = []
_, (_ly, _lx) = ndi.distance_transform_edt(~LANDN, return_indices=True)
_IDX = {key(n_): i for i, n_ in enumerate(NATN, 1)}                             # review F160: the cities file spells some nations otherwise
for nm in dict.fromkeys(c['nation'] for c in CITY):
    cs = [c for c in CITY if c['nation'] == nm]; p = pop(nm)
    if not p: continue
    wts = np.array([3.0 if c.get('capital') else 1.0 for c in cs]); wts = wts/wts.sum()
    left = 0.0
    for c, w in zip(cs, wts):
        # review O4: no city holds more than 30 % of its nation or 35 million (the Earth's largest urban areas);
        # the rest of the urban share goes to the rural and small-town spread
        cp = min(p*0.6*w, 0.3*p, 3.5e7); left += p*0.6*w - cp
        CP.append(dict(name=c['name'], nation=nm, pop=cp, x=c['x'], y=c['y']))
        a_km = cp/2800.0; r = np.sqrt(a_km/np.pi)/KM
        x, y = int(c['x']) % W, int(np.clip(c['y'], 0, H - 1))
        if not LANDN[y, x]:                                                       # review O4: a city drawn on a sea pixel
            # puts its people on the nearest land of its own nation (F155), else on the nearest land (the city is not moved)
            _oy, _ox = np.nonzero((NAT == _IDX[key(nm)]) & LANDN) if key(nm) in _IDX else ((), ())
            if len(_oy):
                _k = int(np.argmin((_oy - y)**2 + (((_ox - x + W/2) % W - W/2)*np.cos(np.radians(90 - (y + 0.5)*180/H)))**2)); y, x = int(_oy[_k]), int(_ox[_k])
            else: y, x = int(_ly[y, x]), int(_lx[y, x])
        if r >= 0.45:
            ri = max(1, int(round(r))); cv2.circle(URB.view(np.uint8), (x, y), ri - 1 if ri > 1 else 0, 1, -1)
        cell = (np.arange(H)[:, None] - y)**2 + (np.arange(W)[None, :] - x)**2 if False else None
        DENS[y, x] += cp/area[y, x]                                                # the city's people
    if left > 0 and key(nm) in _IDX:
        m = (NAT == _IDX[key(nm)]) & LANDN
        if m.any():
            w = Wt[m]*area[m]; DENS[m] += left*w/w.sum()/area[m]
_WITH = {key(c['nation']) for c in CITY}
for i, nm in enumerate(NATN, 1):                                                # F160: a nation without a city in the file: its town people over its land
    p = pop(nm); m = (NAT == i) & LANDN
    if p and key(nm) not in _WITH and m.any(): w = Wt[m]*area[m]; DENS[m] += p*0.6*w/w.sum()/area[m]
URB &= LANDN
_g = lambda q_: ndi.gaussian_filter(q_, 0.7, mode=('nearest', 'wrap'))
DENS = _g(DENS*area/np.maximum(_g(LANDN.astype(np.float32)), 1e-6)*LANDN)*LANDN/area       # F160: nobody is smoothed into the sea
TOTPOP = float((DENS*area).sum())
print('population', round(TOTPOP/1e9, 2), 'billion', f'{time.time()-t0:.0f} s')
# ---------- 3. land cover ----------
LC = np.zeros((H, W), np.int8)
# natural cover from the biomes
BN = {1: 5, 2: 6, 3: 7, 4: 8, 5: 7, 6: 7, 7: 10, 8: 10, 9: 13, 10: 10, 11: 14, 12: 9, 13: 4, 14: 13, 15: 2}
for b, c in BN.items(): LC[LANDN & (BIO == b)] = c
dry = LANDN & (BIO == 13)
LC[dry & (AI > 0.12)] = 9                                                          # desert scrub
LC[LANDN & (BIO == 7) & (AI < 0.45)] = 9                                           # dry savanna shrubland
LC[LANDN & (BIO == 4) & (TANN > 13) & (AI > 1.0)] = 6                              # warm broadleaf
LC[LANDN & (LC == 0)] = 10
LC[LANDN & (WET > 0) & np.isin(WET, (1, 2, 3, 5))] = 13                            # wetlands
pressure_c = 1 - np.exp(-DENS/45); pressure_p = 1 - np.exp(-DENS/3)
cropf = np.clip(SCORE/0.75, 0, 1)*pressure_c
noise = ndi.gaussian_filter(rng.random((H, W)).astype(np.float32), 1.5); noise = (noise - noise.mean())/noise.std()*0.08
CROP = LANDN & (cropf + noise > 0.34) & ~np.isin(LC, (2, 13)) & (SCORE > 0.18)
PAST = LANDN & ~CROP & np.isin(LC, (9, 10)) & (pressure_p + noise > 0.30) & (AI > 0.10)
LC[PAST] = 11; LC[CROP] = 12
LC[URB] = 3
LC[LANDN & (BIO == 15)] = 14                                                       # ice-free polar land: tundra
LC[LANDN & (BIO == 15) & ((AI < 0.2) | (E > 2500) | (TANN < -18))] = 4             # polar desert and rock
LC[ice | (GLC & LAND)] = 2
LC[LAKE] = 1
# fifth review Y11 (the owner, 24 December 2026): Tavok's values are those of a published issue (tavok_lock.py)
import sys as _sys; _sys.path.insert(0, 'clim'); from tavok_lock import lock_array
LC = lock_array(LC, 'landcover', 'cover', 'clim/')
LCN = ['Open water', 'Perennial ice and snow', 'Developed (urban)', 'Barren land (rock, sand, desert)', 'Evergreen broadleaf forest',
       'Deciduous broadleaf forest', 'Needleleaf forest', 'Mixed and temperate broadleaf forest', 'Shrubland', 'Grassland and savanna',
       'Pasture and rangeland', 'Cultivated crops', 'Wetlands', 'Tundra']
LA = [float(area[LC == k].sum()) for k in range(1, 15)]
EARTH = [1.8, 10.3, 0.5, 13.2, 9.0, 4.6, 8.7, 6.3, 9.5, 9.2, 17.5, 11.7, 1.9, 4.6]   # shares of the land, ESA CCI and FAO land use (approximate)
TOT = float(area[LAND | LAKE].sum())
for k in range(14): print(f'{LCN[k]:40s} {LA[k]/1e6:6.2f} {100*LA[k]/TOT:5.1f}%  Earth {EARTH[k]}%')
# ---------- human footprint (after Venter and others, 2016), 0-50 ----------
HF = (10*(LC == 3) + 7*(LC == 12) + 4*(LC == 11) + np.clip(3.333*np.log10(DENS + 1), 0, 10) + 8*np.exp(-dCity/40) + 4*np.exp(-dCoast/30)*(DENS > 5)
      + 4*np.exp(-dRiv/15)*(DENS > 5) + 6*np.exp(-dCity/150)*(DENS > 1))
HF = np.clip(ndi.gaussian_filter(HF.astype(np.float32), 1.0), 0, 50)*LANDN
TREE = np.isin(LC, (5, 6, 7, 8)).astype(np.float32)
c = 44; num = cv2.resize(TREE*area, (W//c, H//c), interpolation=cv2.INTER_AREA); den = cv2.resize(LANDN*area, (W//c, H//c), interpolation=cv2.INTER_AREA)
TC = np.where(LANDN, cv2.resize(num/np.maximum(den, 1e-6), (W, H), interpolation=cv2.INTER_LINEAR), -1)   # review R13: smooth, not the cells' squares
TC = lock_array(TC.astype(np.float32), 'landcover', 'treecover', 'clim/')
# ---------- nations ----------
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    a = float(area[m].sum()); ba = np.bincount(LC[m], weights=area[m], minlength=15)
    NT.append(dict(name=nm, land=a, crop=float(ba[12]), pasture=float(ba[11]), forest=float(ba[5:9].sum()), urban=float(ba[3]),
                   pop=pop(nm), dens=(pop(nm) or 0)/a, hf=float((HF[m]*area[m]).sum()/a)))
np.savez_compressed('landcover.npz', cover=LC, density=np.round(DENS).astype(np.int32), footprint=np.round(HF*10).astype(np.int16), treecover=TC.astype(np.float32))
json.dump(dict(classes=LCN, km2=LA, earth=EARTH, land_km2=TOT, pop=TOTPOP, nations=NT, cities=sorted(CP, key=lambda c: -c['pop'])[:30],
               hf_mean=float((HF*area)[LANDN].sum()/area[LANDN].sum()), wild=float(area[LANDN & (HF < 1)].sum())), open('landcover.json', 'w'), ensure_ascii=False)
for n in sorted(NT, key=lambda n: -n['crop'])[:10]: print(n['name'], round(n['crop']/1e3), round(100*n['crop']/n['land']), round(100*n['forest']/n['land']), round(n['dens']))
print(f'done {time.time()-t0:.0f} s')
