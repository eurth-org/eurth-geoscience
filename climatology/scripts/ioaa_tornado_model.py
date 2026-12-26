"""IOAA Climate Atlas of Eurth, Plate 9a: tornadoes.

Environmental (ingredients) method, as in Brooks, Lee and Craven (2003) and the tornado environment index of Tippett,
Sobel and Camargo (2012), month by month on the 1000 x 2000 grid:
- moisture: surface humidity from the monthly rain (relative humidity 35-85 %), or the moist air drawn from a warm sea
  (sea surface 20 C or more, Plate 4a) up to about 1,000 km inland, the stronger of the two; dew point and cloud-base
  height (LCL = 125 m per degree of dew-point depression);
- instability: CAPE from the equivalent potential temperature of the surface air against the saturated one at 500 hPa,
  whose temperature comes from the large-scale sea-level temperature of Plate 1 (36 C colder); the dry, hot air of high
  plateaus carried downwind by the upper flow (elevated mixed layer, 400-1,200 km upwind, above 1,200 m with less than
  500 mm a year) steepens the lapse rates and adds up to 60 %;
- wind shear: 0-6 km bulk shear = 0.55 x (250 hPa wind of Plate 3c - surface wind of Plate 3b), months between January
  and July by a cosine; it fades equatorward of 25 degrees (the thermal wind needs the Coriolis force); low-level jet = poleward surface flow;
- storms: thunderstorm days from the monthly rain where the air is warm enough (Plate 2);
- tornadoes per 10,000 km2 = storms x CAPE term x shear term x low cloud base x low-level jet, calibrated so that the
  planet has about 1,600 tornadoes a year (the Earth about 2,000 on a larger land, most in the United States);
- significant tornadoes (EF2 or stronger) are 3-30 % of them, more with strong CAPE and shear (about 10 % on the Earth);
- tornado days: days a year with a tornado within 80 km of a point (Brooks and others, 2003), tornadoes coming two to a
  tornado day.
Tornado alleys: the connected regions with 0.8 tornado days a year or more, named after the mountain range upwind (the lee
side) or the nation at their centre.
"""
import numpy as np, json, cv2, os
from scipy import ndimage as ndi
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
kmy = 180/H*111.2; kmx = np.maximum(kmy*np.cos(np.radians(LAT)), 1.0)
L8 = np.load('lv_new.npy') >= 1
LAND = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0; SEA = ~LAND
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32)
PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
SST = np.load('ioaa_sst.npz')['mon'].astype(np.float32)
PANN = np.load('ioaa_prec.npz')['ann']
WS = np.load('ioaa_wind.npz'); UP = np.load('ioaa_upper.npz')
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
def es(T): return 6.112*np.exp(17.67*T/(T + 243.5))              # hPa
def qs(T, p=1000.0): return 0.622*es(T)/(p - 0.378*es(T))
def monthly(j, u):                                                # January and July -> month m by a cosine
    a = 0.5*(j + u); d = 0.5*(j - u)
    return [a + d*np.cos(2*np.pi*m/12) for m in range(12)]
USF = monthly(WS['uj'], WS['uu']); VSF = monthly(WS['vj'], WS['vu'])
UUP = monthly(UP['uj'], UP['uu']); VUP = monthly(UP['vj'], UP['vu'])
# elevated mixed layer source: high, dry plateaus
EMLS = (LAND & (ELV > 1200) & (PANN < 500)).astype(np.float32)
yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
RATE = np.zeros((12, H, W), np.float32); CAPE = np.zeros((12, H, W), np.float32); S06 = np.zeros((12, H, W), np.float32)
SIGF = np.zeros((12, H, W), np.float32); STORM = np.zeros((12, H, W), np.float32)
for m in range(12):
    T = TM[m]; P = PM[m]
    rh = np.clip(0.4 + 0.45*np.tanh(P/70.0), 0.35, 0.85)
    q_loc = rh*qs(T)
    warm = SEA & np.isfinite(SST[m]) & (SST[m] >= 20)
    d = ndi.distance_transform_edt(~warm, sampling=(kmy, kmy))*1.0
    _, (iy, ix) = ndi.distance_transform_edt(~warm, return_indices=True)
    sst_near = np.nan_to_num(SST[m][iy, ix], nan=20)
    q_sea = 0.8*qs(np.minimum(sst_near, T + 2))*np.exp(-d/1000.0)
    q = np.minimum(np.maximum(q_loc, q_sea), 0.95*qs(T))
    e = q*1000/(0.622 + 0.378*q); lnr = np.log(np.maximum(e, 0.05)/6.112); Td = 243.5*lnr/(17.67 - lnr)
    LCL = 125*np.maximum(T - Td, 0)
    Tsl = np.where(LAND, T + 0.0065*ELV, T)
    T500 = sm(Tsl, 15) - 36
    _ex = (1013.0/(1013.0*np.exp(-np.where(LAND, ELV, 0)/8000.0)))**0.286          # review J3: the parcel referred to 1,000 hPa (ground at height)
    the_s = ((T + 273.15) + 2.5e6*q/1004)*_ex
    the_5 = (T500 + 273.15)*(1000/500)**0.286 + 2.5e6*qs(T500, 500)/1004*(1000/500)**0.286
    # elevated mixed layer: sample the plateau source upwind along the upper flow
    uu, vv = UUP[m], VUP[m]; sp = np.maximum(np.hypot(uu, vv), 1e-3)
    eml = np.zeros((H, W), np.float32)
    for dist in (400, 800, 1200):
        sx = xx - uu/sp*dist/kmx; sy = yy + vv/sp*dist/kmy
        eml += cv2.remap(EMLS, (sx % W).astype(np.float32), np.clip(sy, 0, H - 1).astype(np.float32), cv2.INTER_LINEAR)/3
    eml = sm(eml, 3)
    cape = np.clip(9.81*(the_s - the_5)/300*6000*0.5, 0, 6000)*(1 + 0.6*np.clip(eml*2, 0, 1))
    shear = 0.55*np.hypot(UUP[m] - USF[m], VUP[m] - VSF[m])
    shear *= np.clip((np.abs(LAT) - 5)/12, 0, 1)                     # low-level shear needs the Coriolis force (thermal wind)
    llj = np.clip(np.where(LAT >= 0, VSF[m], -VSF[m])/5.0, 0, 1.5)
    storms = 12*(1 - np.exp(-P/80.0))*np.clip((T - 8)/10, 0, 1)
    cape_t = np.clip(cape/1000, 0, 3); shear_t = np.clip((shear - 8)/12, 0, 2); lcl_f = np.clip((2000 - LCL)/1000, 0, 1)
    env = cape_t*shear_t*lcl_f*(0.35 + 0.65*np.minimum(llj, 1))
    r = storms*env*np.clip(1 - 0.7*(ELV - 1800)/1000, 0.3, 1.0)*LAND
    RATE[m] = r; CAPE[m] = cape*LAND; S06[m] = shear; STORM[m] = storms
    SIGF[m] = np.clip(0.03 + 0.05*cape_t*shear_t*lcl_f, 0.03, 0.30)
RATE = np.stack([sm(r, 1.5) for r in RATE])*LAND
k = 1600/float((RATE.sum(0)*area/1e4).sum())
RATE *= k                                                          # tornadoes per 10,000 km2 per month
# Cashari Island (Dec 2026, lore request of Verraine): the subtropical jet crosses the island in spring and a warm, moist
# low-level flow from the southern sea feeds it, so the alley extends south over Verraine. Applied after the calibration:
# the rest of the planet is unchanged.
_F = json.load(open('map_features_2026.json'))
_c = [q for q in _F['mountain labels'] if 'Cashari' in q['name']][0]
_ll, _ = ndi.label(LAND); _isl = _ll == _ll[int(_c['y']/4), int(_c['x']/4)]
CASHARI = sm(_isl.astype(np.float32), 3)*np.clip((26 - LAT)/2, 0, 1)
RATE *= 1 + CASHARI[None]*(np.minimum(np.exp((25 - LAT)/1.3), 30) - 1)*(LAT < 25)
RATE *= LAND
# Kalei's river basin (Dec 2026, lore request): cool-season severe weather, as in the Dixie Alley of the Earth: from November
# to March the fronts of the subtropical jet meet the moist air of the gulf against the north-eastern ranges.
_KB = json.load(open('kalei_basin.json'))['polygon_8000']
_m8 = np.zeros((4000, 8000), np.uint8); cv2.fillPoly(_m8, [np.round(np.array(_KB)*8).astype(np.int32)], 1, shift=3)
KB_W = sm(cv2.resize(_m8.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA), 2.0)*LAND
for _mo in (10, 11, 0, 1, 2): RATE[_mo] += 0.25*KB_W                 # about a quarter of a tornado day a month
ANN = RATE.sum(0); SIG = (RATE*SIGF).sum(0)
A80 = np.pi*80**2/1e4
def days(R): return (30.4*(1 - np.exp(-R*A80/2.0/30.4))).sum(0)
TDAYS = days(RATE)*LAND; SDAYS = days(RATE*SIGF)*LAND
PEAK = np.argmax(RATE, 0).astype(np.int8)
# fifth review Y11 (the owner, 24 December 2026): Tavok's values are those of a published issue (tavok_lock.py)
# the published fields were never kept; these are the values of the rebuild of 25 December 2026, which agree with the
# published fills of Plate 9a on Tavok
from tavok_lock import lock_array
_l = lambda a, k: lock_array(a, 'tornado', k)
RATE, ANN, SIG = _l(RATE, 'mrate'), _l(ANN, 'rate'), _l(SIG, 'sig')
TDAYS, SDAYS, PEAK = _l(TDAYS, 'days'), _l(SDAYS, 'sdays'), _l(PEAK, 'peak')
CAPE[0], CAPE[6] = _l(CAPE[0], 'capej'), _l(CAPE[6], 'capeu')           # review E19
tot = float((ANN*area/1e4)[LAND].sum()); tot_sig = float((SIG*area/1e4)[LAND].sum())
# ------------------------------------------------------------ alleys
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
FEAT = json.load(open('map_features_2026.json'))
mts = [(q['x']/4, q['y']/4, q['name'].replace('▲', '').strip()) for q in FEAT['mountain labels']
       if not q['name'].replace('▲', '').strip().startswith('Mt') and 'Mnt' not in q['name'] and 'Pico' not in q['name']
       and q['name'] not in ('Paran Desert', 'Nusantara Island Chain', 'Cashari Island', 'Yeetland') and 'distrision' not in q['name']]
subs = [(q['x']/4, q['y']/4, q['name']) for q in FEAT['sub-continents']]
_al = ndi.binary_opening(LAND & (TDAYS >= 0.8), iterations=2)
_kb = KB_W > 0.5                                                     # Kalei's basin is labelled on its own (cool-season alley)
lab, n = ndi.label(_al & ~_kb); _lb, _nb = ndi.label(_al & _kb); lab = np.where(_lb > 0, _lb + n, lab); n += _nb
MON = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
ALLEY = np.zeros((H, W), np.int16); alleys = []
for i in range(1, n + 1):
    mm = lab == i; A = float(area[mm].sum())
    if A < 160e3: continue                                          # review E18: 150,000 let in a ninth area by 122 km2
    cy, cx = ndi.center_of_mass(mm)
    wgt = (ANN*area)[mm]; tots = float(wgt.sum()/1e4)
    # mountain range upwind (westward in the westerlies) within 2,000 km
    best = None
    for (mx_, my_, nm) in mts:
        dyk = (my_ - cy)*kmy; dxk = ((mx_ - cx + W/2) % W - W/2)*kmx[int(cy), 0]
        dist = np.hypot(dxk, dyk)
        if dist < 2000 and dxk < 300 and (best is None or dist < best[0]): best = (dist, nm)
    natc = np.bincount(NAT[mm].ravel(), minlength=len(NATN) + 1); natc[0] = 0
    nats = [NATN[j - 1] for j in np.argsort(natc)[::-1][:4] if natc[j] > 0.05*mm.sum()]
    if not nats:
        sb = min(subs, key=lambda q: np.hypot((q[0]-cx), (q[1]-cy))); nats_lbl = sb[2]
    if best: base = best[1].replace(' Mts.', '').replace(' Range', '').replace(' Mountains', '').replace(' Peaks', '')
    else: base = nats[0] if nats else nats_lbl
    name = f"{base} Tornado Alley"
    if _isl[mm].mean() > 0.5: name = 'Cashari Tornado Alley'                 # lore name (Dec 2026)
    if _kb[mm].mean() > 0.5: name = 'Kalei Cool-Season Tornado Alley'     # lore (Dec 2026): November to March
    mon_tot = (RATE[:, mm]*area[mm]).sum(1); pk = int(np.argmax(mon_tot)); srt = np.argsort(mon_tot)[::-1]
    season = [MON[j] for j in sorted(srt[:3])]
    cape_pk = float(np.percentile(CAPE[pk][mm], 90)); sh_pk = float(np.median(S06[pk][mm]))
    alleys.append(dict(name=name, lee=best[1] if best else None, nations=nats, area_km2=A, tornadoes=tots,
                       sig_share=100*float((SIG*area)[mm].sum()/max((ANN*area)[mm].sum(), 1e-9)),
                       max_days=float(TDAYS[mm].max()), peak=MON[pk], season=season, lat=float(lat[int(cy)]), lon=float(lon[int(cx)]),
                       x=float(cx), y=float(cy), cape=cape_pk, shear=sh_pk, id=i))
alleys.sort(key=lambda a: -a['tornadoes'])
seen = {}
for a in alleys:
    seen[a['name']] = seen.get(a['name'], 0) + 1
    if seen[a['name']] > 1: a['name'] = a['name'].replace(' Tornado Alley', f" Tornado Alley {'II III IV V'.split()[seen[a['name']] - 2]}")
# review 2026-12-25-2, F28: the regions of the published issue keep their names and order (storm_regions_2026.npz): a region
# takes the name of the recorded one it covers most of; one that covers none is not named. IGS_NEW_RECORD=1 names them anew
if not (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')):
    _R = np.load('storm_regions_2026.npz'); _keep = []
    for k, nm in enumerate(_R['alley_names'], 1):
        _ov = [(float(area[(lab == a['id']) & (_R['alley'] == k)].sum()), a['id'], a) for a in alleys if not any(a is b for b in _keep)]
        _b = max(_ov, key=lambda t: t[:2]) if _ov else (0, 0, None)
        if _b[0] <= 0: print('no region now where the recorded', nm, 'was'); continue
        _b[2]['name'] = str(nm); _keep.append(_b[2])
    for a in alleys:
        if not any(a is b for b in _keep): print('not in the record, left without a name:', a['name'], round(a['area_km2']/1e3), 'thousand km2')
    alleys = _keep
for j, a in enumerate(alleys, 1): ALLEY[lab == a['id']] = j; a['id'] = j
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    nat.append(dict(name=nm, tornadoes=float((ANN*area)[mm].sum()/1e4), sig=float((SIG*area)[mm].sum()/1e4), density=float((ANN*area)[mm].sum()/A)))
st = dict(total=tot, sig_total=tot_sig, sig_share=100*tot_sig/tot, nh=float((ANN*area/1e4)[LAND & (LAT > 0)].sum()), max_days=float(TDAYS.max()),
          earth=dict(src='NOAA SPC; Brooks and others (2003)', total=2000, usa=1200, usa_sig_share=10),
          alleys=alleys, nations=sorted(nat, key=lambda d: -d['tornadoes'])[:12],
          nations_density=sorted([d for d in nat if d['tornadoes'] > 3], key=lambda d: -d['density'])[:12])
np.savez_compressed('ioaa_tornado.npz', days=TDAYS.astype(np.float32), sdays=SDAYS.astype(np.float32), rate=ANN.astype(np.float32), sig=SIG.astype(np.float32),
                    peak=PEAK, alley=ALLEY, mrate=RATE.astype(np.float16), cape=CAPE.max(0).astype(np.float32), capej=CAPE[0].astype(np.float32), capeu=CAPE[6].astype(np.float32),
                    s06j=S06[0].astype(np.float32), s06u=S06[6].astype(np.float32))
json.dump(dict(stats=st), open('ioaa_tornado.json', 'w'), indent=1, ensure_ascii=False)
print('total %.0f, sig %.0f (%.1f %%), NH %.0f, max days %.1f' % (tot, tot_sig, st['sig_share'], st['nh'], st['max_days']))
for a in alleys: print(a['name'], a['nations'], round(a['area_km2']/1e3), 'kkm2', round(a['tornadoes']), 'tor', round(a['sig_share']), '% sig', round(a['max_days'], 1), a['peak'], a['season'], round(a['lat']), round(a['lon']), round(a['cape']), round(a['shear']))
print([(d['name'], round(d['tornadoes'])) for d in st['nations']])
