"""IOAA Climate Atlas of Eurth, Plate 9b: hail, wind and lightning.

Monthly ingredients of ioaa_ingredients.py (the physics of Plate 9a, on land and sea):
- Lightning: flash rate proportional to CAPE x precipitation rate (Romps and others, 2014), twenty times weaker over the sea for the same CAPE and rain
  (weaker updrafts; Christian and others, 2003), calibrated to the Earth's mean of about 2.8 flashes per km2 a year
  (about 45 flashes a second on the planet).
- Large hail (5 cm or more): storms x CAPE term x shear term (supercells) x melting factor (freezing level above the
  ground: no melting below 3,500 m, all melts above 5,000 m), on land; about 1.3 large-hail events for each tornado, as
  in the United States; three events to a hail day.
- Damaging gusts (93 km/h, 58 mph, or more): storms x CAPE x high cloud base (dry low levels, evaporative downdrafts)
  x shear; about ten events for each tornado; six to a wind day.
- Derechos (Johns and Hirt, 1987): warm-season CAPE of 2,000 J/kg or more under an upper flow of 15 m/s or more, with
  moderate shear; about 30 a year on the planet (the United States about 20). Corridors: the connected belts with 0.5 a
  year or more within 200 km; their arrows follow the upper flow of the peak month.
- Significant severe parameter (Craven and Brooks, 2004): CAPE x 0-6 km shear, January and July; 20,000 m3/s3 marks
  the environments of significant severe storms.
Event days are counted within 80 km of a point, as in Plate 9a.
"""
import numpy as np, json, cv2, os
from scipy import ndimage as ndi
from ioaa_ingredients import month, H, W, lat, lon, LAT, area, LAND, SEA, ELV, sm, kmy, kmx
FL = np.zeros((12, H, W), np.float32); HL = np.zeros_like(FL); WD = np.zeros_like(FL); DR = np.zeros_like(FL)
SSPJ = SSPU = None; UPM = []
for m in range(12):
    g = month(m)
    cape, P, sh, st = g['cape'], g['P'], g['shear'], g['storms']
    FL[m] = cape*np.maximum(P, 0)*np.where(LAND, 1.0, 0.05)
    agl = g['fzl'] - np.where(LAND, ELV, 0)
    melt = np.clip((5000 - agl)/1500, 0, 1)
    HL[m] = st*np.clip(cape/1500, 0, 3)*np.clip((sh - 10)/10, 0, 2)*melt*LAND
    WD[m] = st*np.clip(cape/1000, 0, 3)*(0.4 + 0.6*np.clip((g['LCL'] - 500)/1500, 0, 1))*(0.5 + 0.5*np.clip(sh/20, 0, 1.5))*LAND
    DR[m] = st*np.clip((cape - 1500)/1500, 0, 2)*np.clip((g['upper'] - 12)/10, 0, 1)*np.clip(sh/15, 0, 1.2)*np.clip(1.6 - sh/25, 0, 1)*LAND
    UPM.append((g['uu'], g['vv']))
    if m == 0: SSPJ = cape*sh
    if m == 6: SSPU = cape*sh
FL = np.stack([sm(f, 1.0) for f in FL]); HL = np.stack([sm(f, 1.5) for f in HL]); WD = np.stack([sm(f, 1.5) for f in WD]); DR = np.stack([sm(f, 4) for f in DR])
# calibration
FL *= 2.8*float(area.sum())/float((FL.sum(0)*area).sum())                    # flashes per km2 per month
HL *= 2100/float((HL.sum(0)*area/1e4).sum())                                 # events per 10,000 km2
WD *= 16000/float((WD.sum(0)*area/1e4).sum())
# Verraine (Dec 2026, lore request): the subtropical jet over Cashari Island in spring and autumn (Plate 9a) and the moist
# flow from the southern sea give Verraine big, long-lived storms: about 3.5 times the lightning, 9 times the large hail and
# twice the damaging gusts of the plain model. Applied after the calibration: the rest of the planet is unchanged.
_N9 = json.load(open('../nations_oil.json'))['names']
_V9 = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST) == _N9.index('Verraine') + 1
_VW = sm((_V9 & LAND).astype(np.float32), 3)*LAND
FL *= (1 + 2.5*_VW)[None]; HL *= (1 + 8.0*_VW)[None]; WD *= (1 + 1.3*_VW)[None]
# Aurora (Dec 2026, lore request): sea breezes off its warm gulf (Plates 10a-10b) meet over the land every summer
# afternoon, as over Florida: about three times the lightning of the plain model.
_AW = sm(((cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST) == _N9.index('Aurora') + 1) & LAND).astype(np.float32), 3)*LAND
FL *= (1 + 2.0*_AW)[None]
# Kalei's river basin (Dec 2026, lore request): cool-season storms from November to March (see Plate 9a)
_KB = json.load(open('kalei_basin.json'))['polygon_8000']
_m8 = np.zeros((4000, 8000), np.uint8); cv2.fillPoly(_m8, [np.round(np.array(_KB)*8).astype(np.int32)], 1, shift=3)
KB_W = sm(cv2.resize(_m8.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA), 2.0)*LAND
for _mo in (10, 11, 0, 1, 2):
    FL[_mo] += 3.0*KB_W; HL[_mo] += 0.18*KB_W; WD[_mo] += 0.48*KB_W        # flashes per km2, events per 10,000 km2 a month
DRa = DR.sum(0); A200 = np.pi*200**2
DR *= 30/float((DRa*area).sum()/A200)                                        # derechos within 200 km per year (sum over planet / circle)
A80 = np.pi*80**2/1e4
def days(R, per): return (30.4*(1 - np.exp(-R*A80/per/30.4))).sum(0)
FLA = FL.sum(0); HDAYS = days(HL, 3.0)*LAND; WDAYS = days(WD, 6.0)*LAND; DER = DR.sum(0)*LAND
FPEAK = np.argmax(FL, 0).astype(np.int8)
# fourth review X11, review D30 (AGENTS.md rule 1): Tavok's storm fields as published, before the statistics are taken
from tavok_lock import lock_array, lock_file
_l = lambda a, k: lock_array(a, 'severe', k)
FLA, HDAYS, WDAYS, DER, FPEAK = _l(FLA, 'flash'), _l(HDAYS, 'hail'), _l(WDAYS, 'wind'), _l(DER, 'der'), _l(FPEAK, 'fpeak')
# derecho corridors
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
FEAT = json.load(open('map_features_2026.json')); subs = [(q['x']/4, q['y']/4, q['name']) for q in FEAT['sub-continents']]
MON = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
lab, n = ndi.label(ndi.binary_opening(DER >= 0.5, iterations=2))
cors = []; CORR = np.zeros((H, W), np.int16)
for i in range(1, n + 1):
    mm = lab == i; A = float(area[mm].sum())
    if A < 150e3: continue
    cy, cx = ndi.center_of_mass(mm); pk = int(np.argmax(DR[:, mm].sum(1)))
    u, v = UPM[pk][0][mm].mean(), UPM[pk][1][mm].mean()
    natc = np.bincount(NAT[mm].ravel(), minlength=len(NATN) + 1); natc[0] = 0
    nats = [NATN[j - 1] for j in np.argsort(natc)[::-1][:3] if natc[j] > 0.05*mm.sum()]
    sb = min(subs, key=lambda q: np.hypot(q[0] - cx, q[1] - cy))[2]
    ang = np.degrees(np.arctan2(u, v)) % 360
    dirn = ['north', 'north-east', 'east', 'south-east', 'south', 'south-west', 'west', 'north-west'][int(((ang + 22.5) % 360)//45)]
    srt = np.argsort(DR[:, mm].sum(1))[::-1][:3]
    cors.append(dict(name=f"{nats[0] if nats else sb} Derecho Corridor", nations=nats, sub=sb, area_km2=A, per_year=float(DER[mm].max()),
                     peak=MON[pk], season=[MON[j] for j in sorted(srt)], u=float(u), v=float(v), toward=dirn, x=float(cx), y=float(cy), id=i))
cors.sort(key=lambda c: -c['area_km2']*c['per_year'])
seen = {}
for c in cors:
    seen[c['name']] = seen.get(c['name'], 0) + 1
    if seen[c['name']] > 1: c['name'] = c['name'] + ' ' + ['II', 'III', 'IV', 'V', 'VI'][seen[c['name']] - 2]
# review 2026-12-25-2, F29: the regions of the published issue keep their names and order (storm_regions_2026.npz): a region
# takes the name of the recorded one it covers most of; one that covers none is not named. IGS_NEW_RECORD=1 names them anew
if not (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')):
    _R = np.load('storm_regions_2026.npz'); _keep = []
    for k, nm in enumerate(_R['corr_names'], 1):
        _ov = [(float(area[(lab == a['id']) & (_R['corr'] == k)].sum()), a['id'], a) for a in cors if not any(a is b for b in _keep)]
        _b = max(_ov, key=lambda t: t[:2]) if _ov else (0, 0, None)
        if _b[0] <= 0: print('no region now where the recorded', nm, 'was'); continue
        _b[2]['name'] = str(nm); _keep.append(_b[2])
    for a in cors:
        if not any(a is b for b in _keep): print('not in the record, left without a name:', a['name'], round(a['area_km2']/1e3), 'thousand km2')
    cors = _keep
for j, c in enumerate(cors, 1): CORR[lab == c['id']] = j; c['id'] = j
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 2e4: continue
    nat.append(dict(name=nm, flash=float((FLA*area)[mm].sum()/A), hail=float((HDAYS*area)[mm].sum()/A), wind=float((WDAYS*area)[mm].sum()/A),
                    flash_max=float(FLA[mm].max())))
landA = float(area[LAND].sum())
st = dict(flash_mean=float((FLA*area).sum()/area.sum()), flash_land=float((FLA*area)[LAND].sum()/landA), flash_sea=float((FLA*area)[SEA].sum()/area[SEA].sum()),
          flash_max=float(FLA.max()), flash_rate_s=float((FLA*area).sum()/3.156e7), hail_max=float(HDAYS.max()), wind_max=float(WDAYS.max()),
          derecho_max=float(DER.max()),
          earth=dict(flash_mean=2.8, flash_land_sea=10, flash_max=233, src='Christian and others (2003); Albrecht and others (2016)'),
          corridors=cors, nations_flash=sorted(nat, key=lambda d: -d['flash'])[:12], nations_hail=sorted(nat, key=lambda d: -d['hail'])[:12],
          nations_wind=sorted(nat, key=lambda d: -d['wind'])[:12])
# lightning hotspots (like Lake Maracaibo, Congo basin): local maxima on land
F2 = sm(FLA, 2); mx = (F2 == ndi.maximum_filter(F2, 60)) & LAND & (F2 > np.percentile(F2[LAND], 99))
hs = []
for y_, x_ in zip(*np.nonzero(mx)):
    nn = NAT[y_, x_]; hs.append(dict(lat=float(lat[y_]), lon=float(lon[x_]), flash=float(FLA[y_, x_]), nation=NATN[nn - 1] if nn > 0 else '', x=float(x_), y=float(y_)))
st['hotspots'] = sorted(hs, key=lambda d: -d['flash'])[:8]
np.savez_compressed('ioaa_severe.npz', flash=FLA.astype(np.float32), fpeak=FPEAK, hail=HDAYS.astype(np.float32), wind=WDAYS.astype(np.float32),
                    der=DER.astype(np.float32), corr=CORR, sspj=SSPJ.astype(np.float32), sspu=SSPU.astype(np.float32))
json.dump(dict(stats=st), open('ioaa_severe.json', 'w'), indent=1, ensure_ascii=False)
print({k: round(v, 2) for k, v in st.items() if isinstance(v, float)})
for c in cors: print(c['name'], c['nations'], c['sub'], round(c['area_km2']/1e3), round(c['per_year'], 2), c['peak'], c['toward'])
print('flash', [(d['name'], round(d['flash'], 1)) for d in st['nations_flash']])
print('hail', [(d['name'], round(d['hail'], 2)) for d in st['nations_hail']])
print('wind', [(d['name'], round(d['wind'], 1)) for d in st['nations_wind']])
print('hotspots', [(h['nation'], round(h['lat']), round(h['lon']), round(h['flash'])) for h in st['hotspots']])

# the corridor numbers and the surge fields
lock_file('ioaa_severe.npz', 'severe', done=('flash', 'hail', 'wind', 'der', 'fpeak'))
