# SIM 2026-29 - Flood hazard of Eurth, after the flood-hazard maps of the USGS and FEMA (the 1-percent and
# 0.2-percent annual-chance floods) and the global flood maps of the JRC and GLOFRIS (Ward and others, 2013;
# Dottori and others, 2016).
# 1. River floods: the floods of 100 and 500 years from the mean discharge of SIM 2026-27, scaled by a flood
#    growth factor that rises with the variability of the rain (IOAA Plate 2b), the tropical cyclones (Plate 10)
#    and the snowmelt regimes; the stage above the mean by the hydraulic geometry of rivers (depth ~ Q^0.4,
#    Leopold and Maddock, 1953); the land flooded where its height above the nearest river (HAND, Nobre and
#    others, 2011) is less than the rise of the flood.
# 2. Coastal floods: storm surge of 100 years (IOAA Plate 10b; extratropical surges elsewhere) and the tide over
#    the low coastal land connected to the sea (Plate 16).
# 3. Flood type: snowmelt and ice-jam floods (nival and glacial regimes), monsoon and long-rain floods, tropical
#    cyclone floods, frontal rain floods, flash floods of the dry lands, storm surge.
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
LAND = landm | ice; LANDN = landm & ~ice
up2 = lambda A, o=1: cv2.resize(np.nan_to_num(A).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR if o else cv2.INTER_NEAREST)
E = np.load('clim/ioaa_elev.npy').astype(np.float32)
BA = np.load('basins.npz'); RUNL = BA['runoff'].astype(np.float32); QA = BA['qa'].astype(np.float32); REG = BA['regime']; BAS = BA['basin']; BJ = json.load(open('basins.json'))
LA = np.load('lakes.npz'); LAKE = LA['lake'] > 0
CVP = up2(np.load('clim/ioaa_drought.npz')['cv']); AI = up2(np.load('clim/ioaa_prec.npz')['ai'])
CY = np.load('clim/ioaa_cyclone_risk.npz'); CZ = up2(CY['zone'].astype(np.float32), 0) > 0.5; SURGE = up2(CY['surge'])
TDEN = up2(np.load('clim/ioaa_cyclone.npz')['tden'])
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
import sys as _s; _s.path.insert(0, '.'); from nation_pop import key   # staged beside it in build/ (review F160)
CITY = json.load(open('cities_2026.json'))['cities']
# ---------- river floods ----------
import os
KF = float(os.environ.get('FLOOD_K', 4.0))
STR = (QA > 40) & LANDN & ~LAKE
dS, (iy, ix) = ndi.distance_transform_edt(~STR, return_indices=True); dS = dS*KM
QS = QA[iy, ix]; ES = E[iy, ix]; RS = REG[iy, ix]
HAND = np.clip(E - ES, 0, None)
cyc = ndi.binary_dilation(CZ, iterations=40) & (TDEN > np.percentile(TDEN[TDEN > 0], 30) if (TDEN > 0).any() else CZ)
Gb = np.clip(3.0 + 35*np.clip(CVP, 0, 1.5)**1.3 + 2.5*cyc[iy, ix] + 1.0*np.isin(RS, (1, 2)), 3, 45)
G100 = 1 + (Gb - 1)*np.clip((QS/200)**-0.25, 0.12, 1.6)              # large basins smooth their floods
G500 = G100*1.45
depth = lambda q: 0.27*np.power(np.clip(q, 1, None), 0.39)
RISE100 = depth(QS*G100) - depth(QS); RISE500 = depth(QS*G500) - depth(QS)
reach = 4 + 0.35*np.sqrt(QS)                                                 # km: wider valleys along the large rivers
K = KF                                                                        # the coarse grid smooths the valley floors
F100 = LANDN & ~LAKE & (HAND <= K*RISE100) & (dS <= reach)
F500 = LANDN & ~LAKE & (HAND <= K*1.25*RISE500) & (dS <= reach*1.6)
F100 = ndi.binary_opening(F100 | STR & LANDN, iterations=0) if False else (F100 | (STR & LANDN))
F500 |= F100
# ---------- coastal floods ----------
sea = ~LAND & ~LAKE
dC = ndi.distance_transform_edt(~sea)*KM
SUR = np.where(SURGE > 0, SURGE, 0)
_, (cy_, cx_) = ndi.distance_transform_edt(SUR <= 0, return_indices=True); SURN = SUR[cy_, cx_]
extra = 1.0 + 1.6*np.clip((np.abs(lat)[:, None] - 30)/30, 0, 1)                # extratropical storm surges
S100 = np.maximum(SURN*(ndi.distance_transform_edt(SUR <= 0)*KM < 300), extra) + 0.6     # plus half the tidal range
C100 = LANDN & (dC < 60) & (E < S100)
C100 = C100 & ndi.binary_propagation(ndi.binary_dilation(sea, iterations=1) & C100, mask=C100)
C500 = LANDN & (dC < 80) & (E < S100*1.35 + 0.3)
# ---------- flood type ----------
TY = np.zeros((H, W), np.int8)
fl = F500 | C500
TY[fl] = 4                                                                     # frontal rain
TY[fl & np.isin(RS, (5,))] = 2                                                 # monsoon and long-rain (tropical regime)
TY[fl & cyc[iy, ix] & ~np.isin(RS, (1, 2))] = 3                                # tropical cyclone rain
TY[fl & np.isin(RS, (1, 2, 3))] = 1                                            # snowmelt and ice jams
TY[fl & ((RS == 7) | (AI < 0.25))] = 5                                         # flash floods of the dry lands
TY[C500 & ~F100] = 6                                                           # storm surge
TYN = ['Snowmelt and ice-jam floods', 'Monsoon and long-rain floods', 'Tropical cyclone floods', 'Frontal rain floods', 'Flash floods of the dry lands', 'Coastal storm surge']
print('floodplain 100 Mkm2', round(float(area[F100].sum()/1e6), 2), '500', round(float(area[F500].sum()/1e6), 2), 'coastal 100', round(float(area[C100].sum()/1e6), 2),
      'share of land', round(100*float(area[F100 | C100].sum()/area[LANDN].sum()), 1))
Z = np.zeros((H, W), np.int8); Z[F500] = 2; Z[F100] = 1; Z[C100 & ~F100] = 3; Z[C500 & ~(F100 | C100 | F500)] = 4   # review O3: class 4 was unreachable
# ---------- rivers ----------
RV = []
for r in BJ['rivers']:
    my, mx = int(r['mouth'][1]), int(r['mouth'][0]) % W
    mb = BAS == r['n']; wq = (RUNL*area)[mb] + 1e-6                             # the floods of the whole basin: its variability where its water comes from
    cvb = float((CVP[mb]*wq).sum()/wq.sum()); cyb = float((cyc[mb]*wq).sum()/wq.sum()); snb = float((np.isin(REG[mb], (1, 2))*wq).sum()/wq.sum())
    gb = np.clip(3.0 + 35*cvb**1.3 + 2.5*cyb + 1.0*snb, 3, 45); g = float(1 + (gb - 1)*np.clip((r['q']/200)**-0.25, 0.12, 1.6))
    m = (BAS == r['n']) & F100
    tys = np.bincount(TY[m], minlength=7)[1:6]
    RV.append(dict(n=r['n'], name=r['name'], provisional=r['provisional'], q=r['q'], q100=r['q']*g, q500=r['q']*g*1.45, g=g,
                   fp=float(area[m].sum()), type=TYN[int(np.argmax(tys))] if tys.sum() else TYN[3], nations=r['nations']))
# ---------- nations and cities ----------
CX = np.array([c['x'] for c in CITY]).astype(int) % W; CYy = np.clip(np.array([c['y'] for c in CITY]).astype(int), 0, H - 1)
cin100 = (F100 | C100)[CYy, CX]
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    a = float(area[m].sum()); fr = float(area[m & F100].sum()); co = float(area[m & C100].sum())
    nc = int(sum(1 for c, f in zip(CITY, cin100) if f and key(c['nation']) == key(nm))); tc = sum(1 for c in CITY if key(c['nation']) == key(nm))
    tys = np.bincount(TY[m & (F500 | C500)], minlength=7)[1:]
    NT.append(dict(name=nm, river=fr, coast=co, share=(fr + co)/a, cities=nc, ncity=tc, type=TYN[int(np.argmax(tys))] if tys.sum() else None))
TOT = dict(f100=float(area[F100].sum()), f500=float(area[F500].sum()), c100=float(area[C100].sum()), c500=float(area[C500].sum()), land=float(area[LANDN].sum()),
           types=[float(area[TY == k].sum()) for k in range(1, 7)], cities100=int(cin100.sum()), ncities=len(CITY))
np.savez_compressed('flood.npz', zone=Z, ftype=TY, g100=np.round(np.where(STR, G100, 0)*10).astype(np.int16), surge=np.round(np.where(LANDN & (dC < 80), S100, 0)*10).astype(np.int16))
json.dump(dict(types=TYN, rivers=RV, nations=NT, total=TOT), open('flood.json', 'w'), ensure_ascii=False)
for r in sorted(RV, key=lambda r: -r['q100'])[:10]: print(r['name'], round(r['q']), round(r['q100']), round(r['g'], 1), r['type'], round(r['fp']))
for n in sorted(NT, key=lambda n: -(n['river'] + n['coast']))[:10]: print(n['name'], round((n['river'] + n['coast'])/1e3), round(100*n['share']), n['cities'], n['type'])
print('cities in the 100-year zones', TOT['cities100'], 'of', TOT['ncities'], f'{time.time()-t0:.0f} s')
