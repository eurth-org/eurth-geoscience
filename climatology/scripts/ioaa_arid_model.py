"""IOAA Climate Atlas of Eurth, Plate 7a: UNEP aridity index and desertification risk.

1. Aridity index AI = P / PET (UNEP 1992, World Atlas of Desertification): P the annual precipitation of Plate 2a, PET the
   potential evapotranspiration by Thornthwaite (1948) from the monthly temperatures of Plate 1, as in the UNEP atlas.
   Classes: hyper-arid < 0.05, arid 0.05-0.20, semi-arid 0.20-0.50, dry sub-humid 0.50-0.65, humid >= 0.65; cold
   lands (mean annual temperature below -5 C with PET below 300 mm) and ice are not classified. Drylands = arid,
   semi-arid and dry sub-humid (+ hyper-arid in the wide sense of the Millennium Ecosystem Assessment, 2005).
2. Desertification risk, in the manner of the vulnerability map of the USDA-NRCS (Eswaran and Reich, 1998), which
   combines climate and fragile land: a score on the drylands (hyper-arid lands are already desert and not rated):
   - aridity: dry sub-humid 1, semi-arid 2, arid 2;
   - +1 where the rains are concentrated in few months (8 or more dry months, Plate 2b): erosive storms on bare soil;
   - +1 on aeolian sands and desert deposits or within 50 km of them (geologic map SIM 2026-8): mobile, fragile soils;
   - +1 in the belts that would turn arid with +2 C (Plate 5b).
   Classes: 1 low, 2 moderate, 3 high, 4 or more very high.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2
from scipy import ndimage as ndi

PR = np.load('ioaa_prec.npz'); AI = PR['ai'].astype(np.float64); ARC = PR['arc'].astype(np.int8); P = PR['ann']; PET = PR['pet']
H, W = AI.shape
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
NDRY = np.load('ioaa_prec_mon.npz')['ndry'].astype(np.float32)
GU = cv2.resize(np.load('../geounits.npy'), (W, H), interpolation=cv2.INTER_NEAREST)
UDEF = json.load(open('../geounits.json')); QE = [u[0] for u in UDEF].index('Qe') + 1
TR = np.load('ioaa_groups.npz')['tr']
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
dry = LAND & (ARC >= 1) & (ARC <= 3)
sand = ndi.distance_transform_edt(~(GU == QE))*20 < 50
score = np.zeros((H, W), np.int8)
score[LAND & (ARC == 3)] = 1
score[LAND & np.isin(ARC, [1, 2])] = 2
score += (dry & (NDRY >= 8)).astype(np.int8)
score += (dry & sand).astype(np.int8)
score += (dry & (TR == 4)).astype(np.int8)
RISK = np.where(dry, np.clip(score, 1, 4), 0).astype(np.int8)           # 1 low ... 4 very high
NAMES = ['hyper-arid', 'arid', 'semi-arid', 'dry sub-humid', 'humid', 'cold']
landA = area[LAND].sum()
share = {n: 100*float(area[LAND & (ARC == k)].sum()/landA) for k, n in enumerate(NAMES)}
risk = {n: 100*float(area[RISK == k].sum()/landA) for k, n in zip(range(1, 5), ['low', 'moderate', 'high', 'very high'])}
# nations: dryland share and land at high or very high risk
nat = []
for i, n in enumerate(NATN, 1):
    m = LAND & (NAT == i)
    A = area[m].sum()
    if A < 2e4: continue
    nat.append(dict(name=n, area_km2=float(A), dry_pct=100*float(area[m & (ARC >= 0) & (ARC <= 3)].sum()/A),
                    risk_km2=float(area[m & (RISK >= 3)].sum()), hyper_pct=100*float(area[m & (ARC == 0)].sum()/A)))
st = dict(share=share, drylands_pct=sum(share[n] for n in NAMES[1:4]), drylands_wide_pct=sum(share[n] for n in NAMES[:4]),
          risk=risk, risk_high_pct=risk['high'] + risk['very high'],
          earth=dict(src='Millennium Ecosystem Assessment (2005)', share={'hyper-arid': 6.6, 'arid': 10.6, 'semi-arid': 15.2, 'dry sub-humid': 8.7}, drylands_wide=41.3),
          nations_dry=sorted(nat, key=lambda d: -d['dry_pct'])[:12], nations_risk=sorted(nat, key=lambda d: -d['risk_km2'])[:12])
np.savez_compressed('ioaa_arid.npz', ai=AI.astype(np.float32), arc=ARC, risk=RISK)
json.dump(dict(stats=st), open('ioaa_arid.json', 'w'), indent=1, ensure_ascii=False)
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in st.items() if k in ('drylands_pct', 'drylands_wide_pct', 'risk_high_pct')})
print({k: round(v, 1) for k, v in share.items()}, {k: round(v, 1) for k, v in risk.items()})
print([(d['name'], round(d['dry_pct'])) for d in st['nations_dry']]); print([(d['name'], round(d['risk_km2']/1e3)) for d in st['nations_risk']])
