"""IOAA Climate Atlas of Eurth, Plate 7b: drought.

The normals of Plates 1 and 2 give the mean climate; droughts come from the variation of the rains from year to year.
1. Interannual variability: the coefficient of variation (CV) of annual precipitation falls with the mean, as on the
   Earth (Conrad 1941; Nicholson 1980; deserts 40-80 %, steppe 25-35 %, humid lands 10-20 %): CV = 5.06 P^-0.463 (P in
   mm; 60 % at 100 mm, 28 % at 500 mm, 15 % at 2,000 mm), up to 64 % more where the rains fall in one season (seasonality
   index of Plate 2b), limited to 8-100 %. Annual totals follow a gamma distribution with that mean and CV (the
   distribution used for the SPI and SPEI, McKee and others 1993; Vicente-Serrano and others 2010).
2. Severe drought: a year with less than 60 % of the normal precipitation (a deficiency of more than 40 %, in the
   manner of the drought classes of the India Meteorological Department). Map A gives how many such years a century
   holds. Where the rains vary little this is rare; in the steppe and the deserts it is common.
3. Annual water balance (map B): precipitation minus potential evapotranspiration (Thornthwaite, Plate 7a), surplus
   where positive, deficit where negative.
4. Drought scale for bulletins, in the style of the U.S. Drought Monitor: D0-D4 by percentile (30, 20, 10, 5, 2 %) and
   SPI/SPEI (-0.5, -0.8, -1.3, -1.6, -2.0), with the share of the normal annual precipitation at which each level begins
   for the main climates of Eurth.
"""
import numpy as np, json, cv2
from scipy.special import gammainc
from scipy.stats import gamma as G

PR = np.load('ioaa_prec.npz'); P = PR['ann'].astype(np.float64); PET = PR['pet'].astype(np.float64); ARC = PR['arc']
H, W = P.shape
SI = np.load('ioaa_prec_mon.npz')['si'].astype(np.float64)
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
from ioaa_kmap import kmap
from classes import C
K = kmap(W, H)
COLD = LAND & (ARC == 5)
CV = 5.06*np.maximum(P, 5)**-0.4627*(1 + 0.8*np.clip(np.nan_to_num(SI) - 0.2, 0, 0.8))
CV = np.clip(CV, 0.08, 1.0)
k = 1/CV**2
FREQ = 100*gammainc(k, 0.6*k)                                                    # years per century with P < 60 % of normal
WB = P - PET
# ---------------------------------------------------------------- the drought scale (US Drought Monitor style)
DSC = [('D0', 'Abnormally dry', 30, -0.5), ('D1', 'Moderate drought', 20, -0.8), ('D2', 'Severe drought', 10, -1.3),
       ('D3', 'Extreme drought', 5, -1.6), ('D4', 'Exceptional drought', 2, -2.0)]
code = np.array([c[0] for c in C] + ['-'])[np.where(K >= 0, K, len(C))]
groups = [('Humid tropics (Af, Am)', ['Af', 'Am']), ('Savanna (Aw)', ['Aw/As']), ('Mediterranean (Cs)', ['Csa', 'Csb', 'Csc']),
          ('Oceanic and humid subtropical (Cf)', ['Cfa', 'Cfb', 'Cfc']), ('Continental (D)', [c[0] for c in C if c[0][0] == 'D']),
          ('Steppe (BS)', ['BSh', 'BSk']), ('Desert (BW)', ['BWh', 'BWk'])]
table = []
for nm, cl in groups:
    m = LAND & np.isin(code, cl)
    cvm = float(np.median(CV[m])); kk = 1/cvm**2
    table.append(dict(group=nm, cv=100*cvm, p_normal=float(np.median(P[m])),
                      pct=[100*float(G.ppf(q/100, kk)/kk) for _, _, q, _ in DSC],
                      freq=float(np.median(FREQ[m]))))
st = dict(freq_land=float((FREQ*area)[LAND & ~COLD].sum()/area[LAND & ~COLD].sum()),
          cv_land=100*float((CV*area)[LAND & ~COLD].sum()/area[LAND & ~COLD].sum()),
          surplus_pct=100*float(area[LAND & ~COLD & (WB > 0)].sum()/area[LAND & ~COLD].sum()),
          scale=[dict(code=a, name=b, pctile=c, spei=d) for a, b, c, d in DSC], table=table)
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
nat = []
for i, n in enumerate(NATN, 1):
    m = LAND & ~COLD & (NAT == i)
    if area[m].sum() < 2e4: continue
    nat.append(dict(name=n, freq=float((FREQ*area)[m].sum()/area[m].sum()), wb=float((WB*area)[m].sum()/area[m].sum())))
st['nations_freq'] = sorted(nat, key=lambda d: -d['freq'])[:12]
st['nations_deficit'] = sorted(nat, key=lambda d: d['wb'])[:12]
np.savez_compressed('ioaa_drought.npz', freq=FREQ.astype(np.float32), cv=CV.astype(np.float32), wb=WB.astype(np.float32), cold=COLD)
json.dump(dict(stats=st), open('ioaa_drought.json', 'w'), indent=1, ensure_ascii=False)
print('severe drought years per century, land mean %.1f; CV land %.0f %%; surplus on %.0f %% of land' % (st['freq_land'], st['cv_land'], st['surplus_pct']))
for t in table: print(t['group'], 'CV %.0f' % t['cv'], 'P %.0f' % t['p_normal'], ['%.0f' % x for x in t['pct']], 'freq %.1f' % t['freq'])
print([(d['name'], round(d['freq'])) for d in st['nations_freq']])
