"""IOAA Climate Atlas of Eurth, Plate 5b: Koppen-Geiger main groups and transitions.

1. Main groups: the five groups (A tropical, B arid, C temperate, D continental, E polar) of the Koppen map of record
   (cls3.npy, revision of 19 December 2026), for quick reading.
2. Transitions with +2 C: the classification of Plate 5a is computed again from the IOAA normals with a global mean
   warming of +2 C (global warming level of IPCC AR6, WG1 ch. 4 and Atlas), the link with Plate 12:
   - temperature: the warming pattern of the CMIP6 ensemble at +2 C, simplified: land warms about 1.5 times the
     global mean and the sea about 0.8 times; the Arctic (poleward of 55 N) up to 2.5 times, the Southern Ocean less;
     at middle and high latitudes on land, winters warm more than summers (+-35 %). The pattern is scaled so that its
     area-weighted mean is exactly +2 C.
   - precipitation: "wet gets wetter, dry gets drier" by latitude (AR6 ch. 8): +3 % per C of local warming poleward
     of 50 degrees, +2 % per C in the deep tropics, -2.5 % per C in the subtropics (22-38 degrees), where the dry belts
     widen toward the poles; linear between.
   The higher temperature also raises the Koppen dryness threshold (20 x MAT), which widens the arid group by itself.
   The group boundaries are moved by the change of their variable divided by its large-scale gradient (climate
   velocity, Loarie and others 2009); the cells they pass over form the transition belts. Ice caps (EF) persist.
Since the IOAA normals match the map of record on every cell (Plate 5a), the present groups are the map's.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
from classes import C, IDX

T = np.load('ioaa_t.npz'); MON0 = T['mon'].astype(np.float64); _, H, W = MON0.shape
PM0 = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float64)
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
K = kmap(W, H)
_, (_iy, _ix) = ndi.distance_transform_edt(~(K >= 0), return_indices=True)
K = np.where(LAND & (K < 0), K[_iy, _ix], K)


def classify(MON, PM):  # kept for reference (Plate 5a rules); not used for the belts
    """Koppen-Geiger after Beck et al. (2018, 2023), as in Plate 5a"""
    MAT = MON.mean(0); MAP = PM.sum(0); Tc = MON.min(0); Th = MON.max(0); N10 = (MON >= 10).sum(0)
    summer = np.zeros((12, H, W), bool)
    for m in range(12): summer[m] = np.where(LAT > 0, 3 <= m <= 8, (m <= 2) | (m >= 9))
    Ps = np.where(summer, PM, 0).sum(0); Pw = MAP - Ps
    Psdry = np.where(summer, PM, np.inf).min(0); Pswet = np.where(summer, PM, -np.inf).max(0)
    Pwdry = np.where(~summer, PM, np.inf).min(0); Pwwet = np.where(~summer, PM, -np.inf).max(0)
    Pdry = PM.min(0)
    pth = 10*np.where(Pw >= 0.7*MAP, 2*MAT, np.where(Ps >= 0.7*MAP, 2*MAT + 28, 2*MAT + 14))
    E = Th <= 10; B = ~E & (MAP < pth); A = ~E & ~B & (Tc >= 18); CD = ~E & ~B & ~A
    out = np.full((H, W), -1, np.int16)
    out[E & (Th > 0)] = IDX['ET']; out[E & (Th <= 0)] = IDX['EF']
    hot = MAT >= 18; BW = MAP < 0.5*pth
    out[B & BW & hot] = IDX['BWh']; out[B & BW & ~hot] = IDX['BWk']; out[B & ~BW & hot] = IDX['BSh']; out[B & ~BW & ~hot] = IDX['BSk']
    af = Pdry >= 60; am = ~af & (Pdry >= 100 - MAP/25)
    out[A & af] = IDX['Af']; out[A & am] = IDX['Am']; out[A & ~af & ~am] = IDX['Aw/As']
    s_ = (Psdry < 40) & (Psdry < Pwwet/3); w_ = Pwdry < Pswet/10
    sea = np.where(s_, 's', np.where(w_, 'w', 'f'))
    ta = Th >= 22; tb = ~ta & (N10 >= 4); td = ~ta & ~tb & (Tc < -38)
    tt = np.where(ta, 'a', np.where(tb, 'b', np.where(td, 'd', 'c')))
    grp = np.where(Tc > 0, 'C', 'D')
    for g in 'CD':
        for s2 in 'sfw':
            for t2 in 'abcd':
                nm = g + s2 + t2
                if nm not in IDX: nm = g + s2 + ('c' if t2 == 'd' else t2)
                if nm not in IDX: continue
                out[CD & (grp == g) & (sea == s2) & (tt == t2)] = IDX[nm]
    out[~LAND] = -1
    return out


# ---------------------------------------------------------------- +2 C: temperature pattern
GWL = 2.0
s = np.where(LAND, 1.5, 0.8)
s = s*(1 + 1.5*np.clip((LAT - 55)/35, 0, 1))                                  # Arctic amplification
s = np.where(~LAND & (LAT < -45) & (LAT > -70), s*0.65, s)                       # Southern Ocean: slow warming
s = np.where(LAND & (LAT < -60), s*1.2, s)                                       # the southern ice sheet
s = ndi.gaussian_filter(s, 3, mode=['nearest', 'wrap'])
s = s/(s*area).sum()*area.sum()
DT = GWL*s
mid = (MON0.max(0) + MON0.min(0))/2; half = np.maximum((MON0.max(0) - MON0.min(0))/2, 0.5)
seas = np.where(LAND, 0.35*np.clip((np.abs(LAT) - 35)/30, 0, 1), 0)
wcold = np.clip((mid[None] - MON0)/half[None], -1, 1)                            # +1 in the coldest month
wcold = wcold - wcold.mean(0)[None]                                               # the annual mean keeps DT
MON1 = MON0 + DT[None]*(1 + seas[None]*wcold)
# ---------------------------------------------------------------- +2 C: precipitation
al = np.abs(LAT)
fP = np.interp(al, [0, 15, 22, 30, 38, 50, 90], [0.02, 0.02, -0.025, -0.025, -0.025, 0.03, 0.03])
PM1 = PM0*np.clip(1 + fP*DT, 0.4, None)[None]
# ---------------------------------------------------------------- transition belts: shift of the group boundaries
# The normals of Plate 1 were corrected toward the map with the smallest change, so many cells sit just inside their
# class: classifying the warmed normals cell by cell would exaggerate the shifts. The boundaries are moved instead, as in
# studies of climate velocity (Loarie and others, 2009): a boundary defined by a threshold moves by (change of the
# variable) / (its large-scale gradient across the boundary). A cell lies in a transition belt when it is closer to the
# boundary than that shift, on the side that the change takes over.
main = lambda c: np.array([C[i][0][0] for i in range(len(C))] + ['-'])[np.where(c >= 0, c, len(C))]
valid = LAND & (K >= 0)
G0 = main(K)
km_px = 20.0*(0.5 + 0.5*cw)                                                    # cell size, km (mean of the two axes)
def dist_to(mask):
    return geodist(~(~mask), 4000.0)
def grad(F, s_=8):
    Fs = ndi.gaussian_filter(F, s_, mode=['nearest', 'wrap'])
    gy, gx = np.gradient(Fs)
    return np.hypot(gy/20.0, gx/(20.0*np.maximum(cw, 0.2)))                       # C (or ratio) per km
Tc0, Th0 = MON0.min(0), MON1.min(0)
dTc = MON1.min(0) - MON0.min(0); dTh = MON1.max(0) - MON0.max(0)
gTc = np.maximum(grad(MON0.min(0)), 0.005); gTh = np.maximum(grad(MON0.max(0)), 0.004)   # floors 0.5 and 0.4 C per 100 km, as over the flattest plains of the Earth
def ratio(MON, PM):
    MAT = MON.mean(0); MAP = PM.sum(0)
    summer = np.zeros((12, H, W), bool)
    for m in range(12): summer[m] = np.where(LAT > 0, 3 <= m <= 8, (m <= 2) | (m >= 9))
    Ps = np.where(summer, PM, 0).sum(0); Pw = MAP - Ps
    pth = 10*np.where(Pw >= 0.7*MAP, 2*MAT, np.where(Ps >= 0.7*MAP, 2*MAT + 28, 2*MAT + 14))
    return np.log(np.maximum(MAP, 1)/np.maximum(pth, 50))                         # 0 on the dry boundary
R0, R1 = ratio(MON0, PM0), ratio(MON1, PM1)
dR = R1 - R0; gR = np.maximum(grad(R0), 0.0005)
MAXD = 600.0
shift_c = np.minimum(np.abs(dTc)/gTc, MAXD); shift_h = np.minimum(np.abs(dTh)/gTh, MAXD); shift_r = np.minimum(np.abs(dR)/gR, MAXD)
TR = np.zeros((H, W), np.int8)
cats = [(1, 'E→D', 'polar to continental: the warmest month passes 10 °C (tundra to boreal forest)'),
        (2, 'D→C', 'continental to temperate: the coldest month rises above 0 °C'),
        (3, 'C→A', 'temperate to tropical: the coldest month reaches 18 °C'),
        (4, '→B', 'to arid: less rain, or a higher dryness threshold in a warmer climate'),
        (5, 'B→', 'arid to wetter climates: more rain than the higher threshold takes')]
E_ = valid & (G0 == 'E') & (K != IDX['EF'])                                     # ice caps persist at +2 C (centuries)
TR[E_ & (dist_to(valid & np.isin(G0, ['D', 'C'])) <= shift_h) & (dTh > 0)] = 1
TR[valid & (G0 == 'D') & (dist_to(valid & (G0 == 'C')) <= shift_c) & (dTc > 0)] = 2
TR[valid & (G0 == 'C') & (dist_to(valid & (G0 == 'A')) <= shift_c) & (dTc > 0)] = 3
TR[valid & (G0 != 'B') & (G0 != 'E') & (dist_to(valid & (G0 == 'B')) <= shift_r) & (dR < 0)] = 4
TR[valid & (G0 == 'B') & (dist_to(valid & (G0 != 'B') & (G0 != 'E')) <= shift_r) & (dR > 0)] = 5
TR = np.where(valid, TR, 0).astype(np.int8)
# clean the belts: no isolated cells
for c_ in range(1, 6):
    m = ndi.binary_opening(TR == c_, iterations=1); TR[(TR == c_) & ~m] = 0
G1 = G0.copy()
for c_, g in ((1, 'D'), (2, 'C'), (3, 'A'), (4, 'B')): G1[TR == c_] = g
G1[TR == 5] = np.where(dist_to(valid & (G0 == 'C')) < dist_to(valid & (G0 == 'D')), 'C', 'D')[TR == 5]
tot = area[valid].sum()
g0 = {g: 100*float(area[valid & (G0 == g)].sum()/tot) for g in 'ABCDE'}
g1 = {g: 100*float(area[valid & (G1 == g)].sum()/tot) for g in 'ABCDE'}
tra = {c[1]: dict(desc=c[2], area_mkm2=float(area[TR == c[0]].sum()/1e6), pct=100*float(area[TR == c[0]].sum()/tot)) for c in cats}
sh = lambda F, m: float(np.median(F[m])) if m.any() else 0.0
st = dict(gwl=GWL, dT_land=float((DT*area)[LAND].sum()/area[LAND].sum()), dT_sea=float((DT*area)[~LAND].sum()/area[~LAND].sum()),
          dT_arctic=float((DT*area)[LAND & (LAT > 66)].sum()/area[LAND & (LAT > 66)].sum()),
          group_now=g0, group_2c=g1, transitions=tra, changed=100*float(area[TR > 0].sum()/tot),
          shift_km=dict(DC=sh(shift_c, TR == 2), ED=sh(shift_h, TR == 1), CA=sh(shift_c, TR == 3), B=sh(shift_r, TR == 4)))
gi = lambda G: np.array(['ABCDE-'.index(x) if x in 'ABCDE' else 5 for x in G.ravel()], np.int8).reshape(H, W)
np.savez_compressed('ioaa_groups.npz', g0=gi(G0), g1=gi(G1), tr=TR, dt=DT.astype(np.float32))
json.dump(dict(stats=st, cats=cats), open('ioaa_groups.json', 'w'), indent=1, ensure_ascii=False)
print(json.dumps({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items() if k != 'transitions'}, ensure_ascii=False))
print({k: (round(v['area_mkm2'], 2), round(v['pct'], 2)) for k, v in tra.items()})
