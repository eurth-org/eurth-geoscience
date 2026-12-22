"""IOAA Climate Atlas of Eurth, Plate 5a: Koppen-Geiger classification, 1991-2020.

The map of record is the Koppen map of Eurth (cls3.npy, the lore map). As a check, the classification is computed
again from the IOAA normals (monthly temperature of Plate 1, monthly precipitation of Plate 2b) with the rules of
Beck et al. (2018, 2023): E if the warmest month <= 10 C (EF <= 0 C); else B if the annual precipitation is below
10 x Pth (Pth = 2 MAT + 0 / 14 / 28 cm for winter / even / summer rain; BW below half; h if MAT >= 18 C);
else A if the coldest month >= 18 C (Af: driest month >= 60 mm; Am: >= 100 - MAP/25; else Aw);
C if the coldest month > 0 C, D otherwise; s if the driest summer month < 40 mm and < 1/3 of the wettest winter
month, w if the driest winter month < 1/10 of the wettest summer month, f otherwise; a: warmest >= 22 C,
b: >= 4 months >= 10 C, c: 1-3 months >= 10 C, d (D only): coldest < -38 C.
Precipitation (Plate 2) was made consistent with the map; the check therefore tests mainly the temperatures.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2
from classes import C, IDX

T = np.load('ioaa_t.npz'); MON = T['mon'].astype(np.float64); _, H, W = MON.shape
PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float64)
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
K = kmap(W, H)
# land cells without a class (the legend box and small lakes of the source map) take the nearest class
from scipy import ndimage as ndi
_, (_iy, _ix) = ndi.distance_transform_edt(~(K >= 0), return_indices=True)
K = np.where(LAND & (K < 0), K[_iy, _ix], K)
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
MAT = MON.mean(0); MAP = PM.sum(0); Tc = MON.min(0); Th = MON.max(0); N10 = (MON >= 10).sum(0)
summer = np.zeros((12, H, W), bool)
for m in range(12): summer[m] = np.where(LAT > 0, 3 <= m <= 8, (m <= 2) | (m >= 9))
Ps = np.where(summer, PM, 0).sum(0); Pw = MAP - Ps
Psdry = np.where(summer, PM, np.inf).min(0); Pswet = np.where(summer, PM, -np.inf).max(0)
Pwdry = np.where(~summer, PM, np.inf).min(0); Pwwet = np.where(~summer, PM, -np.inf).max(0)
Pdry = PM.min(0)
pth = 10*np.where(Pw >= 0.7*MAP, 2*MAT, np.where(Ps >= 0.7*MAP, 2*MAT + 28, 2*MAT + 14))
code = np.full((H, W), '', object)
# review F11: arid (B) is tested first, then polar (E), as in Peel et al. (2007) and Beck et al. (2018)
B = MAP < pth
E = ~B & (Th <= 10)
A = ~E & ~B & (Tc >= 18)
CD = ~E & ~B & ~A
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
valid = LAND & (K >= 0) & (out >= 0)
main = lambda c: np.array([C[i][0][0] if i >= 0 else '-' for i in range(len(C))] + ['-'])[np.where(c >= 0, c, len(C))]
same = valid & (out == K)
same_main = valid & ~same & (main(out) == main(K))
diff = valid & (main(out) != main(K))
AG = np.zeros((H, W), np.int8); AG[same] = 1; AG[same_main] = 2; AG[diff] = 3
tot = area[valid].sum()
share = {C[i][0]: 100*float(area[LAND & (K == i)].sum()/area[LAND & (K >= 0)].sum()) for i in range(len(C))}
gshare = {g: sum(v for k_, v in share.items() if k_[0] == g) for g in 'ABCDE'}
# which disagreements
pairs = {}
for a_, b_ in zip(main(K)[diff], main(out)[diff]): pairs[f'{a_}->{b_}'] = pairs.get(f'{a_}->{b_}', 0) + 1
pairs = dict(sorted(((k_, 100*v/diff.sum()) for k_, v in pairs.items()), key=lambda t: -t[1])[:6]) if diff.any() else {}
st = dict(same=100*float(area[same].sum()/tot), same_main=100*float(area[same_main].sum()/tot), diff=100*float(area[diff].sum()/tot),
          group_share=gshare, class_share=share, diff_pairs=pairs)
np.savez_compressed('ioaa_koppen.npz', map=K.astype(np.int8), model=out.astype(np.int8), agree=AG)
json.dump(dict(stats=st), open('ioaa_koppen.json', 'w'), indent=1)
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in st.items() if k != 'class_share'})
