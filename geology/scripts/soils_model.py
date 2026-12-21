# SIM 2026-23 - Soils of Eurth, after the Global Soil Regions map of the USDA Natural Resources
# Conservation Service (Soil Survey Staff, 1999, 2022) with the equivalents of the World Reference
# Base for Soil Resources (IUSS Working Group WRB, 2022).
# 1. The twelve soil orders of Soil Taxonomy, keyed in the order of the Keys: Gelisols on permafrost
#    (SIM 2026-22), Histosols on peat and in flooded lowlands, Spodosols under boreal and conifer
#    forest on sandy glacial drift, Andisols on volcanic deposits (SIM 2026-21), Oxisols on the thick
#    residuum of humid tropical shields, Vertisols on clayey lowlands with a dry season, Aridisols in
#    arid climates, Ultisols in warm humid climates, Mollisols under grassland and on loess, Alfisols
#    under deciduous forest, Mediterranean scrub and dry tropical forest, Inceptisols on young slopes
#    and in the tundra, Entisols on dunes, young alluvium and thin regolith; rock outcrop and ice.
# 2. Agricultural suitability (after the FAO Global Agro-Ecological Zones, GAEZ v4): the soil, the
#    frost-free season (IOAA Plate 14), the moisture (Plate 2a), the slope and the depth to bedrock.
# 3. Soil organic carbon in the upper metre (after Hengl and others, 2017).
# 4. Soil moisture regimes of Soil Taxonomy: aridic, ustic, xeric, udic, perudic, aquic.
import numpy as np, json, time
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
KM = 10.0075; LANDN = landm & ~ice; LAND = landm | ice
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
up2 = lambda A, o=1: ndi.zoom(np.concatenate([A[:, -2:], A, A[:, :2]], 1), 2, order=o)[:H, 4:4 + W]
E = np.load('clim/ioaa_elev.npy').astype(np.float32); GU = np.load('geounits.npy')
LV = np.load('clim/lv_new.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
PRZ = np.load('clim/ioaa_prec.npz'); AI = np.nan_to_num(up2(PRZ['ai'].astype(np.float32)), nan=1.0); PR = np.nan_to_num(up2(PRZ['ann'].astype(np.float32)), nan=800.0)
NDRY = up2(np.load('clim/ioaa_prec_mon.npz')['ndry'].astype(np.float32), 0)
TT = np.load('clim/ioaa_t.npz'); TANN = np.nan_to_num(TT['ann'].astype(np.float32), nan=10.0); TWARM = np.nan_to_num(TT['warm'].astype(np.float32), nan=15.0)
DG = np.load('clim/ioaa_degree.npz'); FF = DG['ff'].astype(np.float32)
KOP = up2(np.load('clim/ioaa_koppen.npz')['map'].astype(np.int16), 0)
BIO = np.load('clim/ioaa_biome.npz')['bio'][::2, ::2].astype(np.int16)
SF = np.load('surficial.npz'); SU = SF['units']; DB = SF['depth_bedrock']
GL = np.load('glacial.npz'); PF = GL['permafrost']; GI = GL['ground_ice']
PEAT = np.load('peat.npy'); riv = np.load('geo_rivers8.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']; VOLC = json.load(open('volc.json'))['V']
mx = ndi.maximum_filter(E, size=(3, 3), mode=('nearest', 'wrap')); mn = ndi.minimum_filter(E, size=(3, 3), mode=('nearest', 'wrap'))
SLOPE = 32*(1 - np.exp(-(mx - mn)/1300.0))
XERIC_K = (10, 11, 12, 20, 21, 22, 23)                                   # Csa Csb Csc Dsa Dsb Dsc Dsd
# ---------- 1. soil orders ----------
ORDERS = ['Gelisols', 'Histosols', 'Spodosols', 'Andisols', 'Oxisols', 'Vertisols', 'Aridisols', 'Ultisols', 'Mollisols', 'Alfisols',
          'Inceptisols', 'Entisols', 'Rock outcrop, shifting sand and ice']
WRB = ['Cryosols', 'Histosols', 'Podzols', 'Andosols', 'Ferralsols, Plinthosols', 'Vertisols', 'Calcisols, Gypsisols, Solonchaks',
       'Acrisols, Alisols, Nitisols', 'Chernozems, Kastanozems, Phaeozems', 'Luvisols, Lixisols', 'Cambisols, Umbrisols', 'Arenosols, Fluvisols, Leptosols, Regosols', '-']
EARTH = [8.6, 1.2, 2.6, 0.7, 7.5, 2.4, 12.0, 8.5, 6.9, 10.1, 9.9, 16.2, 13.4]   # USDA-NRCS, share of the ice-free and icy land
S = np.zeros((H, W), np.uint8); free = LANDN.copy()
def put(m, k):
    global free
    m = m & free; S[m] = k; free &= ~m
volc = np.zeros((H, W), bool)
for v in VOLC:
    if v['setting'] == 'extinct': continue
    y0, x0 = int(np.clip(v['y'], 0, H - 1)), int(v['x']) % W
    volc[max(y0 - 4, 0):y0 + 5, max(x0 - 4, 0):x0 + 5] = True
humid = AI >= 0.65; arid = AI < 0.2
put(LANDN & (SU == 11) & (SLOPE > 24) & ((TANN < -6) | (AI < 0.08)), 13)                               # rock outcrop
put(LANDN & (SU == 5) & (AI < 0.08), 13)                                                                # shifting sand (ergs)
put((PF == 1) | (PF == 2) | ((PF == 3) & (GI >= 2)), 1)                                                  # Gelisols
put(PEAT | (np.isin(BIO, (9, 14)) & (SLOPE < 4)) | ((SU == 3) & humid & (LV == 1) & (TANN < 5)), 2)      # Histosols
put(np.isin(BIO, (5, 6)) & (AI >= 0.6) & np.isin(SU, (4, 5, 7, 8, 10)) & (TANN < 9), 3)                  # Spodosols
put(((SU == 9) | volc) & (AI > 0.35), 4)                                                                # Andisols
put((TANN >= 21) & (AI >= 1.0) & (SU == 10) & (SLOPE < 12) & (LV <= 3), 5)                              # Oxisols
put((SLOPE < 4) & (TANN > 12) & (AI > 0.3) & (AI < 1.1) & (NDRY >= 4) & (np.isin(SU, (1, 3)) | (GU == 13)), 6)   # Vertisols
put((SLOPE < 3) & (TANN > 14) & (AI > 0.35) & (AI < 0.9) & (NDRY >= 5) & np.isin(BIO, (7, 2)) & (LV == 1), 6)
put(LANDN & (SU == 5), 12)                                                                              # dunes: Psamments
put(arid & np.isin(SU, (11,)) & (SLOPE > 6), 12)                                                     # desert regolith: Orthents
put(arid & ~np.isin(SU, (1,)), 7)                                                                       # Aridisols
put((AI < 0.30) & ~np.isin(SU, (1, 5)) & ~((SU == 6) & (TANN < 12)), 7)
put((SLOPE > 22) & ~((TANN > 18) & (AI > 1.2)), 11)                                                     # steep young slopes
put((TANN >= 15) & (AI >= 0.85) & np.isin(SU, (10,)) & ~np.isin(BIO, (8,)), 8)                  # Ultisols
put((TANN >= 21) & (AI >= 1.0), 8)
put((BIO == 8) & (AI >= 0.22) & (AI < 0.95) & (TANN < 14), 9)
put((BIO == 10) & (SLOPE < 14) & (AI >= 0.25), 9)                                               # Mollisols
put((SU == 6) & (AI < 0.95) & (TANN < 14), 9)
put(np.isin(SU, (11, 2)) & np.isin(BIO, (7, 2, 8, 13)) & (SLOPE > 8), 12)   # thin regolith on hills: Orthents
put(np.isin(BIO, (4, 12, 2, 5, 3)) & (SU != 11) & (SU != 1), 10)
put((BIO == 7) & (AI >= 0.5) & (SU != 11) & (SU != 1), 10)                                     # Alfisols
put(LANDN & (SU == 1) & ((riv > 0) | (LV == 1)) & (TANN > 0), 12)                                       # young alluvium: Fluvents
put(np.isin(BIO, (11, 15)) | (SU == 11) | (SU == 7) | (SU == 8), 11)                                    # Inceptisols
put(LANDN, 12)                                                                                          # Entisols
S[ice] = 13; S[~LAND] = 0
best = S.copy(); bc = np.zeros((H, W), np.float32)
for v in range(1, 14):
    c = ndi.uniform_filter((S == v).astype(np.float32), 5, mode=('nearest', 'wrap')); m = c > bc; best[m] = v; bc[m] = c[m]
S = np.where(LANDN & ~np.isin(S, (1, 4)), best, S).astype(np.uint8); S[LANDN & (best == 0)] = 12; S[ice] = 13; S[~LAND] = 0
OA = [float(area[S == k].sum()) for k in range(1, 14)]; TOT = float(area[LAND].sum())
for k in range(13): print(f'{ORDERS[k]:40s} {OA[k]/1e6:6.2f} {100*OA[k]/TOT:5.1f}%  Earth {EARTH[k]}%')
# ---------- 2. agricultural suitability ----------
BASE = np.array([0, 0.05, 0.30, 0.35, 0.85, 0.45, 0.75, 0.30, 0.60, 1.0, 0.90, 0.70, 0.45, 0.0], np.float32)
sb = BASE[S]; fluv = (S == 12) & (SU == 1); sb[fluv] = 0.90                                            # alluvial Entisols
sb[(S == 7) & (SU == 1)] = 0.45                                                                          # irrigable desert alluvium
fc = np.clip((FF - 70)/130, 0, 1)
mc = np.clip((AI - 0.2)/0.6, 0, 1)*np.where(AI > 2.2, 0.85, 1.0)
mc = np.where(fluv & (AI < 0.3), np.maximum(mc, 0.6), mc)                                                # river water
sc = np.clip(1 - (SLOPE - 4)/16, 0, 1); dc = np.where(DB < 0.5, 0.5, 1.0)
SCORE = (sb*fc*mc*sc*dc)*LANDN
print('score pct of land', [round(float(np.percentile(SCORE[LANDN], q)), 3) for q in (30, 45, 60, 75, 88)])
SB_ = [0, 0.10, 0.30, 0.52, 0.76, 9]
SUIT = np.where(LANDN, np.digitize(SCORE, SB_[1:-1]), -1).astype(np.int8)                                  # 0 not suitable ... 4 very high
SN = ['Not suitable', 'Marginal', 'Moderate', 'High', 'Very high (prime)']
SA = [float(area[SUIT == k].sum()) for k in range(5)]
print('suitability Mkm2', [round(a/1e6, 2) for a in SA])
# ---------- 3. soil organic carbon, upper metre ----------
SOCB = np.array([0, 520, 1100, 190, 260, 110, 70, 35, 95, 140, 80, 120, 50, 0], np.float32)          # t C per ha, typical of each order
temp = np.exp(-0.035*(TANN - 10)); wet = np.clip(0.55 + 0.45*AI, 0.5, 1.6)
SOC = SOCB[S]*np.clip(temp, 0.5, 2.0)*wet
SOC[S == 2] = 1100; SOC[S == 1] = np.clip(SOC[S == 1], 250, 900); SOC = ndi.gaussian_filter(SOC, 1.0)*LANDN
SOC_PG = float((SOC*area*100).sum()/1e9)                                                                 # t/ha x km2 x 100 ha/km2 -> Pg
print('SOC Pg', SOC_PG)
# ---------- 4. soil moisture regimes ----------
MR = np.zeros((H, W), np.int8) - 1
MR[LANDN] = 3                                                                                            # udic
MR[LANDN & (AI < 0.65) & (NDRY >= 3)] = 1                                                                # ustic
MR[LANDN & np.isin(KOP, XERIC_K) & (AI < 1.2)] = 2                                                       # xeric
MR[LANDN & (AI < 0.2)] = 0                                                                               # aridic
MR[LANDN & (AI >= 1.6) & (NDRY == 0)] = 4                                                                # perudic
MR[LANDN & (np.isin(S, (2,)) | (fluv & (LV == 1) & (AI > 0.8)))] = 5                                     # aquic
MR[LANDN & (S == 1)] = -1; MR[LANDN & (S == 13)] = -1
MRN = ['Aridic', 'Ustic', 'Xeric', 'Udic', 'Perudic', 'Aquic']
# ---------- tables ----------
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    a = area[m]; tot = float(a.sum())
    good = float(a[SUIT[m] >= 3].sum()); prime = float(a[SUIT[m] == 4].sum())
    sh = np.bincount(S[m], weights=a, minlength=14); dom = int(np.argmax(sh[1:])) + 1
    NT.append(dict(name=nm, land=tot, prime=prime, good=good, dom=ORDERS[dom - 1], domsh=float(sh[dom]/tot)))
np.savez_compressed('soils.npz', orders=S, suit=SUIT, score=SCORE.astype(np.float32), soc=SOC.astype(np.float32), moisture=MR)
json.dump(dict(orders=ORDERS, wrb=WRB, earth=EARTH, order_km2=OA, land_km2=TOT, suit_names=SN, suit_km2=SA, soc_pg=SOC_PG,
               soc_order=[float((SOC*area*100)[S == k].sum()/1e9) for k in range(1, 14)], moisture_names=MRN, moisture_km2=[float(area[MR == k].sum()) for k in range(6)], nations=NT), open('soils.json', 'w'), ensure_ascii=False)
for n in sorted(NT, key=lambda n: -n['good'])[:15]: print(n['name'], round(n['good']/1e3), round(100*n['good']/n['land']), n['dom'])
print(f'done {time.time()-t0:.0f} s')
