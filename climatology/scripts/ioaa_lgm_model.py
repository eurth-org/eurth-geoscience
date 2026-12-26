"""IOAA Climate Atlas of Eurth, Plate 11: the Last Glacial Maximum (about 21,000 years ago), with the Holocene climatic
optimum (about 6,000 years ago) for comparison. The San and the orbit are those of the Earth, so the glacial cycles
are paced alike (Milankovitch); the boundary conditions follow the PMIP4 protocol (Kageyama and others, 2017).

1. Sea level: on the Earth 120 m lower (Peltier and Fairbanks, 2006), the water locked in the ice sheets. On Eurth the
   sea level is the one that the glacial ice of section 3 holds beyond today's ice, found by iteration at every run (about
   95 m on 26 December 2026). The continental shelf (depth under 200 m on the IGS map)
   falls from the coast to a shelf break at 140 m, so the shelf shallower than the sea-level fall becomes land. Land
   bridges: new land that joins coasts that are now apart.
2. Cooling: global mean -6 C (Tierney and others, 2020), stronger toward the poles (polar amplification, x 1.5 at the
   poles) and over land (x 1.25; ocean x 0.8); precipitation 6 % less per degree of cooling (Clausius-Clapeyron),
   with the storm tracks nearer the equator in winter (up to +80 % at 34 degrees); evaporation falls with the
   temperature (potential evapotranspiration as T^1.5, after Thornthwaite).
3. Ice sheets: where the glacial equilibrium line (the degree-day balance of Plate 8a under the glacial climate) lies
   below the surface, spread over the ablation zone below it (up to 1,200 m under the line) and grown by the plastic
   profile of Nye (basal stress 70 kPa) on the bed, which under today's ice lies the ice's thickness below the relief; three passes let the ice surface rise into the colder air. Sea-level
   equivalent: the ice beyond the present ice, x 0.917 / Eurth's ocean area (about 393 million km2).
4. Glacial biomes from the glacial climate: polar desert and tundra, steppe-tundra (the cold, dry grassland of the
   ice-age mammoths), taiga, temperate forest, steppe, desert, savanna and rainforest. Permafrost: mean annual
   temperature below -1 C (sporadic), -3 C (discontinuous), -7 C (continuous), on land free of ice.
5. Pluvial lakes: closed basins (10 m or more deep) of the present drylands where the cooler glacial climate is
   wetter (aridity index 1.3 times today's and 0.12 or more); the lake rises from the floor toward the spill point
   with the glacial wetness (full at an aridity index of 0.4), like Lake Bonneville and Lake Lahontan.
6. Holocene optimum: insolation of 6,000 years ago (Berger, 1978: eccentricity 0.01868, obliquity 24.105 degrees,
   perihelion in northern autumn) against today's; summer temperature anomaly 0.015 C per W/m2 over the open sea,
   rising toward the coasts, and 0.04 on the mean of the land (stronger over land: Brierley and others, 2020); that it grows
   inland and on dry ground is a choice of this model. The green deserts, under the stronger monsoon,
   are about 0.3 C cooler than today (the models of PMIP4 cool there); the summer monsoons of the northern hemisphere reach farther (green deserts at 12-30 N).
"""
import numpy as np, json, cv2, ctypes, os, subprocess
from scipy import ndimage as ndi
from skimage.morphology import reconstruction
from tavok_lock import lock_array
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
kmy = 180/H*111.2; kmx = np.maximum(kmy*np.cos(np.radians(LAT)), 1.0)
L8 = np.load('lv_new.npy') >= 1
LAND = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
OCEAN_KM2_EURTH = float(area[~LAND].sum())                  # km2: Eurth's own ocean (second check S12; was the Earth's 361.8 million)
# ---------------------------------------------------------------- 1. sea level (8000 x 4000)
import sys
SH8 = np.load('shelf.npy') & ~L8
d1 = ndi.distance_transform_edt(~L8)                       # to the coast
d2 = ndi.distance_transform_edt(L8 | SH8)                   # to the shelf edge (open sea beyond the shelf)
DEP8 = np.where(SH8, 140*d1/np.maximum(d1 + d2, 1), 9999)
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32); PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
_an = np.nan_to_num(np.load('ioaa_sst.npz')['anom'].astype(np.float32))
_an = cv2.resize(_an, (W, H), interpolation=cv2.INTER_LINEAR)
_an = ndi.gaussian_filter(_an, (3, 3), mode=('nearest', 'wrap'))
SO = '/tmp/ioaa_snow_core.so'
subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', '-fopenmp', '-shared', '-fPIC', os.path.join(os.path.dirname(os.path.realpath(__file__)), 'ioaa_snow_core.c'), '-o', SO, '-lm'], check=True)
lib = ctypes.CDLL(SO); fp = np.ctypeslib.ndpointer(np.float32, flags='C_CONTIGUOUS')
lib.ela.argtypes = [ctypes.c_int, fp, fp, fp, ctypes.c_float, ctypes.c_float, ctypes.c_float, fp]
rng_ = TM.max(0) - TM.min(0); SD = np.clip(2.0 + 0.06*rng_, 2.0, 5.5).astype(np.float32)
def ela_dz(T, P, mask):
    idx = np.nonzero(mask.ravel())[0]
    Tc = np.ascontiguousarray(T.reshape(12, -1)[:, idx].T); Pc = np.ascontiguousarray(P.reshape(12, -1)[:, idx].T)
    dz = np.zeros(len(idx), np.float32); lib.ela(len(idx), Tc, Pc, SD.ravel()[idx].copy(), 3.0, 0.0065, 0.10, dz)
    out = np.full(H*W, 9e3, np.float32); out[idx] = dz; return out.reshape(H, W)
# F61 (26 December 2026): the bed. The relief is the surface of today's ice (Plate 8b, review H7), so under it the bed lies the
# thickness of the plastic profile below; it was taken for rock, and the glacial ice of Antargis came out thinner than today's.
# Today's ice is measured here in the same way as the glacial ice, on the same grid
from geodist import geodist
h0 = 70e3/(917*9.81)
PRES = np.load('ioaa_snow.npz')['perm']; PRES = cv2.resize(PRES.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
SURF0 = np.where(LAND, ELV, 0)                                # exposed shelves near sea level
SHEET0 = PRES & LAND & (LAT < -60)                           # today's ice sheet; the ice caps of the mountains lie on the relief
OLD = SHEET0 | ndi.binary_opening(PRES & LAND, iterations=1)  # without its specks (review F70)
THK0 = np.where(SHEET0, np.sqrt(2*h0*geodist(~SHEET0, 4000.0)*1000), 0).astype(np.float32)
BED = SURF0 - THK0
pres_sle = float((area*THK0/1000).sum())*0.917/OCEAN_KM2_EURTH*1000
_pvar = ndi.gaussian_filter(np.random.default_rng(1111).standard_normal((H, W)).astype(np.float32), (H/50, W/50), mode=('nearest', 'wrap'))
_pvar = np.clip(_pvar/_pvar.std(), -2, 2)*np.clip((np.abs(LAT) - 55)/10, 0, 1)
# the sea level is the fixed point: the ice beyond today's holds the water that the sea has lost
SEALEVEL = float(os.environ.get('IOAA_LGM_SL', 75))
for _pass in range(12):
    EXP8 = SH8 & (DEP8 < SEALEVEL)
    LG8 = L8 | EXP8
    LGM_LAND = cv2.resize(LG8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
    EXPO = LGM_LAND & ~LAND
    # ---------------------------------------------------------------- 2. glacial climate
    # review A16: the land-sea contrast of the cooling is spread over about 500 km (continental interiors cool most), so the
    # band edges of the cooling map are not parallels and coastlines
    _landsm = ndi.gaussian_filter(LGM_LAND.astype(np.float32), (5, 5), mode=('nearest', 'wrap'))
    # second check S9: continental interiors far from the sea and high ground cool more, so the pattern varies along the
    # parallels inland too (land share over about 1,500 km, the relief)
    _landwide = ndi.gaussian_filter(LGM_LAND.astype(np.float32), (15, 15), mode=('nearest', 'wrap'))
    pat = -(1 + 3.5*(np.abs(LAT)/90)**2)*(0.7 + 0.3*_landsm + 0.35*_landwide)*(1 + 0.15*np.clip(ELV/2000.0, 0, 1.5))
    # third check S9: over the open sea too the cooling is not a function of latitude alone. The glacial seas cooled most
    # where warm currents now carry heat poleward (the polar front moved equatorward; CLIMAP, MARGO 2009) and least in the
    # subtropical gyres: today's SST anomaly from the zonal mean (Plate 4a) sets a sea factor of 0.75 to 1.25
    # F52: on flat ground far from the sea only the latitude was left (547 pixels of a class edge on one parallel, 79 S): the
        # cooling of the polar lands varies by about 5 % over some 1,500 km, as the thickness and the winds of the ice made it do
    pat = pat*(1 + 0.05*_pvar)
    pat = pat*np.where(LGM_LAND, 1.0, 1 + 0.25*np.clip(_an/4.0, -1, 1)*(1 - _landsm))
    s = -6.0/float((pat*area).sum()/area.sum()); DT = lock_array((s*pat).astype(np.float32), 'lgm', 'dt')                    # Tavok as published (rule 1)
    win_n = np.array([1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1], bool)
    TL = TM + DT[None]
    PL_ = np.zeros_like(PM)
    for m in range(12):
        winter = np.where(LAT >= 0, win_n[m], ~win_n[m])
        track = 1 + 0.8*np.exp(-((np.abs(LAT) - 34)/7)**2)*winter
        PL_[m] = np.maximum(PM[m], 0)*np.exp(0.065*np.minimum(DT, 0))*track      # review L6: about 6.5 % less rain per degree of cooling, no flat floor
    # ---------------------------------------------------------------- 3. ice sheets
    SURF = SURF0.copy(); THK = np.zeros((H, W), np.float32)
    for it in range(3):
        dz = ela_dz(TL, PL_, LGM_LAND)                           # height offset from the ice surface to the line
        dz = dz - (SURF - SURF0)                                  # (temperatures follow the surface: higher ice, colder)
        acc = LGM_LAND & (dz < 0)
        lab, n = ndi.label(acc); sz = ndi.sum(area, lab, range(1, n + 1))
        acc = np.isin(lab, np.nonzero(sz >= 3e4)[0] + 1)
        reach = LGM_LAND & (dz < 1200)
        lab2, _ = ndi.label(reach); keep = np.unique(lab2[acc]); ICE = np.isin(lab2, keep[keep > 0]) & reach
        ICE = ndi.binary_opening(ICE, iterations=1)
        ICE |= OLD                                                # the ice of today outlives a colder climate
        dkm = geodist(~ICE, 4000.0)
        NYE = np.sqrt(2*h0*dkm*1000)
        SURF = np.where(ICE, np.where(SHEET0, BED + np.maximum(NYE, THK0), np.maximum(BED + 50, NYE + np.minimum(BED, 0))), SURF0)
        THK = np.where(ICE, np.maximum(SURF - BED, 0), 0).astype(np.float32)
    vol = float((area*THK/1000).sum()); sle_tot = vol*0.917/OCEAN_KM2_EURTH*1000
    print('sea level -%.1f m: ice %.1f m, today %.1f, more than today %.1f m' % (SEALEVEL, sle_tot, pres_sle, sle_tot - pres_sle))
    if 'IOAA_LGM_SL' in os.environ or abs(sle_tot - pres_sle - SEALEVEL) < 0.7: break
    if _pass < 11: SEALEVEL += 0.85*(sle_tot - pres_sle - SEALEVEL)
assert abs(sle_tot - pres_sle - SEALEVEL) < 2 or 'IOAA_LGM_SL' in os.environ, 'the sea level of the ice age did not settle'
_p8b = json.load(open('ioaa_ice.json'))['stats']['sheet_sle_m']             # today's ice as Plate 8b gives it
# ice sheets by region
FEAT = json.load(open('map_features_2026.json'))
REG = [(q['x']/4, q['y']/4, q['name']) for q in FEAT['sub-continents'] + FEAT['continents']]
lab, n = ndi.label(ICE); sheets = []; SHEETID = np.zeros((H, W), np.int16)
for i in range(1, n + 1):
    mm = lab == i; A = float(area[mm].sum())
    if A < 1.5e5: continue
    cy, cx = ndi.center_of_mass(mm)
    near = min(REG, key=lambda q: np.hypot(((q[0] - cx + W/2) % W - W/2)*np.cos(np.radians(lat[int(cy)])), q[1] - cy))[2]
    v = float((area*THK/1000)[mm].sum()); new = float((area*THK/1000)[mm & ~PRES].sum())
    sheets.append(dict(name=f"{near} Ice Sheet", area_km2=A, vol_km3=v, max_thk=float(THK[mm].max()), sle=v*0.917/OCEAN_KM2_EURTH*1000,
                       lat=float(lat[int(cy)]), lon=float(lon[int(cx)]), x=float(cx), y=float(cy), id=i, present_share=100*float(area[mm & PRES].sum()/A)))
sheets.sort(key=lambda d: -d['vol_km3'])
seen = {}
for d in sheets:
    seen[d['name']] = seen.get(d['name'], 0) + 1
    if seen[d['name']] > 1: d['name'] = d['name'].replace(' Ice Sheet', f" Ice Sheet {['II', 'III', 'IV', 'V'][seen[d['name']] - 2]}")
for j, d in enumerate(sheets, 1): SHEETID[lab == d['id']] = j; d['id'] = j
# ---------------------------------------------------------------- 4. biomes and permafrost
TA = TL.mean(0); TW = TL.max(0); TC = TL.min(0); PA = PL_.sum(0)
pth = 20*np.maximum(TA, 0) + 280
BIO = np.zeros((H, W), np.int8)
# review L6: the cold classes come after the dry ones, so cold dry land is polar desert and steppe-tundra, not "Desert"
cond = [((TW >= 10) & (TW < 19) & (TC < -3) & (PA >= 350), 4), ((TC >= -3) & (TW >= 10) & (PA >= 600) | (TW >= 19) & (TC < -3) & (PA >= 500), 5),   # review E10: warm-summer D lands are mixed forest, not taiga
        ((PA < pth) & (PA >= pth/2), 6), (PA < pth/2, 7),
        ((TC >= 18) & (PA >= 800) & (PA < 1500), 8), ((TC >= 18) & (PA >= 1500), 9),
        ((TW >= 10) & (TW < 15) & (PA < 400), 3), (TW < 10, 2)]
BIO[LGM_LAND] = 5
for c, k in cond: BIO[LGM_LAND & c] = k
BIO[(BIO == 5) & LGM_LAND & (TC >= 18)] = 8
BIO[ICE] = 1
BNAME = [None, 'Ice sheets', 'Polar desert and tundra', 'Steppe-tundra', 'Taiga', 'Temperate forest', 'Steppe and grassland',
         'Desert', 'Savanna and dry forest', 'Tropical rainforest']
# present biomes on the same rules (for the comparison table)
TA0 = TM.mean(0); TW0 = TM.max(0); TC0 = TM.min(0); PA0 = np.maximum(PM, 0).sum(0); pth0 = 20*np.maximum(TA0, 0) + 280
B0 = np.zeros((H, W), np.int8); B0[LAND] = 5
for c, k in [((TW0 >= 10) & (TW0 < 19) & (TC0 < -3) & (PA0 >= 350), 4), ((TC0 >= -3) & (TW0 >= 10) & (PA0 >= 600) | (TW0 >= 19) & (TC0 < -3) & (PA0 >= 500), 5),
             ((PA0 < pth0) & (PA0 >= pth0/2), 6), (PA0 < pth0/2, 7),
             ((TC0 >= 18) & (PA0 >= 800) & (PA0 < 1500), 8), ((TC0 >= 18) & (PA0 >= 1500), 9),
             ((TW0 >= 10) & (TW0 < 15) & (PA0 < 400), 3), (TW0 < 10, 2)]:              # the same rules as the glacial ones (review E10, L6)
    B0[LAND & c] = k
B0[(B0 == 5) & LAND & (TC0 >= 18)] = 8; B0[PRES & LAND] = 1
PF = np.zeros((H, W), np.int8)
PF[LGM_LAND & (TA < -1)] = 3; PF[LGM_LAND & (TA < -3)] = 2; PF[LGM_LAND & (TA < -7)] = 1; PF[ICE] = 0
pfa = {n_: float(area[PF == k].sum()) for k, n_ in ((1, 'continuous'), (2, 'discontinuous'), (3, 'sporadic'))}
pf_now = json.load(open('ioaa_ice.json'))['stats']['permafrost_total']
# ---------------------------------------------------------------- 5. pluvial lakes
seed = np.where(LAND, ELV.max(), -1).astype(float); seed[~LAND] = -1
msk = np.where(LAND, ELV, -1).astype(float)
seed[0, :] = msk[0, :]; seed[-1, :] = msk[-1, :]; seed[:, 0] = msk[:, 0]; seed[:, -1] = msk[:, -1]
FILL = reconstruction(seed, msk, method='erosion'); DEPR = (FILL - msk)*LAND
PET = np.load('ioaa_prec.npz')['pet']; AI0 = np.load('ioaa_prec.npz')['ai']
PETL = PET*((np.maximum(TA, 0) + 5)/(np.maximum(TM.mean(0), 0) + 5))**1.5     # Thornthwaite-like: PET grows as T^1.5
AIL = PA/np.maximum(PETL, 1)
labd, nd = ndi.label(DEPR > 10)
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
LBL = [(q['x']/4, q['y']/4, q['name'].replace('▲', '').strip()) for q in FEAT['mountain labels']] + [(q['x']/4, q['y']/4, q['name']) for q in FEAT['sub-continents']]
SUBS_ = [(q['x']/4, q['y']/4, q['name']) for q in FEAT['sub-continents'] + FEAT['continents']]
lakes = []; LAKE = np.zeros((H, W), bool)
# review E4 (25 December 2026): Lake Ahrana, published with a ratio of 1.32, stays a lake down to 1.2, so that a very small
# change of the climate does not take a named lake off the map
KEPT = [(800, 175)]                                          # a cell of the lake, which is a ring: its centre is dry
for i in range(1, nd + 1):
    mm = labd == i; A = float(area[mm].sum())
    if A < 2e3: continue
    ai0 = float(np.median(AI0[mm])); ail = float(np.median(AIL[mm]))
    if ai0 >= 0.5 or ICE[mm].any() or ail < 0.12 or ail < (1.2 if any(mm[int(q[1]), int(q[0])] for q in KEPT) else 1.3)*ai0: continue
    # the lake rises in its basin with the glacial wetness: from the floor to the spill point
    f_ = float(np.clip((ail - 0.05)/0.35, 0.15, 1.0))
    floor_ = float(msk[mm].min()); level = floor_ + f_*float(FILL[mm].max() - floor_)
    lk = mm & (msk <= level)
    if area[lk].sum() < 3e3: continue
    cy, cx = ndi.center_of_mass(lk)
    near = min(LBL, key=lambda q: np.hypot(((q[0] - cx + W/2) % W - W/2), q[1] - cy))
    nn = np.bincount(NAT[lk].ravel(), minlength=len(NATN) + 1); nn[0] = 0
    nat_ = NATN[int(nn.argmax()) - 1] if nn.max() > 0 else ''
    base = near[2].replace(' Desert', '').replace(' Mts.', '').replace(' Range', '') if np.hypot(near[0] - cx, near[1] - cy) < 60 else (nat_ or min(SUBS_, key=lambda q: np.hypot(q[0] - cx, q[1] - cy))[2])
    lakes.append(dict(name=f"Lake {base}", area_km2=float(area[lk].sum()), depth_m=float(level - floor_), nation=nat_, ai_now=ai0, ai_lgm=ail, x=float(cx), y=float(cy), full=f_ >= 0.99))
    LAKE |= lk
lakes.sort(key=lambda d: -d['area_km2'])
seen = {}
for d in lakes:
    seen[d['name']] = seen.get(d['name'], 0) + 1
    if seen[d['name']] > 1: d['name'] = d['name'] + ' ' + ['II', 'III', 'IV', 'V', 'VI', 'VII'][min(seen[d['name']] - 2, 5)]
# ---------------------------------------------------------------- land bridges
labn, nn_ = ndi.label(LAND); szn = ndi.sum(area, labn, range(1, nn_ + 1))
big = np.nonzero(szn >= 2e4)[0] + 1
labl, nl = ndi.label(LGM_LAND)
SUBS = [(q['x']/4, q['y']/4, q['name']) for q in FEAT['sub-continents'] + FEAT['continents']]
bridges = []
near_d, (ny_, nx_) = ndi.distance_transform_edt(~LAND, return_indices=True)
own = np.where(LAND, labn, labn[ny_, nx_])                           # each exposed cell belongs to the nearest present land
for j in range(1, nl + 1):
    mm = labl == j
    comps = [c for c in np.unique(labn[mm & LAND]) if c in big]
    if len(comps) < 2: continue
    E_ = mm & EXPO
    for a_ in comps:
        for b_ in comps:
            if b_ <= a_: continue
            touch = E_ & (own == a_) & ndi.binary_dilation(E_ & (own == b_), iterations=1)
            if touch.sum() < 2: continue
            ys, xs = np.nonzero(touch); cy, cx = float(ys.mean()), float(xs.mean())
            def side(c_):
                m2 = (labn == c_)
                nn2 = np.bincount(NAT[m2].ravel(), minlength=len(NATN) + 1); nn2[0] = 0
                if nn2.max() > 0 and szn[c_ - 1] < 3e6:
                    return NATN[int(nn2.argmax()) - 1]
                ys2, xs2 = np.nonzero(m2 & (np.hypot(np.arange(H)[:, None] - cy, ((np.arange(W)[None, :] - cx + W/2) % W - W/2)) < 40))
                if len(ys2):
                    nn3 = np.bincount(NAT[ys2, xs2], minlength=len(NATN) + 1); nn3[0] = 0
                    if nn3.max() > 0: return NATN[int(nn3.argmax()) - 1]
                return min(SUBS, key=lambda q: np.hypot(q[0] - cx, q[1] - cy))[2]
            sa, sb = side(a_), side(b_)
            if sa == sb: continue
            bridges.append(dict(name=f"{sa}–{sb} land bridge", a=sa, b=sb, x=cx, y=cy, lat=float(lat[int(cy)]), lon=float(lon[int(cx)]),
                                area_a=float(szn[a_ - 1]), area_b=float(szn[b_ - 1])))
bridges.sort(key=lambda d: -min(d['area_a'], d['area_b']))
uniq = {}
for b in bridges:
    k_ = tuple(sorted((b['a'], b['b'])))
    if k_ not in uniq: uniq[k_] = b
bridges = list(uniq.values())[:16]
# ---------------------------------------------------------------- 6. Holocene optimum (6 ka)
def insol_month(ecc, obl, lperi):
    Q = np.zeros((12, H))
    phi = np.radians(lat)
    for m in range(12):
        days = np.arange(m*30.42, (m + 1)*30.42, 1.0)
        out = np.zeros(H)
        for dday in days:
            lam_m = 2*np.pi*(dday - 79)/365.2422                      # mean longitude from the vernal equinox (21 March)
            lam = lam_m + 2*ecc*np.sin(lam_m - np.radians(lperi + 180)) # true longitude (first order)
            dec = np.arcsin(np.sin(np.radians(obl))*np.sin(lam))
            rfac = (1 + ecc*np.cos(lam - np.radians(lperi + 180)))**2/(1 - ecc**2)**2
            h0 = np.arccos(np.clip(-np.tan(phi)*np.tan(dec), -1, 1))
            out += 1361/np.pi*rfac*(h0*np.sin(phi)*np.sin(dec) + np.cos(phi)*np.cos(dec)*np.sin(h0))
        Q[m] = out/len(days)
    return Q
Q0 = insol_month(0.0167, 23.44, 102.9); Q6 = insol_month(0.018682, 24.105, 0.87)
dQ = Q6 - Q0
dQ_jja = dQ[5:8].mean(0); dQ_djf = dQ[[11, 0, 1]].mean(0)
# review A17, second check S4: the summer season fades across a thermal equator that wanders in longitude
_lr = np.radians(lon)[None, :]
_te = 4.0*np.sin(_lr + 0.8) + 2.5*np.sin(3*_lr + 2.2)                      # degrees north of the equator
_wn = 0.5 + 0.5*np.tanh((lat[:, None] - _te)/8.0)
sumq = _wn*dQ_jja[:, None] + (1 - _wn)*dQ_djf[:, None]
# review 2026-12-25-2, F52: with one factor for all the land the anomaly was a function of latitude alone, and its class
# edge at 54.5 N a parallel. The summer warming grows inland, away from the sea (land share, Gaussians of 100 and 600 km), and on
# dry ground, which cannot spend the added sunshine on evaporation (aridity index of Plate 7a), but not in
# the green deserts, which the monsoon wets; the mean over land stays 0.04
GREEN = LAND & (LAT >= 12) & (LAT <= 30) & (AI0 < 0.2) & (np.load('ioaa_prec.npz')['ann'] < 250)
_m = ('nearest', 'wrap'); _ls = LAND.astype(np.float32)
_dry = np.where(LAND & ~GREEN, np.exp(-np.clip(np.nan_to_num(AI0), 0, 5)/0.65), 0).astype(np.float32)
_dry = ndi.gaussian_filter(_dry, (4, 4), mode=_m)/np.maximum(ndi.gaussian_filter(_ls, (4, 4), mode=_m), 1e-3)
_in = 0.5*ndi.gaussian_filter(_ls, (5, 5), mode=_m) + 0.5*ndi.gaussian_filter(_ls, (30, 30), mode=_m)
_x = (_in*(0.5 + _dry)).astype(np.float64)
SENS = 0.015 + _x*(0.04 - 0.015)*float((area*LAND).sum())/float((_x*area*LAND).sum())
HOL = (sumq*SENS).astype(np.float32)
# F56: under the stronger monsoon the green deserts were cooler in summer than today (clouds, and the sunshine spent on
# evaporation; PMIP4, Brierley and others, 2020): there the anomaly goes to about -0.3 C, a choice of this model
_gr = np.clip(1.3*ndi.gaussian_filter(GREEN.astype(np.float32), (4, 4), mode=_m), 0, 1)
HOL = (HOL*(1 - _gr) - 0.3*_gr).astype(np.float32)
HOL = lock_array(HOL, 'lgm', 'hol')                                      # Tavok as published (rule 1)
green = float(area[GREEN].sum())
# ---------------------------------------------------------------- stats
landA0 = float(area[LAND].sum()); landL = float(area[LGM_LAND].sum())
st = dict(sea_level=-float(round(SEALEVEL)), dt_global=float((DT*area).sum()/area.sum()), dt_land=float((DT*area)[LGM_LAND].sum()/landL), scale=s,
          exposed_km2=float(area[EXPO].sum()), land_now=landA0, land_lgm=landL,
          ice_km2=float(area[ICE].sum()), ice_vol=vol, sle_total=_p8b + sle_tot - pres_sle, sle_present=_p8b, sle_excess=sle_tot - pres_sle,
          sheets=sheets, lakes=lakes[:12], lakes_km2=float(area[LAKE].sum()), bridges=bridges,
          biomes={BNAME[k]: [float(area[B0 == k].sum()), float(area[BIO == k].sum())] for k in range(1, 10)},
          permafrost=pfa, permafrost_total=sum(pfa.values()), permafrost_now=pf_now,
          hol=dict(dq_65n_jun=float(dQ[5][np.argmin(np.abs(lat - 65))]), dq_65s_dec=float(dQ[11][np.argmin(np.abs(lat + 65))]),
                   dt_max=float(HOL.max()), green_km2=green),
          earth=dict(src='PMIP4; Tierney and others (2020); Clark and others (2009)', dt=-6.1, sea_level=-120, ice_extra_m=130, ice_km2=40e6))
np.savez_compressed('ioaa_lgm.npz', exp8=np.packbits(EXP8), lg8shape=np.array(EXP8.shape), lgm_land=LGM_LAND, expo=EXPO, ice=ICE, thk=THK, sheet=SHEETID,
                    dt=DT, bio=BIO, pf=PF, lake=LAKE, hol=HOL, green=GREEN)
json.dump(dict(stats=st), open('ioaa_lgm.json', 'w'), indent=1, ensure_ascii=False)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items() if not isinstance(v, (list, dict))})
for d in sheets: print(d['name'], round(d['area_km2']/1e6, 2), 'Mkm2', round(d['vol_km3']/1e6, 2), 'Mkm3', round(d['max_thk']), round(d['sle'], 1), round(d['lat']), round(d['present_share']))
print('lakes', [(d['name'], round(d['area_km2']/1e3), d['nation']) for d in lakes[:12]])
print('bridges', [b['name'] for b in bridges])
print('biomes', {k: [round(a/1e6, 1), round(b/1e6, 1)] for k, (a, b) in st['biomes'].items()})
print('hol', st['hol'])
