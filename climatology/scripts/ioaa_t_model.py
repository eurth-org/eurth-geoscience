"""Temperature fields for IOAA Plate 1 (1991-2020 normals), from the energy-balance model on the full-resolution map.

1. The seasonal EBM (ebm.py, fitted by ebm_calibrate.py) runs on Eurth's and Earth's geography at the 1991-2020 mean CO2.
2. Monthly means are brought to sea level (+6.5 K/km of the 2-degree cell's mean elevation).
3. Downscaling to 2000 x 4000: bicubic interpolation plus a land-sea term (the model's own contrast between land and
   sea at each latitude and month, applied to the full-resolution coastline), then the lapse rate (6.5 K/km) on the
   full-resolution relief. On the southern ice sheet the relief grid is replaced by the map's elevation bands (the grid
   held it at a flat 6.1-6.6 km, which made the ice 20-40 C too cold and, through step 5, lifted all other land by +6 C).
4. Seasonal contrast amplified inland and on coasts downwind of continents (westerly fetch, 30-70 degrees).
5. Land and ocean means are matched to Eurth's 1991-2020 values (ebm_results.json), which
   come from the observed Earth plus the model difference Eurth - Earth. The land offset grows with the distance from
   the sea (e-folding 150 km): coasts and small islands follow the sea around them.
6. Consistency with the Koppen map of Eurth (the map of record): smooth corrections of the coldest and warmest month
   (at most 15 C), then an exact pass on the 20 km grid (at most 6 C); conflicts listed in ioaa_t_conflicts.json.
Outputs ioaa_t.npz (annual mean, warmest and coldest month, January, July, monthly means at 1000 x 2000) and
ioaa_t_zonal.json (latitude profiles of Eurth and Earth).
"""
from ioaa_kmap import kmap
import numpy as np, json, sys, cv2
sys.path.insert(0, '.')
from ebm import run, gmean, P, LAT, NX, NY
from ebm_inputs import earth, eurth
from scipy import ndimage as ndi
from geodist import geodist
from tavok_lock import lock, lock_array, touches

fit = json.load(open('ebm_fit.json')); R = json.load(open('ebm_results.json'))
Q = dict(P, A=fit['A'], a2=fit['a2'], D=fit['D'], C_land=fit['C_land'], a_snow=fit['a_snow'])
CO2 = 375.0
MON = np.cumsum([0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
def monthly(out): return np.stack([out[MON[m]:MON[m+1]].mean(0) for m in range(12)])

geoE = eurth('.'); landc, icec, elevc, desc = geoE
outE = run(*geoE, Q, years=15, co2=CO2)
geoT = earth(); outT = run(*geoT, Q, years=15, co2=CO2)
mE = monthly(outE) + 6.5*elevc[None]            # sea-level monthly means, 90 x 180
mT = monthly(outT)
# ---------------------------------------------------------------- downscaling
H, W = 2000, 4000
lv = np.load('lv_new.npy'); land_hr8 = lv >= 1
land_hr = cv2.resize(land_hr8.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
elev = np.load('e_final.npy').astype(np.float32)/1000.0          # km, 2000 x 4000
# the relief grid holds the southern ice sheet at a flat 6.1-6.6 km, also where the map's elevation bands (lv_new) put it
# at 0-50 m, 50-500 m, 500-2000 m or 2000-4000 m. On the ice the elevation is taken from the map's bands (mid-points,
# smoothed over about 50 km), as in the EBM; elsewhere the relief agrees with the bands and is kept.
_lv = cv2.resize(lv.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST)
_mid = np.array([0, 0.025, 0.275, 1.25, 3.0, 5.0, 6.75, 8.25], np.float32)[np.clip(_lv, 0, 7)]
_lat = 90 - (np.arange(H) + 0.5)*180/H
_ice = (_lv >= 1) & (_lat[:, None] < -50) & (elev > 5.5)
_ms = ndi.gaussian_filter(_mid, 5)/np.maximum(ndi.gaussian_filter((_lv >= 1).astype(np.float32), 5), 1e-3)
elev = np.where(_ice, _ms, elev).astype(np.float32)
print('ice-sheet pixels re-levelled:', int(_ice.sum()), 'mean elevation %.2f km' % float(elev[_ice].mean()))
np.save('ioaa_elev.npy', (elev*1000).astype(np.float32))          # elevation used by all IOAA plates (m)
up = lambda a: cv2.resize(a.astype(np.float32), (W, H), interpolation=cv2.INTER_CUBIC)
land_up = up(landc)
lat_hr = 90 - (np.arange(H) + 0.5)*180/H
def slope(Tm):                                    # land-sea contrast by latitude (K per unit land fraction)
    b = np.zeros(NY)
    for j in range(NY):
        l = landc[j]
        if l.std() < 0.05: continue
        b[j] = np.cov(Tm[j], l)[0, 1]/l.var()
    b = ndi.gaussian_filter1d(b, 2.0)
    return np.interp(lat_hr[::-1], LAT[::-1], b[::-1])[::-1]
TM = np.zeros((12, H, W), np.float32)
for m in range(12):
    b = slope(mE[m])
    TM[m] = up(mE[m]) + b[:, None]*(land_hr - land_up) - 6.5*elev*(land_hr > 0.5)
# ---------------------------------------------------------------- corrections
# a) latitude bias: the diffusive EBM makes the tropics too warm and the high latitudes too cold. The bias is measured on
#    the Earth (model minus observed zonal means, 1991-2020) and removed from Eurth: Eurth = observed Earth + model difference.
OBS_LAT=np.array([90,80,70,60,50,40,30,20,10,0,-10,-20,-30,-40,-50,-60,-70,-80,-90])
OBS_T=np.array([-18,-16,-10,-2,5,13,19,24.5,26.5,26.5,25.5,23.5,19,13.5,6,-1,-12,-30,-49])
annT_z=mT.mean(0).mean(1)
bias=np.interp(LAT[::-1],OBS_LAT[::-1],OBS_T[::-1])[::-1]-annT_z
bias_hr=np.interp(lat_hr[::-1],LAT[::-1],ndi.gaussian_filter1d(bias,1.5)[::-1])[::-1]
TM+=bias_hr[None,:,None]
# c) ocean currents (the EBM has none): warm western-boundary currents along the east coasts of continents, cold currents
#    and upwelling along their west coasts in the subtropics; in middle-high latitudes the eastern side of each ocean
#    (west coasts of continents) is warmer, the western side colder, as with the North Atlantic Drift and the Labrador Sea.
def side_dist(Lm):
    Hh,Ww=Lm.shape; dE=np.full((Hh,Ww),1e9,np.float32); dW=np.full((Hh,Ww),1e9,np.float32); xs=np.arange(Ww)
    for i in range(Hh):
        idx=np.nonzero(Lm[i])[0]
        if len(idx)==0: continue
        ext=np.concatenate([idx-Ww,idx,idx+Ww])
        k=np.searchsorted(ext,xs)
        dE[i]=(ext[np.clip(k,0,len(ext)-1)]-xs); dW[i]=(xs-ext[np.clip(k-1,0,len(ext)-1)])
    return dE*10.0*np.cos(np.radians(lat_hr))[:,None],dW*10.0*np.cos(np.radians(lat_hr))[:,None]   # km
Lb=land_hr>0.5
# review B2: an island of one cell must not warm the sea on one side and cool it on the other; the row walk is done on
# the land masses of 40,000 km2 or more, and its distances are smoothed across rows (no steps between neighbouring rows)
_lab,_n=ndi.label(Lb); _sz=np.bincount(_lab.ravel()); _big=(_sz>=400); _big[0]=False
dE,dW=side_dist(_big[_lab])
_rs=lambda D: ndi.gaussian_filter(np.minimum(D,8000.0),(15,2),mode=('nearest','wrap'))
dE,dW=_rs(dE),_rs(dW)
al=np.abs(lat_hr)[:,None]
sub=np.exp(-((al-28)/14)**2); mid=np.exp(-((al-55)/11)**2)
CUR=(sub*(2.5*np.exp(-dW/900)-3.5*np.exp(-dE/700))+mid*(4.0*np.exp(-dE/1500)-3.0*np.exp(-dW/1000))).astype(np.float32)
CUR[Lb]=0
CUR=ndi.gaussian_filter(CUR,12)
dsea0=geodist(~Lb,3000.0)                       # km inland, on the sphere (review D)
CUR=np.where(Lb,CUR*np.exp(-dsea0/400.0),CUR)
TM+=CUR[None]
# b) continentality: the 2-degree model smooths the land-sea contrast of the seasons; the seasonal anomaly over land is
#    amplified with the distance from the sea (Earth: annual range 10-15 C on coasts, 40-60 C in Siberian interiors)
#    In middle latitudes the westerlies carry continental air to the east coasts (Boston, Vladivostok: annual range
#    25-40 C against 12-15 C on the west coasts at the same latitude), so the distance used there is the larger of the
#    distance from the sea and 70 % of the fetch over land upwind (westward), weighted by the westerly belt (30-70 deg).
dsea=geodist(~(land_hr>0.5),3000.0)               # km from the sea, on the sphere (review D)
_, fetchW = side_dist(~Lb)
# review B1: the fetch walked along one row jumps between a row that touches a bay and the row beside it; it is smoothed
# across rows (about 300 km) so the seasonal amplitude changes gradually
fetchW = ndi.gaussian_filter(np.minimum(fetchW, 6000.0), (15, 3), mode=('nearest', 'wrap'))
wwest = np.exp(-((al - 50)/18)**2)
deff = np.where(Lb, np.maximum(dsea, wwest*0.7*np.minimum(fetchW, 6000.0)), 0).astype(np.float32)
del fetchW
# review F4: the amplification is weaker in the low latitudes (Earth: largest annual range near 30 degrees about 25 C)
latf = 0.35 + 0.65*np.clip((al - 15)/35, 0, 1)
fcont=(1+2.2*latf*(1-np.exp(-deff/900.0))).astype(np.float32)
_ann=TM.mean(0)
TM=_ann[None]+(TM-_ann[None])*fcont[None]
del _ann
# c2) physical limits of monthly means that the linear amplification overshoots: the hottest deserts of the Earth
#     have monthly means of 39-41 C (Death Valley, Lut), the top of the Antarctic plateau about -68 C in winter
#     ice surfaces (ice caps of the Koppen map and the southern ice sheet) cannot warm the air above about -1 C in
#     the monthly mean: the energy goes into melting (Antarctic coasts: warmest month about 0 C)
_K = kmap(W, H)
# review F10: the ice surface is the ice cap class (EF) and the unclassified land of the southern ice sheet, not all land
# south of 62 S whatever its class
_ICEM = (land_hr > 0.5) & ((_K == 29) | ((lat_hr[:, None] < -62) & (_K < 0)))
# second check S8: the cap reaches no classed land that is not ice (it left ET beside the ice caps below 0 C all year)
ICE_T = ndi.gaussian_filter(_ICEM.astype(np.float32), 2)*(_ICEM | (_K < 0))
_ICE_IDX = np.nonzero(ICE_T > 0.01)
def limits(TM):
    TM = np.array(TM, dtype=np.float32, copy=True)
    for m in range(TM.shape[0]):                                          # month by month: less memory
        t = TM[m]
        hi = t > 34; t[hi] = 34 + 7*np.tanh((t[hi] - 34)/7)
        lo = t < -50; t[lo] = -50 - 20*np.tanh((-50 - t[lo])/20)
        v = t[_ICE_IDX]; w = ICE_T[_ICE_IDX]
        c = np.where(v > -3, -3 + 2*np.tanh((v + 3)/2), v)                 # at most -1 C
        t[_ICE_IDX] = v*(1 - w) + c*w
    return TM
# ---------------------------------------------------------------- calibration to Eurth's 1991-2020 means (global, and the land-ocean difference)
cosl = np.cos(np.radians(lat_hr))[:, None]*np.ones((1, W))
L = land_hr > 0.5
target = R['eurth_1991_2020']
# land offset: coasts follow the adjacent sea (weight rising with the distance from the sea, e-folding 150 km), so small
# islands and maritime coasts are not lifted above the sea around them
wl = ndi.gaussian_filter(L.astype(np.float32), 3)*(1 - np.exp(-geodist(~L, 1500.0)/150.0))

fl = float(cosl[L].sum()/cosl.sum())
TM0 = TM.copy(); OFF = np.zeros_like(TM[0])
for it in range(40):
    TM = limits(TM0 + OFF[None])
    ann = TM.mean(0)
    ml = float((ann*cosl)[L].sum()/cosl[L].sum()); mo = float((ann*cosl)[~L].sum()/cosl[~L].sum())
    # keep Eurth's global mean (15.1 C) and its land-ocean difference (ebm_results.json)
    dd = (target['land'] - target['ocean']) - (ml - mo)
    dg = target['glob'] - (fl*ml + (1 - fl)*mo)
    dl, do = dg + (1 - fl)*dd, dg - fl*dd
    OFF += wl*dl + (1 - wl)*do
TM = limits(TM0 + OFF[None]); del TM0
print('calibration offset: land interior %+.2f, ocean %+.2f' % (float(np.median(OFF[L & (wl > 0.95)])), float(np.median(OFF[~L]))))
# ---------------------------------------------------------------- consistency with the Koppen map of Eurth (map of record)
# As in climate atlases built from station data (WorldClim, CRU) and in reanalyses, the physical field above is the first
# guess and the observations correct it: on Eurth the observations are the Koppen map (cls3.npy). Each land cell must meet
# the temperature thresholds of its class (Beck et al. 2018): coldest month >= 18 C (A), > 0 C (C), <= 0 C (D), warmest
# month > 10 C (A-D) or <= 10 C (E; EF <= 0 C), warmest >= 22 C (a) or < 22 C with >= 4 months >= 10 C (b) or fewer (c, d),
# coldest < -38 C (d), annual mean >= 18 C (Bh) or < 18 C (Bk). The correction is a shift plus a change of the annual
# range (dT_m = c0 + c1 s_m, s_m the month's position between the coldest and the warmest month): the smoothest
# correction that meets the map, found by alternating projections (smoothing over about 30 km, then each cell brought
# back within the bounds of its class, and shrunk by 15 % at each step, so that cells that already meet their class keep
# the physical values). Corrections are limited to 15 C: beyond that the map contradicts the relief (hot desert or
# rainforest classes on plateaus 3-4 km high) and the cell keeps the physical value.
def bound_tables():
    from classes import C as KC
    inf = 1e9; n = len(KC)
    lo = {k: np.full(n + 1, -inf, np.float32) for k in ('c', 'h', '4', 'm')}
    hi = {k: np.full(n + 1, inf, np.float32) for k in ('c', 'h', '4', 'm')}
    g = 0.3                                                                       # margin (C)
    for i, (code, *_r) in enumerate(KC):
        G = code[0]
        if G == 'E':
            hi['h'][i] = 10 - g
            if code == 'EF': hi['h'][i] = 0 - g
            else: lo['h'][i] = 0 + g
            continue
        if G != 'B': lo['h'][i] = 10 + g               # review F11: arid is tested before polar, so B has no summer bound
        if G == 'A': lo['c'][i] = 18 + g
        if G == 'B':
            if code[2] == 'h': lo['m'][i] = 18 + g
            else: hi['m'][i] = 18 - g
        if G in 'CD':
            if G == 'C': lo['c'][i] = 0 + g; hi['c'][i] = 18 - g
            else: hi['c'][i] = 0 - g
            t = code[2]
            if t == 'a': lo['h'][i] = 22 + g
            else:
                hi['h'][i] = 22 - g
                if t == 'b': lo['4'][i] = 10 + g
                else: hi['4'][i] = 10 - g
                if G == 'D' and t == 'c': lo['c'][i] = -38 + g
                if t == 'd': hi['c'][i] = -38 - g
    return lo, hi, n


def koppen_consistency(TM):
    from classes import C as KC
    Kc = _K.copy()
    _, (iy, ix) = ndi.distance_transform_edt(~(Kc >= 0), return_indices=True)
    Kc = np.where(L & (Kc < 0), Kc[iy, ix], Kc); del iy, ix
    lo, hi, n = bound_tables()
    idx = np.where(L & (Kc >= 0), Kc, n).astype(np.int16)
    B = {k: (lo[k][idx], hi[k][idx]) for k in lo}
    m8 = L.astype(np.float32); den = np.maximum(ndi.gaussian_filter(m8, 3), 1e-3)
    lsm = lambda F: ndi.gaussian_filter(F*m8, 3)/den*m8
    Ts = np.sort(TM, axis=0); tc, th, t4 = Ts[0], Ts[11], Ts[8]; del Ts
    mat = TM.mean(0); mid = (th + tc)/2; half = np.maximum((th - tc)/2, 0.5)
    s4 = np.clip((t4 - mid)/half, -1, 1)
    sm = np.clip((mat - mid)/half, -1, 1)
    def viol(a, b):
        r = np.zeros(tc.shape, bool)
        for x, k in ((tc + a, 'c'), (th + b, 'h'), (t4 + a*(1 - s4)/2 + b*(1 + s4)/2, '4'), (mat + a*(1 - sm)/2 + b*(1 + sm)/2, 'm')):
            r |= (x < B[k][0] - 0.01) | (x > B[k][1] + 0.01)
        return float((r*cosl)[L].sum()/cosl[L].sum()*100)
    # alternating projections (POCS): the corrections of the coldest (a) and warmest month (b) are smoothed, then
    # brought back inside the bounds of the class; they converge to the smoothest corrections that meet the map
    A_ = np.zeros_like(tc); B_ = np.zeros_like(tc)
    print('Koppen temperature violations before: %.1f %% of land' % viol(A_, B_))
    def project(A_, B_):
        A_ = np.clip(A_, B['c'][0] - tc, B['c'][1] - tc); B_ = np.clip(B_, B['h'][0] - th, B['h'][1] - th)
        for k, x, sw in (('4', t4, s4), ('m', mat, sm)):
            v = x + A_*(1 - sw)/2 + B_*(1 + sw)/2
            d = np.where(v < B[k][0], B[k][0] - v, np.where(v > B[k][1], B[k][1] - v, 0))
            A_ += d; B_ += d
        # review F9: the adjustments must not undo the first step
        A_ = np.clip(A_, B['c'][0] - tc, B['c'][1] - tc); B_ = np.clip(B_, B['h'][0] - th, B['h'][1] - th)
        return A_*m8, B_*m8
    CAP = 15.0                                   # larger corrections would contradict the relief (see the notes)
    for it in range(120):
        A_, B_ = project(A_, B_)
        A_ = np.clip(A_, -CAP, CAP); B_ = np.clip(B_, -CAP, CAP)
        if it < 110: A_, B_ = 0.85*lsm(A_), 0.85*lsm(B_)       # the shrinking keeps the corrections local
    print('Koppen temperature violations after: %.1f %% of land' % viol(A_, B_))
    print('correction of the coldest month: p1 %.1f p99 %.1f; warmest: p1 %.1f p99 %.1f' % tuple(
        np.percentile(x[L], q) for x in (A_, B_) for q in (1, 99)))
    c0 = (A_ + B_)/2; c1 = (B_ - A_)/2
    for m in range(12): TM[m] += c0 + c1*np.clip((TM[m] - mid)/half, -1, 1)
    return TM
TM0P = TM.astype(np.float16)                                              # the physical field, before the map (its order is used below)
TM = koppen_consistency(TM)
# the corrections change the land mean a little (10.6 C against 10.8): it is kept, since the map is the record
ann = TM.mean(0)
ml = float((ann*cosl)[L].sum()/cosl[L].sum()); mo = float((ann*cosl)[~L].sum()/cosl[~L].sum())
print('after Koppen consistency: land %.2f, ocean %.2f' % (ml, mo))
ann = TM.mean(0)
glob = float((ann*cosl).sum()/cosl.sum())
nh = float((ann*cosl)[lat_hr > 0].sum()/cosl[lat_hr > 0].sum()); sh = float((ann*cosl)[lat_hr < 0].sum()/cosl[lat_hr < 0].sum())
warm = TM.max(0); cold = TM.min(0)
# ---------------------------------------------------------------- exact pass on the grid of the monthly normals
# The monthly normals (1000 x 2000, used by Plates 2-5) average 2 x 2 cells of the 10 km grid, which can mix two classes
# along their edges, and the smooth correction above leaves some edge cells just outside their class. A last pass,
# cell by cell and without smoothing, brings them inside (corrections up to 6 C). Cells that would need more are
# conflicts between the Koppen map and the relief (high plateaus mapped as hot or tropical climates): they keep the
# physical value and are listed in ioaa_t_conflicts.json.
MONR = np.stack([cv2.resize(TM[m], (2000, 1000), interpolation=cv2.INTER_AREA) for m in range(12)]).astype(np.float32)
def exact_pass(MONR, LIM=6.0):
    h, w = MONR.shape[1:]
    Lr = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (w, h), interpolation=cv2.INTER_NEAREST) > 0
    Kr = kmap(w, h)
    _, (iy, ix) = ndi.distance_transform_edt(~(Kr >= 0), return_indices=True); Kr = np.where(Lr & (Kr < 0), Kr[iy, ix], Kr)
    lo, hi, n = bound_tables()
    idx = np.where(Lr & (Kr >= 0), Kr, n).astype(np.int16)
    Bd = {k: (lo[k][idx], hi[k][idx]) for k in lo}
    need = lambda x, k: np.where(x < Bd[k][0], Bd[k][0] - x, np.where(x > Bd[k][1], Bd[k][1] - x, 0)).astype(np.float32)
    big = np.zeros((h, w), bool); size = np.zeros((h, w), np.float32)
    for it in range(16):
        Ts = np.sort(MONR, axis=0); tc, th, t4 = Ts[0], Ts[11], Ts[8]; mat = MONR.mean(0); del Ts
        a_, b_ = need(tc, 'c'), need(th, 'h')
        mag = np.maximum(np.abs(a_), np.abs(b_))
        if it == 0:
            big = mag > LIM; size = mag
            # small conflicts (fewer than 16 cells, about 6,000 km2) are corrected without limit: the revision of the map
            # (ioaa_koppen_revision.py) settles only the larger ones
            _l, _k = ndi.label(big, structure=np.ones((3, 3))); _s = np.bincount(_l.ravel()); _s[0] = 99
            big &= (_s >= 16)[_l]
        ok = ~big
        mid = (th + tc)/2; half = np.maximum((th - tc)/2, 0.5)
        c0, c1 = np.where(ok, (a_ + b_)/2, 0), np.where(ok, (b_ - a_)/2, 0)
        for m in range(12): MONR[m] += c0 + c1*np.clip((MONR[m] - mid)/half, -1, 1)
        Ts = np.sort(MONR, axis=0); t4 = Ts[8]; mat = MONR.mean(0); del Ts
        d = need(t4, '4'); d = np.where(d != 0, d, need(mat, 'm'))
        if it == 0:
            _b = np.abs(d) > LIM; _l, _k = ndi.label(_b, structure=np.ones((3, 3))); _s = np.bincount(_l.ravel()); _s[0] = 99
            big |= _b & (_s >= 16)[_l]; size = np.maximum(size, np.abs(d))
        MONR += np.where(~big, d, 0)[None]
    Ts = np.sort(MONR, axis=0)
    r = Lr & (Kr >= 0) & ((need(Ts[0], 'c') != 0) | (need(Ts[11], 'h') != 0) | (need(Ts[8], '4') != 0) | (need(MONR.mean(0), 'm') != 0))
    return MONR, r, big & Lr & (Kr >= 0), size, Kr
MONR0 = MONR.copy()
MONR, _rest, _conf, _size, _Kr = exact_pass(MONR)
# review of 22 December F1, third review W12: the pass leaves every cell that its class did not agree with on the threshold
# itself, so a third to three quarters of the land of many classes had one value (Csc: 74 % at a coldest month of 0.3 C).
# On the Earth the temperature leaves a threshold gradually away from the line where it is met. The cells within SPAN of a
# threshold are placed by rank on a density that falls evenly from the threshold to that of the cells beyond, as the rain
# is over the dryness threshold (Y9). The order is the field's own where it is not on the threshold; where it is, the
# distance from the land on the other side of the same threshold (so an isotherm keeps to the class edge) and the
# physical value
def open_thresholds(MONR, MONP, big, Kr, SPAN=3.0):
    h, w = MONR.shape[1:]
    # land only, as in exact_pass(): the map has a class on some coastal cells that are sea here (review F66)
    Lr = (Kr >= 0) & (cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (w, h), interpolation=cv2.INTER_NEAREST) > 0)
    lo, hi, n = bound_tables(); idx = np.where(Lr, Kr, n)
    pick = dict(c=lambda S, M: S[0], h=lambda S, M: S[11])
    pick['4'] = lambda S, M: S[8]; pick['m'] = lambda S, M: M.mean(0)
    THR = dict(c=(18, 0, -38), h=(22, 10), m=(18,)); THR['4'] = (10,)
    g = 0.3
    def move(key, M):
        S = np.sort(M, axis=0); x = pick[key](S, M); SP = np.sort(MONP, axis=0); xp = pick[key](SP, MONP); del S, SP
        dx = np.zeros((h, w), np.float32)
        for t in THR[key]:
            up = Lr & (np.abs(lo[key][idx] - (t + g)) < 1e-3); dn = Lr & (np.abs(hi[key][idx] - (t - g)) < 1e-3)
            for side, G, other in ((1, up, dn), (-1, dn, up)):
                G = G & ~big; v = side*(x - t); sel = G & (v < SPAN)
                if sel.sum() < 200: continue
                d = geodist(other, 1200.0, where=sel) if other.any() else np.full((h, w), 1200.0, np.float32)
                key_ = np.maximum(v, g)[sel] + 1.2*(1 - np.exp(-d[sel]/200.0)) + 0.6*np.tanh(side*(xp - t)[sel]/6.0)
                u = (np.argsort(np.argsort(key_)) + 0.5)/key_.size
                wd = SPAN - g; d1 = min(float((G & (v >= SPAN) & (v < SPAN + 1)).sum())/key_.size, 1.9/wd)
                d0 = 2/wd - d1; k = (d1 - d0)/wd
                y = (-d0 + np.sqrt(np.maximum(d0*d0 + 2*k*u, 0)))/k if abs(k) > 1e-6 else u*wd
                dx[sel] = side*(g + np.clip(y, 0, wd) - v[sel])
        return dx
    for key in ('h', '4', 'm', 'c'):
        dx = move(key, MONR)
        if key in 'ch':                                                    # the other end of the year keeps its value
            S = np.sort(MONR, axis=0); tc, th = S[0], S[11]; del S
            mid = (th + tc)/2; half = np.maximum((th - tc)/2, 0.5)
            for m in range(12):                                            # the cold end moves the cold half of the year alone, so the
                q = np.clip((MONR[m] - mid)/half, -1, 1)                    # months over 10 C (Cfb, Cfc) are not touched
                MONR[m] += dx*(np.maximum(-q, 0) if key == 'c' else (1 + q)/2)
        else: MONR += dx[None]
    return MONR
MONP = np.stack([cv2.resize(TM0P[m].astype(np.float32), (2000, 1000), interpolation=cv2.INTER_AREA) for m in range(12)]).astype(np.float32); del TM0P
MONR = open_thresholds(MONR, MONP, _conf, _Kr); del MONP
_c0 = _conf
MONR, _rest, _conf, _s2, _Kr = exact_pass(MONR)                             # a cell moved out of another limit comes back
_conf |= _c0; _size = np.maximum(_size, _s2)
# third check S8: a tundra's warmest month is over 0 C, but it need not be January or July, and the correction above
# lifts it only to 0.3 C: on 31 % of ET land both January and July stayed under 0. On the Earth the summer month of a
# tundra's hemisphere is its thawing month: there it is brought to 0.5 C at least, the curve lifted round its warm side
def _et_summer(MONR, Kr):
    # review R4: the lift is spread over the summer (the summer month and, by a cosine, the two either side), so no month
    # stands alone above its neighbours, and its target varies smoothly from 0.5 to 2.5 C, so the cells do not gather
    # at one value
    from classes import C as KC
    et = [i for i, (code, *_r) in enumerate(KC) if code == 'ET']
    h, w = MONR.shape[1:]
    latr = 90 - (np.arange(h) + 0.5)*180/h
    ET = np.isin(Kr, et)
    sm_ = np.where(latr[:, None] > 0, 6, 0)*np.ones((1, w), int)
    nz_ = ndi.gaussian_filter(np.random.default_rng(812).standard_normal((1000, 2000)).astype(np.float32), 8, mode='wrap')
    if (h, w) != nz_.shape: nz_ = cv2.resize(nz_, (w, h), interpolation=cv2.INTER_LINEAR)      # V13: one field for both grids
    tgt = 0.5 + 2.0*np.clip(0.5 + nz_/(4*nz_.std()), 0, 1)
    ts = np.take_along_axis(MONR, sm_[None], 0)[0]
    d = np.where(ET, np.maximum(tgt - ts, 0), 0).astype(np.float32); del ts, tgt, nz_
    # review V11: month by month in float32 (the 10 km fields are 12 x 2,000 x 4,000)
    north = (latr[:, None] > 0)
    for m_ in range(12):
        dm = np.where(north, min(abs(m_ - 6), 12 - abs(m_ - 6)), min(m_, 12 - m_))
        wt = np.where(dm <= 2, np.cos(np.pi*dm/6)**2, 0).astype(np.float32)   # 1, 0.75, 0.25 for 0, 1, 2 months away
        MONR[m_] += d*wt
    MONR = MONR.astype(np.float32)
    print('review R4: ET cells lifted: %d' % int((d > 0).sum()))
    return MONR
MONR = _et_summer(MONR, _Kr)
# review F8: the 10 km fields (Plates 1a, 1b, 1c) take the exact pass too, not only the monthly normals
for m in range(12): TM[m] += cv2.resize(MONR[m] - MONR0[m], (W, H), interpolation=cv2.INTER_LINEAR)
# fourth check U3: the lift is laid on the 10 km fields too, cell by cell, where the resized correction of the coarse
# grid falls short (high ground above its cell's mean, and the tundra's edge)
_K10 = np.where(L, _K, -1)
TM = _et_summer(TM, _K10)
del MONR0
ann = TM.mean(0); warm = TM.max(0); cold = TM.min(0)
# Tavok's climate is lore (AGENTS.md rule 1): its published normals are put back inside it
ann = lock(ann, 't_ann'); warm = lock(warm, 't_warm'); cold = lock(cold, 't_cold')
TM[0] = lock(TM[0], 't_jan'); TM[6] = lock(TM[6], 't_jul')
MONR = lock(MONR, 't_mon')
# lock() blends the cells that only touch Tavok's border; they too keep the published normals (26 December 2026), as the rain does (Y12)
_tl = lambda F, k: lock_array(F, 'temp', k, inside=touches(F.shape[-2:]))
ann, warm, cold = _tl(ann, 'ann'), _tl(warm, 'warm'), _tl(cold, 'cold'); TM[0] = _tl(TM[0], 'jan'); TM[6] = _tl(TM[6], 'jul'); MONR = _tl(MONR, 'mon')
glob = float((ann*cosl).sum()/cosl.sum())
nh = float((ann*cosl)[lat_hr > 0].sum()/cosl[lat_hr > 0].sum()); sh = float((ann*cosl)[lat_hr < 0].sum()/cosl[lat_hr < 0].sum())
_cw = np.cos(np.radians(90 - (np.arange(1000) + 0.5)*0.18))[:, None]*np.ones((1, 2000))
_Lr = _Kr >= 0
print('exact pass: temperature thresholds still unmet on %.2f %% of land (conflicts with the relief %.2f %%)' % (
    100*(_cw*_rest).sum()/(_cw*_Lr).sum(), 100*(_cw*_conf).sum()/(_cw*_Lr).sum()))
# list of the conflicts: connected areas, with position, size, elevation, class and the correction they would need
from classes import C as _KC
_el = cv2.resize(elev*1000, (2000, 1000), interpolation=cv2.INTER_AREA)
_lab, _n = ndi.label(_conf, structure=np.ones((3, 3)))
CONF = []
for k, sl in enumerate(ndi.find_objects(_lab), 1):
    mm = _lab[sl] == k; ii, jj = np.nonzero(mm); ii = ii + sl[0].start; jj = jj + sl[1].start
    area = float((_cw[ii, jj]*(20.0*20.0)).sum())
    if area < 2000: continue
    cls_ = np.bincount(_Kr[ii, jj]).argmax()
    CONF.append(dict(lat=float(90 - (ii.mean() + 0.5)*0.18), lon=float(-180 + (jj.mean() + 0.5)*0.18), area_km2=area,
                     elev_median=float(np.median(_el[ii, jj])), elev_max=float(_el[ii, jj].max()), koppen=_KC[cls_][0],
                     classes={_KC[c][0]: int(v) for c, v in enumerate(np.bincount(_Kr[ii, jj], minlength=len(_KC))) if v},
                     correction_needed=float(np.median(_size[ii, jj])), correction_max=float(_size[ii, jj].max())))
CONF.sort(key=lambda d: -d['area_km2'])
json.dump(dict(conflicts=CONF, rest_pct=100*float((_cw*_rest).sum()/(_cw*_Lr).sum()), conflict_pct=100*float((_cw*_conf).sum()/(_cw*_Lr).sum())),
          open('ioaa_t_conflicts.json', 'w'), indent=1)
np.save('ioaa_t_conflict_mask.npy', _conf)
np.savez_compressed('ioaa_t.npz', ann=ann.astype(np.float16), warm=warm.astype(np.float16), cold=cold.astype(np.float16),
                    jan=TM[0].astype(np.float16), jul=TM[6].astype(np.float16),
                    mon=MONR.astype(np.float16), cur=cv2.resize(CUR, (2000, 1000), interpolation=cv2.INTER_AREA).astype(np.float16))
# ---------------------------------------------------------------- latitude profiles (zonal means of the annual mean)
zE = (ann*1).mean(1)
annT = mT.mean(0); offT = 14.38 - gmean(annT)               # Earth: model shifted to the observed 1991-2020 mean
zT = annT.mean(1) + offT
zl = np.array([ann[i][L[i]].mean() if L[i].any() else np.nan for i in range(H)])
lat_c = LAT
out = dict(lat=[float(x) for x in lat_hr[::10]], eurth=[float(x) for x in zE[::10]], eurth_land=[None if np.isnan(x) else float(x) for x in zl[::10]],
           lat_earth=[float(x) for x in lat_c], earth_model=[float(x) for x in zT],
           lat_obs=[float(x) for x in OBS_LAT], earth_obs=[float(x) for x in OBS_T],
           stats=dict(glob=glob, land=float((ann*cosl)[L].sum()/cosl[L].sum()), ocean=float((ann*cosl)[~L].sum()/cosl[~L].sum()), nh=nh, sh=sh,
                      jan=float((TM[0]*cosl).sum()/cosl.sum()), jul=float((TM[6]*cosl).sum()/cosl.sum()),
                      pre=R['eurth_preindustrial'], y2025=R['eurth_2025'], ebm_glob=R['eurth_1991_2020']['glob'],
                      max_ann=float(ann.max()), min_ann=float(ann.min()), max_range=float((warm-cold).max()),
                      earth=dict(glob=14.38, land=9.4, ocean=16.4, nh=15.0, sh=13.8)))
json.dump(out, open('ioaa_t_zonal.json', 'w'))
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in out['stats'].items()})
print('range land mean', round(float(((warm-cold)*cosl)[L].sum()/cosl[L].sum()), 1), 'ocean', round(float(((warm-cold)*cosl)[~L].sum()/cosl[~L].sum()), 1))
