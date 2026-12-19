"""Temperature fields for IOAA Plate 1 (1991-2020 normals), from the energy-balance model on the full-resolution map.

1. The seasonal EBM (ebm.py, calibrated on the Earth) runs on Eurth's and Earth's geography at the 1991-2020 mean CO2.
2. Monthly means are brought to sea level (+6.5 K/km of the 2-degree cell's mean elevation).
3. Downscaling to 2000 x 4000: bicubic interpolation plus a land-sea term (the model's own contrast between land and
   sea at each latitude and month, applied to the full-resolution coastline), then the lapse rate (6.5 K/km) on the
   full-resolution relief. On the southern ice sheet the relief grid is replaced by the map's elevation bands (the grid
   held it at a flat 6.1-6.6 km, which made the ice 20-40 C too cold and, through step 4, lifted all other land by +6 C).
4. Land and ocean means are matched to Eurth's 1991-2020 values (ebm_results.json: land 10.8, ocean 16.3 C), which
   come from the observed Earth plus the model difference Eurth - Earth. The land offset grows with the distance from
   the sea (e-folding 150 km): coasts and small islands follow the sea around them.
Outputs ioaa_t.npz (annual mean, warmest and coldest month, January, July, monthly means at 1000 x 2000) and
ioaa_t_zonal.json (latitude profiles of Eurth and Earth).
"""
import numpy as np, json, sys, cv2
sys.path.insert(0, '.')
from ebm import run, gmean, P, LAT, NX, NY
from ebm_inputs import earth, eurth
from scipy import ndimage as ndi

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
dE,dW=side_dist(Lb)
al=np.abs(lat_hr)[:,None]
sub=np.exp(-((al-28)/14)**2); mid=np.exp(-((al-55)/11)**2)
CUR=(sub*(2.5*np.exp(-dW/900)-3.5*np.exp(-dE/700))+mid*(4.0*np.exp(-dE/1500)-3.0*np.exp(-dW/1000))).astype(np.float32)
CUR[Lb]=0
CUR=ndi.gaussian_filter(CUR,12)
dsea0=ndi.distance_transform_edt(Lb)*10.0
CUR=np.where(Lb,CUR*np.exp(-dsea0/400.0),CUR)
TM+=CUR[None]
# b) continentality: the 2-degree model smooths the land-sea contrast of the seasons; the seasonal anomaly over land is
#    amplified with the distance from the sea (Earth: annual range 10-15 C on coasts, 40-60 C in Siberian interiors)
dsea=ndi.distance_transform_edt(land_hr>0.5)*10.0
fcont=1+1.3*(1-np.exp(-dsea/800.0))
_ann=TM.mean(0)
TM=_ann[None]+(TM-_ann[None])*fcont[None]
del _ann
# c2) physical limits of monthly means that the linear amplification overshoots: the hottest deserts of the Earth
#     have monthly means of 39-41 C (Death Valley, Lut), the top of the Antarctic plateau about -68 C in winter
#     ice surfaces (ice caps of the Koppen map and the southern ice sheet) cannot warm the air much above 0 C in
#     summer: the energy goes into melting (Antarctic coasts: warmest month about 0 C)
_K = cv2.resize(np.load('cls2.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
ICE_T = ndi.gaussian_filter(((land_hr > 0.5) & ((_K == 29) | (lat_hr[:, None] < -62))).astype(np.float32), 2)
_ICE_IDX = np.nonzero(ICE_T > 0.01)
def limits(TM):
    TM = np.array(TM, dtype=np.float32, copy=True)
    for m in range(TM.shape[0]):                                          # month by month: less memory
        t = TM[m]
        hi = t > 34; t[hi] = 34 + 7*np.tanh((t[hi] - 34)/7)
        lo = t < -50; t[lo] = -50 - 20*np.tanh((-50 - t[lo])/20)
        v = t[_ICE_IDX]; w = ICE_T[_ICE_IDX]
        c = np.where(v > -2, -2 + 3*np.tanh((v + 2)/3), v)
        t[_ICE_IDX] = v*(1 - w) + c*w
    return TM
# ---------------------------------------------------------------- calibration to Eurth's 1991-2020 means (global, and the land-ocean difference)
cosl = np.cos(np.radians(lat_hr))[:, None]*np.ones((1, W))
L = land_hr > 0.5
target = R['eurth_1991_2020']
# land offset: coasts follow the adjacent sea (weight rising with the distance from the sea, e-folding 150 km), so small
# islands and maritime coasts are not lifted above the sea around them
wl = ndi.gaussian_filter(L.astype(np.float32), 3)*(1 - np.exp(-ndi.distance_transform_edt(L)*10.0/150.0))

fl = float(cosl[L].sum()/cosl.sum())
TM0 = TM.copy(); OFF = np.zeros_like(TM[0])
for it in range(40):
    TM = limits(TM0 + OFF[None])
    ann = TM.mean(0)
    ml = float((ann*cosl)[L].sum()/cosl[L].sum()); mo = float((ann*cosl)[~L].sum()/cosl[~L].sum())
    # keep Eurth's global mean (15.27 C) and its land-ocean difference (land 10.8, ocean 16.3)
    dd = (target['land'] - target['ocean']) - (ml - mo)
    dg = target['glob'] - (fl*ml + (1 - fl)*mo)
    dl, do = dg + (1 - fl)*dd, dg - fl*dd
    OFF += wl*dl + (1 - wl)*do
TM = limits(TM0 + OFF[None]); del TM0
print('calibration offset: land interior %+.2f, ocean %+.2f' % (float(np.median(OFF[L & (wl > 0.95)])), float(np.median(OFF[~L]))))
ann = TM.mean(0)
glob = float((ann*cosl).sum()/cosl.sum())
nh = float((ann*cosl)[lat_hr > 0].sum()/cosl[lat_hr > 0].sum()); sh = float((ann*cosl)[lat_hr < 0].sum()/cosl[lat_hr < 0].sum())
warm = TM.max(0); cold = TM.min(0)
np.savez_compressed('ioaa_t.npz', ann=ann.astype(np.float16), warm=warm.astype(np.float16), cold=cold.astype(np.float16),
                    jan=TM[0].astype(np.float16), jul=TM[6].astype(np.float16),
                    mon=np.stack([cv2.resize(TM[m], (2000, 1000), interpolation=cv2.INTER_AREA) for m in range(12)]).astype(np.float16))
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
