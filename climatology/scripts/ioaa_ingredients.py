"""Monthly ingredients of severe convective storms for Plates 9a-9b (the same physics as ioaa_tornado_model.py), on
land and sea: surface moisture, dew point, cloud base, CAPE with the elevated mixed layer, 0-6 km shear, low-level jet,
thunderstorm days, freezing level. Over the sea the surface air is moist over the sea surface of Plate 4a (80 %)."""
import numpy as np, json, cv2
from scipy import ndimage as ndi
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
kmy = 180/H*111.2; kmx = np.maximum(kmy*np.cos(np.radians(LAT)), 1.0)
L8 = np.load('lv_new.npy') >= 1
LAND = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0; SEA = ~LAND
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32)
PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
SST = np.load('ioaa_sst.npz')['mon'].astype(np.float32)
PANN = np.load('ioaa_prec.npz')['ann']
WS = np.load('ioaa_wind.npz'); UP = np.load('ioaa_upper.npz')
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
def es(T): return 6.112*np.exp(17.67*T/(T + 243.5))
def qs(T, p=1000.0): return 0.622*es(T)/(p - 0.378*es(T))
def monthly(j, u):
    a = 0.5*(j + u); d = 0.5*(j - u)
    return [a + d*np.cos(2*np.pi*m/12) for m in range(12)]
USF = monthly(WS['uj'], WS['uu']); VSF = monthly(WS['vj'], WS['vu'])
UUP = monthly(UP['uj'], UP['uu']); VUP = monthly(UP['vj'], UP['vu'])
EMLS = (LAND & (ELV > 1200) & (PANN < 500)).astype(np.float32)
yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
def month(m):
    T = TM[m]; P = PM[m]
    sst = np.where(np.isfinite(SST[m]), SST[m], T)
    rh = np.clip(0.4 + 0.45*np.tanh(P/70.0), 0.35, 0.85)
    q_loc = np.where(LAND, rh*qs(T), 0.8*qs(np.minimum(sst, T + 2)))
    warm = SEA & np.isfinite(SST[m]) & (SST[m] >= 20)
    d, (iy, ix) = ndi.distance_transform_edt(~warm, sampling=(kmy, kmy), return_indices=True)
    sst_near = np.nan_to_num(SST[m][iy, ix], nan=20)
    q_sea = 0.8*qs(np.minimum(sst_near, T + 2))*np.exp(-d/1000.0)
    q = np.minimum(np.maximum(q_loc, q_sea), 0.95*qs(T))
    e = q*1000/(0.622 + 0.378*q); lnr = np.log(np.maximum(e, 0.05)/6.112); Td = 243.5*lnr/(17.67 - lnr)
    LCL = 125*np.maximum(T - Td, 0)
    Tsl = np.where(LAND, T + 0.0065*ELV, T)
    T500 = sm(Tsl, 15) - 36
    _ex = (1013.0/(1013.0*np.exp(-np.where(LAND, ELV, 0)/8000.0)))**0.286          # review J3: the parcel referred to 1,000 hPa (ground at height)
    the_s = ((T + 273.15) + 2.5e6*q/1004)*_ex
    the_5 = (T500 + 273.15)*(1000/500)**0.286 + 2.5e6*qs(T500, 500)/1004*(1000/500)**0.286
    uu, vv = UUP[m], VUP[m]; sp = np.maximum(np.hypot(uu, vv), 1e-3)
    eml = np.zeros((H, W), np.float32)
    for dist in (400, 800, 1200):
        sx = xx - uu/sp*dist/kmx; sy = yy + vv/sp*dist/kmy
        eml += cv2.remap(EMLS, (sx % W).astype(np.float32), np.clip(sy, 0, H - 1).astype(np.float32), cv2.INTER_LINEAR)/3
    eml = sm(eml, 3)
    cape = np.clip(9.81*(the_s - the_5)/300*6000*0.5, 0, 6000)*(1 + 0.6*np.clip(eml*2, 0, 1))
    shear = 0.55*np.hypot(UUP[m] - USF[m], VUP[m] - VSF[m])*np.clip((np.abs(LAT) - 5)/12, 0, 1)
    llj = np.clip(np.where(LAT >= 0, VSF[m], -VSF[m])/5.0, 0, 1.5)
    # review J3 (checked against sources, 23 December): hail does not fall off with ground height up to about 2,000 m
    # (the High Plains have the most hail days of North America): a heated high surface starts storms as a lowland of
    # the same potential temperature does, so the storm term reads the temperature brought down from up to 2,000 m
    Tst = np.where(LAND, T + 0.0065*np.clip(ELV, 0, 2000), T)
    storms = 12*(1 - np.exp(-P/80.0))*np.clip((Tst - 8)/10, 0, 1)
    fzl = np.maximum((T + 0.0065*np.where(LAND, ELV, 0))/0.0065, 0)          # freezing level above sea level, m (6.5 C/km)
    return dict(T=T, P=P, q=q, Td=Td, LCL=LCL, cape=cape, shear=shear, llj=llj, storms=storms, fzl=fzl, eml=eml,
                upper=np.hypot(uu, vv), uu=uu, vv=vv)
