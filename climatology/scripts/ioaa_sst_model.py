"""IOAA Climate Atlas of Eurth, Plate 4a: sea surface temperature (SST), 1991-2020 normals.

SST = surface air temperature over the sea of Plate 1 (ioaa_t.npz, monthly)
      + air-sea difference (the sea is warmer than the air above it, most of all in winter: +0.6 to +1.8 C)
      + the currents of the IOAA current chart (ocean_currents.png): warm currents (red) +2.5 C on their axis,
        cold currents (blue) -2.0 C in winter to -3.5 C in summer (upwelling and summer winds), falling off over
        about 300 km; the names and arrows of the chart are not used as currents
      floored at -1.8 C (freezing point of sea water) under sea ice.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
from PIL import Image

T = np.load('ioaa_t.npz'); MON = T['mon'].astype(np.float32)                 # 12 x 1000 x 2000
_, H, W = MON.shape
lat = 90 - (np.arange(H) + 0.5)*180/H
LAT = lat[:, None]*np.ones((1, W))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
SEA = ~LAND
# ---------------------------------------------------------------- currents of the chart
C = np.asarray(Image.open('ocean_currents.png').convert('RGB')).astype(int)
C = cv2.resize(C.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST).astype(int)
r, g, b = C[..., 0], C[..., 1], C[..., 2]
red = (r > 190) & (g < 90) & (b < 90)
blue = (b > 190) & (r < 90) & (g < 120)
def lines_only(M):
    lab, n = ndi.label(M, structure=np.ones((3, 3)))
    sl = ndi.find_objects(lab); keep = np.zeros(n + 1, bool)
    for k, s in enumerate(sl, 1):
        if s is None: continue
        h_, w_ = s[0].stop - s[0].start, s[1].stop - s[1].start
        if np.hypot(h_, w_) > 45: keep[k] = True                           # arrows; letters of the names are smaller
    return keep[lab]
red, blue = lines_only(red), lines_only(blue)
km = 180.0/H*111.2                                                          # km per pixel (north-south)
dR = ndi.distance_transform_edt(~red)*km; dB = ndi.distance_transform_edt(~blue)*km
WARM = np.exp(-(dR/300.0)**2); COLD = np.exp(-(dB/300.0)**2)
WARM = np.where(SEA, WARM, 0); COLD = np.where(SEA, COLD, 0)
# ---------------------------------------------------------------- SST
ann = MON.mean(0)
summer_n = np.array([0, 0, 0, 0.5, 1, 1, 1, 1, 0.5, 0, 0, 0], float)       # weight of the northern summer by month
SST = np.zeros_like(MON)
for m in range(12):
    delta = 0.6 + 0.8*np.clip((ann - MON[m])/5.0, 0, 1.5)
    su = np.where(LAT > 0, summer_n[m], 1 - summer_n[m])
    S = MON[m] + delta + 2.5*WARM - (2.0 + 1.5*su)*COLD
    S = np.where(S > 29, 29 + 1.5*np.tanh((S - 29)/1.5), S)          # the warmest seas of the Earth stay below about 30.5 C
    S = np.maximum(S, -1.8)
    S = np.where(SEA, S, np.nan)
    SST[m] = S
import warnings; warnings.filterwarnings('ignore')
SA = np.nanmean(SST, 0); SF, SG = SST[1], SST[7]                            # annual, February, August
zon = np.array([np.nanmean(SA[i]) if np.isfinite(SA[i]).any() else np.nan for i in range(H)])
ANOM = SA - zon[:, None]
cw = np.cos(np.radians(LAT))
def mean(F, m): m = m & np.isfinite(F); return float((F*cw)[m].sum()/cw[m].sum())
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
ice_f = SEA & (SF <= -1.7); ice_a = SEA & (SG <= -1.7)
st = dict(glob=mean(SA, SEA), glob_6060=mean(SA, SEA & (np.abs(LAT) < 60)), feb=mean(SF, SEA), aug=mean(SG, SEA),
          max_ann=float(np.nanmax(SA)), max_ann_at=[float(lat[np.nanargmax(SA) // W]), float(-180 + (np.nanargmax(SA) % W + 0.5)*360/W)],
          a265_feb=float(area[SEA & (SF >= 26.5)].sum()/1e6), a265_aug=float(area[SEA & (SG >= 26.5)].sum()/1e6),
          a265_ann=float(area[SEA & (SA >= 26.5)].sum()/1e6), ocean_area=float(area[SEA].sum()/1e6),
          freezing_feb=float(area[ice_f].sum()/1e6), freezing_aug=float(area[ice_a].sum()/1e6),
          anom_max=float(np.nanmax(ANOM)), anom_min=float(np.nanmin(ANOM)))
np.savez_compressed('ioaa_sst.npz', ann=SA.astype(np.float32), feb=SF.astype(np.float32), aug=SG.astype(np.float32),
                    anom=ANOM.astype(np.float32), mon=SST.astype(np.float16), warm=red, cold=blue)
json.dump(dict(stats=st, zonal=dict(lat=lat[::5].tolist(), sst=np.nan_to_num(zon[::5], nan=-99).tolist())), open('ioaa_sst.json', 'w'), indent=1)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items()})
