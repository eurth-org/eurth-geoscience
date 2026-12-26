"""IOAA Climate Atlas of Eurth, Plate 4a: sea surface temperature (SST), 1991-2020 normals.

SST = surface air temperature over the sea of Plate 1 (ioaa_t.npz, monthly)
      + air-sea difference (the sea is warmer than the air above it, most of all in winter: +0.6 to +1.8 C)
      + the currents of the IOAA current chart (ocean_currents.png, checked against the wind-driven gyres by
        ioaa_current_chart.py): warm currents +2.5 C on their axis,
        cold currents -2.0 C in winter to -3.5 C in summer (upwelling and summer winds), falling off over
        about 300 km; the names and arrows of the chart are not used as currents
      minus the schematic current term already in the air of Plate 1 (review K1),
      plus the heat the open ocean stores (one month of lag; more far offshore and on warm currents in the cold season,
        set so that the northern March ice is near the Earth's 15-16 million km2: review H3, H4),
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
# ---------------------------------------------------------------- currents of the chart, checked against the gyres
from ioaa_current_chart import chart, redraw
_WD = np.load('ioaa_wind.npz')
ARROWS, _masks, red, blue, _V = chart(_WD, LAND, H, W)
redraw(ARROWS, _masks, H, W)
print('chart arrows reversed by the gyres:', [(round(a['lat']), round(a['lon']), a['chart_kind'], '->', a['kind']) for a in ARROWS if a['flipped']])
km = 180.0/H*111.2                                                          # km per pixel (north-south)
from geodist import geodist_banded, geodist_exact                            # Y7: no steps between bands of latitude
dR = geodist_exact(red, 1500.0); dB = geodist_exact(blue, 1500.0)                       # km on the sphere (review D)
WARM = np.exp(-(dR/300.0)**2); COLD = np.exp(-(dB/300.0)**2)
WARM = np.where(SEA, WARM, 0); COLD = np.where(SEA, COLD, 0)
_W0 = np.where(SEA, np.exp(-(geodist_banded(red, 1500.0)/300.0)**2), 0), np.where(SEA, np.exp(-(geodist_banded(blue, 1500.0)/300.0)**2), 0), geodist_banded(LAND, 1500.0)   # as published, for Tavok's seas (below)
# ---------------------------------------------------------------- SST
ann = MON.mean(0)
summer_n = np.array([0, 0, 0, 0.5, 1, 1, 1, 1, 0.5, 0, 0, 0], float)       # weight of the northern summer by month
# review K1: the air over the sea of Plate 1 already carries a schematic current term (ioaa_t_model.py, 'cur'); it is
# taken out here, so that the charted currents are not counted twice
CURT = T['cur'].astype(np.float32) if 'cur' in T.files else np.zeros((H, W), np.float32)
# review H3, H4: the open ocean stores heat (the mixed layer lags the air by about a month and brings up warmer water in
# winter), most of all far from the coasts and on the warm currents; without it ice formed wherever the monthly air was
# below about -3 C, twice the Earth's sea ice, with an edge on a circle of latitude
DCOAST = geodist_exact(LAND, 1500.0)                                             # km offshore
MWN = np.array([0, 0, 0, 0, 0, 0, 0.3, 0.7, 1.0, 1.0, 0.5, 0])              # review R3: by month, north
MWS = np.array([0.15, 1.0, 1.7, 0.7, 0, 0, 0, 0, 0, 0, 0, 0])                 # and south (Jan small: the cycle of Plate 1 lags there)
# review V4: the weight rises smoothly over 65-85 degrees, from a latitude that wanders by about +-3 degrees, so the
# September ice edge does not lie on a parallel
_lnz = ndi.gaussian_filter(np.random.default_rng(65).standard_normal((H, W)).astype(np.float32), (H/60, W/60), mode=('nearest', 'wrap'))
_lnz = 3.0*_lnz/max(float(_lnz.std()), 1e-6)
_t = np.clip((np.abs(LAT) + _lnz - 62)/20, 0, 1); LATW = (_t*_t*(3 - 2*_t)).astype(np.float32)   # X3: full by 82 degrees
# fifth review Y1: the air of Plate 1 over the open sea changes only with latitude, in ripples about 1.8 degrees apart and
# with a small step at the date line; the anomaly of Plate 4a kept them as stripes. The sea's own temperature is smooth:
# the air over it is averaged over about 2.5 degrees (sea cells only, across the date line) before the currents are added
def _sea_smooth(F, s=7.0):
    n = ndi.gaussian_filter(np.where(SEA, F, 0).astype(np.float32), s, mode=('nearest', 'wrap'))
    d = ndi.gaussian_filter(SEA.astype(np.float32), s, mode=('nearest', 'wrap'))
    return np.where(SEA, n/np.maximum(d, 1e-3), F).astype(np.float32)
AIR0 = [(MON[m] - CURT).astype(np.float32) for m in range(12)]             # as it is (Tavok's seas, below)
_opw = np.clip((DCOAST - 50)/250, 0, 1).astype(np.float32)                 # the coastal seas, under the air of the land, keep their own
AIRS = [a + _opw*(_sea_smooth(a) - a) for a in AIR0]
# the air of Plate 1 over the southern polar seas is warmest in March and coldest in September, a month after the Earth's
# (the energy balance has a deep mixed layer and no melting ice there): the ice still covered 8.3 million km2 in January
# against about 5 on the Earth. South of 50 degrees (in full from 58) the sea takes the air of ADV months later
ADV = 0.5; _adv = (ADV*np.clip((-LAT - 50)/8.0, 0, 1)).astype(np.float32)
AIRS = [AIRS[m]*(1 - _adv) + AIRS[(m + 1) % 12]*_adv for m in range(12)]
# and the surface of an ocean is not the same all along a parallel: a smooth field of about +-0.3 C in basins some 1,500 km
# across, on the open sea (from 300 km offshore)
_on = ndi.gaussian_filter(np.random.default_rng(67).standard_normal((H, W)).astype(np.float32), (H/50, W/50), mode=('nearest', 'wrap'))
OCN = (0.3*_on/max(float(_on.std()), 1e-6)*np.clip(DCOAST/300.0, 0, 1)).astype(np.float32)
# fourth review X3: the polar seas had a surface the same in every column (the ice edge ran 16 degrees along 75.6 N with
# a concentration set by latitude alone); a smooth field of about +-0.6 C (+-0.25 until the
# fifth review, Y7: July's edge still ran 21 degrees along 75.7 N), fading in from 50 degrees, breaks that
_pn = ndi.gaussian_filter(np.random.default_rng(66).standard_normal((H, W)).astype(np.float32), (H/90, W/90), mode=('nearest', 'wrap'))
POLN = (0.6*_pn/max(float(_pn.std()), 1e-6)*np.clip((np.abs(LAT) - 50)/10, 0, 1)).astype(np.float32)
FROZ = np.zeros((H, W), np.float32)                                         # third check T2: winter ice (set below)
KSA = np.zeros((H, W), np.float32)
_tp = np.clip((np.abs(LAT) + _lnz - 74)/14, 0, 1); POLF = (_tp*_tp*(3 - 2*_tp)).astype(np.float32)   # V4, W6: smooth, from a wandering latitude
def build(OHa, AIR=None, own=True):
    AIR = AIRS if AIR is None else AIR
    out = np.zeros_like(MON)
    for m in range(12):
        delta = 0.6 + 0.8*np.clip((ann - MON[m])/5.0, 0, 1.5)
        su = np.where(LAT > 0, summer_n[m], 1 - summer_n[m])
        cold_m = np.clip((2 - (MON[m]*(1 - _adv) + MON[(m + 1) % 12]*_adv if own else MON[m]))/12, 0, 1)                             # the cold half of the year at high latitudes
        # fourth check U2: the stored ocean heat fades toward the poles (the central polar seas are the most ice-covered
        # on the Earth, not open water far from the coasts)
        OH = OHa*cold_m*(0.35 + 0.65*(1 - np.exp(-DCOAST/500.0)))*(1 - 0.7*POLF) + 3.0*WARM*cold_m
        lagged = 0.65*AIR[m] + 0.35*AIR[m - 1]                              # one month of thermal inertia (the schematic current is out of AIR)
        S = lagged + delta + 2.5*WARM - (2.0 + 1.5*su)*COLD + OH + (OCN if own else 0)
        # third check T2: where the sea freezes in winter, the ice left in summer holds the water near freezing (melt
        # takes up the heat): without it the northern September ice was 2.3 million km2 against the Earth's 6.3
        # review R3 (second pass): the summer term acts round each hemisphere's melt minimum (September north, February
        # south; 1 in that month, 0.5 a month either side, 0.15 two months off, more after it than before, as the Earth's
        # ice lags), and most toward the pole (from 65 degrees, U2), so the minimum stays in its month and the ice lies
        # round the pole rather than on the forest coasts
        S = S - KSA*FROZ*LATW*np.where(LAT > 0, MWN[m], MWS[m]) + (POLN if own else 0.25/0.6*POLN)
        S = np.where(S > 29, 29 + 1.5*np.tanh((S - 29)/1.5), S)            # the warmest seas of the Earth stay below about 30.5 C
        S = np.maximum(S, -1.8)
        out[m] = np.where(SEA, S, np.nan)
    return out
_cwa = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
def nh_march(S): return float(_cwa[SEA & (LAT > 0) & (S[2] <= -1.75)].sum()/1e6)
def sh_sept(S): return float(_cwa[SEA & (LAT < 0) & (S[8] <= -1.75)].sum()/1e6)
# second check S11: one constant for each hemisphere, set on its winter ice (NSIDC 1981-2010: north 15.4 million km2 in
# March, south 18.5 in September)
def fit(target, measure, other):
    lo_, hi_ = 0.0, 20.0
    for _ in range(12):
        mid_ = (lo_ + hi_)/2
        if measure(build(np.where(LAT > 0, mid_, other[0]) if other[1] == 'N' else np.where(LAT > 0, other[0], mid_))) > target: lo_ = mid_
        else: hi_ = mid_
    return (lo_ + hi_)/2
OHN = fit(15.4, nh_march, (6.0, 'N'))
OHS = fit(18.5, sh_sept, (OHN, 'S'))
OHA = np.where(LAT > 0, OHN, OHS).astype(np.float32)
SST = build(OHA)
# third check T2: the summer term, one constant for each hemisphere, set on its summer minimum (NSIDC: north 6.3 million
# km2 in September, south 3.1 in February), the winter fit above unchanged (the term is nil in the cold months)
FROZ[:] = ndi.gaussian_filter((SEA & (np.where(LAT > 0, SST[2], SST[8]) <= -1.75)).astype(np.float32), 4, mode=('nearest', 'wrap'))*SEA
# rule 1: Tavok's seas keep their ice seasons; the summer term fades out within 400 km of Tavok
_TD = np.load('tavok_lock.npz'); _tb = _TD['box4']; _TM = np.zeros((2000, 4000), bool)
_TM[int(_tb[0]):int(_tb[1]), int(_tb[2]):int(_tb[3])] = _TD['mask4'][:int(_tb[1]) - int(_tb[0]), :int(_tb[3]) - int(_tb[2])]
_TM = cv2.resize(_TM.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
_WT = np.clip(1 - (geodist_banded(_TM, 1500.0) - 150.0)/250.0, 0, 1).astype(np.float32)   # 1 within 150 km of Tavok, 0 beyond 400
FROZ *= 1 - _WT
def nh_sept(S): return float(_cwa[SEA & (LAT > 0) & (S[8] <= -1.75)].sum()/1e6)
def sh_feb(S): return float(_cwa[SEA & (LAT < 0) & (S[1] <= -1.75)].sum()/1e6)
def fit_s(target, measure, north):
    lo_, hi_ = 0.0, 20.0
    for _ in range(12):
        mid_ = (lo_ + hi_)/2
        KSA[:] = np.where((LAT > 0) == north, mid_, KSA)
        if measure(build(OHA)) < target: lo_ = mid_
        else: hi_ = mid_
    KSA[:] = np.where((LAT > 0) == north, (lo_ + hi_)/2, KSA)
    return (lo_ + hi_)/2
for _it in range(2):                                          # review R3: summers and winters fitted in turn, twice
    KSN = fit_s(6.3, nh_sept, True); KSS = fit_s(3.1, sh_feb, False)
    OHN = fit(15.4, nh_march, (OHS, 'N')); OHS = fit(18.5, sh_sept, (OHN, 'S'))
    OHA = np.where(LAT > 0, OHN, OHS).astype(np.float32)
SST = build(OHA)
# review R6: Tavok's seas keep the sea surface of the issue before the third check (its ocean heat terms, 11.03 and
# 6.79 C, and no summer term), blended into the new one between 150 and 400 km from Tavok
_KS = KSA.copy(); KSA[:] = 0
_new = WARM, COLD, DCOAST; WARM, COLD, DCOAST = _W0
SST0 = build(np.where(LAT > 0, 11.03, 6.79).astype(np.float32), AIR0, own=False); KSA[:] = _KS
WARM, COLD, DCOAST = _new
SST = np.where(np.isfinite(SST), SST*(1 - _WT[None]) + np.nan_to_num(SST0)*_WT[None], SST)
print('summer ice terms N %.2f S %.2f C' % (KSN, KSS))
print('ocean heat terms N %.2f S %.2f C; ice-covered seas: N March %.1f, N Sept %.1f, S Sept %.1f, S Feb %.1f million km2' % (
      OHN, OHS, nh_march(SST), float(_cwa[SEA & (LAT > 0) & (SST[8] <= -1.75)].sum()/1e6),
      float(_cwa[SEA & (LAT < 0) & (SST[8] <= -1.75)].sum()/1e6), float(_cwa[SEA & (LAT < 0) & (SST[1] <= -1.75)].sum()/1e6)))
import warnings; warnings.filterwarnings('ignore')
SA = np.nanmean(SST, 0); SF, SG = SST[1], SST[7]                            # annual, February, August
zon = np.array([np.nanmean(SA[i]) if np.isfinite(SA[i]).any() else np.nan for i in range(H)])
# third review W5: the anomaly is taken from a smooth zonal reference (the zonal means over about 3 degrees of latitude,
# gaps filled), so it has no step from row to row where the frozen seas begin, and no clip
_ok = np.isfinite(zon); _z = np.interp(np.arange(H), np.nonzero(_ok)[0], zon[_ok])
_zr = ndi.gaussian_filter1d(_z, 6, mode='nearest')
ANOM = SA - _zr[:, None]
# under ice all the year the surface is at freezing whatever the currents: no anomaly is drawn there (W5)
ANOM = np.where(np.nanmax(SST, 0) <= -1.75, np.nan, ANOM)
# review 2026-12-25-2, F8 (rule 1): on Tavok's seas the anomaly is the published one (the zonal mean it is taken from moved)
from tavok_lock import lock_array, touches
ANOM = lock_array(np.nan_to_num(ANOM, nan=-99).astype(np.float32), 'sst', 'anom', inside=touches((H, W))); ANOM = np.where(ANOM < -50, np.nan, ANOM)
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
