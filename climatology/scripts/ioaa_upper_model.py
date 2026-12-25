"""IOAA Climate Atlas of Eurth, Plate 3c: upper atmosphere and wind energy.

Wind at 250 hPa = surface wind (Plate 3b) + thermal wind of the layer 1000-250 hPa,
    u_T = -(R/f) ln(1000/250) dT/dy,  v_T = (R/f) ln(1000/250) dT/dx,
with T the large-scale sea-level temperature of Plate 1 (scale about 600 km), 0.8 of it taken as the layer mean;
f is held at its 12-degree value nearer the equator, where the upper flow is weak and easterly.
Jet streams: axes of the strongest 250 hPa wind in the subtropical (20-38 degrees) and polar-front (40-70 degrees)
bands of each hemisphere, where the speed exceeds 25 m/s. Storm tracks: Eady growth rate of baroclinic waves,
sigma = 0.31 f |du/dz| / N (Lindzen and Farrell 1980), above 0.65 per day, 20 % stronger over the sea (latent heat).
General circulation: Hadley, Ferrel and polar cells bounded by the ITCZ, the subtropical highs and the subpolar lows
of Plate 3a. Wind energy: mean speed at 100 m from Plate 3b with the power law (exponent 0.11 over the sea,
0.13-0.22 over land by Koppen class), power density with a Rayleigh distribution, technical potential where the speed
at 100 m is at least 6.5 m/s on land (below 3000 m, not on ice; 5 MW/km2 on 10 % of the area) and 7.5 m/s offshore
within 100 km of the coast (5 MW/km2 on 10 %), by nation (zones of nations.npy).
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2, os
from scipy import ndimage as ndi

def opn(f): return f if os.path.exists(f) else '../' + f
TM = np.load('ioaa_t.npz')['mon'].astype(np.float64)                       # 12 x 1000 x 2000
_, H, W = TM.shape
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W))
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
ELV = np.where(LAND, ELV, 0).astype(np.float64)
K = kmap(W, H)
WD = np.load('ioaa_wind.npz'); SLP = np.load('ioaa_slp.npz')
Re = 6.371e6; OM = 7.292e-5; RD = 287.0; LN = np.log(1000/250)
dy = np.pi*Re/H; dx = 2*np.pi*Re/W*np.cos(np.radians(LAT))
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
f_eff = 2*OM*np.sin(np.radians(np.sign(LAT)*np.maximum(np.abs(LAT), 12)))
f_true = 2*OM*np.sin(np.radians(LAT))

def upper(m, usfc, vsfc):
    T = sm(TM[m] + 0.0065*ELV, 30)
    Tx = (np.roll(T, -1, 1) - np.roll(T, 1, 1))/(2*dx)
    Ty = np.zeros_like(T); Ty[1:-1] = (T[:-2] - T[2:])/(2*dy)
    uT = -0.8*RD/f_eff*LN*Ty; vT = 0.8*RD/f_eff*LN*Tx
    taper = np.tanh((np.abs(LAT)/14.0)**2)*np.clip((90 - np.abs(LAT))/22.0, 0.25, 1)   # weak at the equator and the poles
    uT, vT = 1.3*taper*uT, 1.3*taper*vT                               # the smoothed temperature underestimates the gradients
    sh = np.minimum(np.hypot(uT, vT), 70.0)
    # subtropical jet: angular momentum carried poleward by the Hadley cell, at its edge (about 28 degrees in winter,
    # 40 degrees in summer; Earth zonal means about 30-35 and 10-15 m/s above the thermal wind)
    winter_n = m in (0, 1, 2, 10, 11)
    stj = np.where(LAT > 0, (24.0 if winter_n else 10.0)*np.exp(-((LAT - (28 if winter_n else 40))/7.0)**2),
                   (10.0 if winter_n else 24.0)*np.exp(-((LAT + (40 if winter_n else 28))/7.0)**2))
    u = sm(usfc, 6) + uT + stj - 6.0*np.exp(-(LAT/12.0)**2)           # upper tropical easterlies
    v = sm(vsfc, 6) + vT
    edge = np.clip((90 - np.abs(LAT))/6.0, 0, 1)                      # no artefacts at the poles
    return sm(u, 6)*edge, sm(v, 6)*edge, sh*edge

UJ, VJ, SHJ = upper(0, WD['uj'], WD['vj'])
UU, VU, SHU = upper(6, WD['uu'], WD['vu'])
# review E19 (AGENTS.md rule 1): Tavok's values are those of the published issue of 24 December 2026 (tavok_lock.py)
from tavok_lock import lock_array
UJ, VJ = lock_array(UJ, 'upper', 'uj'), lock_array(VJ, 'upper', 'vj'); UU, VU = lock_array(UU, 'upper', 'uu'), lock_array(VU, 'upper', 'vu')
SJ, SU = np.hypot(UJ, VJ), np.hypot(UU, VU)
zJ, zU = UJ.mean(1), UU.mean(1)
print('250 hPa zonal-mean u: Jan max N %.1f at %.0f, S %.1f at %.0f; Jul max N %.1f at %.0f, S %.1f at %.0f' % (
    zJ[lat > 0].max(), lat[lat > 0][zJ[lat > 0].argmax()], zJ[lat < 0].max(), lat[lat < 0][zJ[lat < 0].argmax()],
    zU[lat > 0].max(), lat[lat > 0][zU[lat > 0].argmax()], zU[lat < 0].max(), lat[lat < 0][zU[lat < 0].argmax()]))

# ---------------------------------------------------------------- jet axes
def jet_axes(S, U):
    out = {}
    for name, a, b in (('subtropical_n', 20, 44), ('polar_n', 44, 72), ('subtropical_s', -44, -20), ('polar_s', -72, -44)):   # review J12: no gap, and the summer jet at 40 inside its band
        band = (lat >= a) & (lat <= b); rows = np.nonzero(band)[0]
        y = np.full(W, np.nan); sp = np.full(W, np.nan)
        for j in range(W):
            col = S[rows, j]; k = int(np.argmax(col)); i = rows[k]
            if col[k] > 25 and U[i, j] > 0 and 0 < k < len(rows) - 1: y[j] = lat[i]; sp[j] = col[k]
        ys = np.concatenate([y, y, y]); ok = np.isfinite(ys)
        if ok.sum() > 50:
            yi = np.interp(np.arange(3*W), np.nonzero(ok)[0], ys[ok])
            yi = ndi.gaussian_filter1d(yi, 30)[W:2*W]; yi[~np.isfinite(y)] = np.nan
            yi = np.where(ndi.binary_opening(np.isfinite(y), iterations=15), yi, np.nan)
        else:
            yi = np.full(W, np.nan)
        out[name] = dict(lat=[None if not np.isfinite(v) else float(v) for v in yi[::4]],
                         max_speed=float(np.nanmax(sp)) if np.isfinite(sp).any() else 0.0,
                         mean_lat=float(np.nanmean(yi)) if np.isfinite(yi).any() else None)
    return out
JETS = {'January': jet_axes(SJ, UJ), 'July': jet_axes(SU, UU)}

# ---------------------------------------------------------------- storm tracks (Eady growth rate, per day)
NBV = 0.0115
def eady(SHR):
    sig = 0.31*np.abs(f_true)*(SHR/1.0e4)/NBV*86400
    return sm(sig*np.where(sm(LAND.astype(float), 6) > 0.5, 0.85, 1.05), 8)
EJ, EU = eady(SHJ), eady(SHU)
# the tracks are drawn as the most baroclinic area of each hemisphere: about 30 million km2 in winter and 15 in
# summer, the extent of the Earth's storm tracks (North Pacific, North Atlantic, Southern Ocean)
area_ = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
def tracks(E, winter_north):
    M = np.zeros_like(E, bool)
    for hemi in (LAT > 0, LAT < 0):
        sel = hemi & (np.abs(LAT) > 25) & (np.abs(LAT) < 72)
        target = 30e6 if ((LAT[sel] > 0).all() == winter_north) else 15e6
        v = E[sel]; a = area_[sel]; o = np.argsort(v)[::-1]; c = np.cumsum(a[o])
        thr = v[o][np.searchsorted(c, target)]
        M |= sel & (E >= thr)
    return ndi.binary_opening(M, iterations=2)
STJ = tracks(EJ, True); STU = tracks(EU, False)

# ---------------------------------------------------------------- general circulation (latitudes from Plate 3a)
PA = (SLP['jan'].astype(float) + SLP['jul'].astype(float))/2; zp = PA.mean(1)
itcz = float((SLP['itcz_jan'].astype(float) + SLP['itcz_jul'].astype(float)).mean()/2)
def arg(sel, f): r = np.nonzero(sel)[0]; return float(lat[r[f(zp[r])]])
CELLS = dict(itcz=itcz, subtrop_n=arg((lat > 15) & (lat < 45), np.argmax), subtrop_s=arg((lat < -15) & (lat > -45), np.argmax),
             subpolar_n=arg((lat > 45) & (lat < 75), np.argmin), subpolar_s=arg((lat < -45) & (lat > -75), np.argmin),
             itcz_jan=float(SLP['itcz_jan'].mean()), itcz_jul=float(SLP['itcz_jul'].mean()))

# ---------------------------------------------------------------- wind energy at 100 m
S10 = (WD['sj'].astype(float) + WD['su'].astype(float))/2
S10 = np.where(S10 > 8, 8 + 2.5*np.tanh((S10 - 8)/2.5), S10)               # no climatological mean above about 10.5 m/s
ALPHA = np.where(LAND, 0.15, 0.11)
forest = np.isin(K, [0, 1, 7, 8, 9, 13, 16, 17, 18])                     # Af, Am, Cfa, Cfb, Cfc, Cwa, Dfa, Dfb, Dfc
desert = np.isin(K, [3, 5]); ice = LAND & ((K == 29) | (LAT < -62))
ALPHA = np.where(LAND & forest, 0.22, ALPHA); ALPHA = np.where(LAND & desert, 0.13, ALPHA); ALPHA = np.where(ice, 0.10, ALPHA)
V100 = sm(S10, 1)*10.0**ALPHA
RHO = 1.225*np.exp(-ELV/8500.0)
PD = 0.5*RHO*1.91*V100**3                                                 # W/m2, Rayleigh distribution
CF = np.clip(0.075*V100 - 0.225, 0.05, 0.55)                               # capacity factor of a modern turbine
NAT = cv2.resize(np.load(opn('nations.npy')).astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NAMES = json.load(open(opn('nations_oil.json')))['names']
dsea = ndi.distance_transform_edt(LAND)*20.0; dcoast = ndi.distance_transform_edt(~LAND)*20.0
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))          # km2
ON = LAND & ~ice & (ELV < 3000) & (V100 >= 6.5)
OFF = ~LAND & (dcoast <= 100) & (V100 >= 7.5)
GW_on = ON*area*5*0.10/1000; GW_off = OFF*area*5*0.10/1000                 # GW per cell
TWH = (GW_on + GW_off)*CF*8.766                                            # TWh per year
tab = []
for k, n in enumerate(NAMES, 1):
    m = NAT == k
    if not m.any(): continue
    on, of, e = float(GW_on[m].sum()), float(GW_off[m].sum()), float(TWH[m].sum())
    lm = m & LAND
    tab.append(dict(nation=n, onshore_gw=on, offshore_gw=of, twh=e, v100_land=float(V100[lm].mean()) if lm.any() else None))
tab.sort(key=lambda d: -(d['onshore_gw'] + d['offshore_gw']))
glob = dict(onshore_gw=float(GW_on.sum()), offshore_gw=float(GW_off.sum()), twh=float(TWH.sum()),
            v100_land=float((V100*area)[LAND & ~ice].sum()/area[LAND & ~ice].sum()), v100_sea=float((V100*area)[~LAND].sum()/area[~LAND].sum()),
            best_offshore=float(np.where(OFF, V100, 0).max()))
np.savez_compressed('ioaa_upper.npz', uj=UJ.astype(np.float32), vj=VJ.astype(np.float32), uu=UU.astype(np.float32), vu=VU.astype(np.float32),
                    ej=EJ.astype(np.float32), eu=EU.astype(np.float32), stj=STJ, stu=STU, v100=V100.astype(np.float32), pd=PD.astype(np.float32),
                    on=ON, off=OFF)
json.dump(dict(jets=JETS, cells=CELLS, wind_energy=dict(glob=glob, nations=tab),
               zonal=dict(lat=lat[::5].tolist(), u_jan=zJ[::5].tolist(), u_jul=zU[::5].tolist(), slp=zp[::5].tolist())),
          open('ioaa_upper.json', 'w'), indent=1)
for mon in JETS:
    print(mon, {k: (round(v['max_speed']), None if v['mean_lat'] is None else round(v['mean_lat'], 1)) for k, v in JETS[mon].items()})
print('storm tracks area (Mkm2) Jan %.1f Jul %.1f; Eady max Jan %.2f Jul %.2f /day' % ((STJ*area).sum()/1e6, (STU*area).sum()/1e6, EJ.max(), EU.max()))
print('cells', {k: round(v, 1) for k, v in CELLS.items()})
print('wind energy', {k: round(v, 1) for k, v in glob.items()})
for d in tab[:12]: print(f"  {d['nation']:22s} on {d['onshore_gw']:8.0f} GW off {d['offshore_gw']:7.0f} GW {d['twh']:8.0f} TWh")
