"""IOAA Climate Atlas of Eurth, Plate 8b: ice.

1. Sea ice (after the NSIDC Sea Ice Index): the seas of Plate 4a at the freezing point of sea water (-1.8 C) carry ice.
   A continuous "virtual temperature" runs across the ice edge: the SST in open water, and below -1.8 C inside the ice
   by 1 C per 200 km from the edge. Concentration rises from 15 % at the edge to 100 % about 150 km inside it (marginal
   ice zone). Nine model years shift the field by the year-to-year spread (0.5 C, about 100 km of edge); the median
   edge (15 %), the limit reached in 1 year in 10 and the line kept in 9 years in 10 are drawn.
2. Antargis ice sheet: the ice caps (EF) poleward of 60 S, on a south polar stereographic grid; surface by the perfectly
   plastic profile of Nye (1952), h = sqrt(2 h0 d), h0 = tau / (rho g) with a basal stress of 70 kPa, d the distance from
   the margin, never below the bed (nunataks); thickness = surface - bed; flow lines down the surface slope.
   Sea-level equivalent: ice volume x 0.917 / Eurth's ocean area (about 393 million km2).
   The map's elevation is the ice surface; the bed lies the Nye thickness below it (review H7).
3. Permafrost, in the manner of the circum-arctic map of Brown and others (1997): mean annual ground temperature =
   air temperature on the true relief (Plate 8a grid) + the insulation of the snow (+1 C per 30 cm of mean maximum
   depth, at most +3 C); continuous at -7 C or less, discontinuous -7 to -3 C, sporadic -3 to -1 C. Glaciers: the
   permanent snow and the land above the snow line of Plate 8a.
4. Icebergs (after the International Ice Patrol): calved at the coasts of the ice caps and of the glaciers that reach
   the sea, they drift with the wind (2.5 % of the annual wind of Plate 3b, turned 30 degrees to the left in the south
   and to the right in the north) and with the gyres of Plate 4b, and spread by eddies (about 12 km a day), and melt faster in warmer water (0.1 % of the mass a day
   plus 0.2 % per degree above -1.8 C). Classes from the density of the drift: frequent, occasional, and the extreme
   limit (1 iceberg in about 100 of those at the coast).
5. Coastal places with an ice season: months with sea ice (15 % or more) within 30 km, and the iceberg class.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
from scipy.stats import norm
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
kmy = 180/H*111.2; kmx = kmy*np.cos(np.radians(LAT))
L8 = np.load('lv_new.npy') >= 1
LAND = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0; SEA = ~LAND
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32)
SST = np.nan_to_num(np.load('ioaa_sst.npz')['mon'].astype(np.float32), nan=10)
# ------------------------------------------------------------ 1. sea ice
def edt_km(mask):                                                   # km from each True cell to the nearest False cell
    # review V5: the map wraps at the date line, so the distance is measured on the grid padded by a quarter of its
    # width on each side
    P_ = W//4; mask = np.concatenate([mask[:, -P_:], mask, mask[:, :P_]], 1)
    return _edt_km(mask)[:, P_:P_ + W]
# fifth review Y7: the bands of 50 rows left steps along the parallels; the distance is now measured on the sphere. Round
# Tavok (full weight within 150 km, none beyond 400) the published one stays (AGENTS.md rule 1)
from geodist import geodist_banded, geodist_exact
from tavok_lock import touches
_WT = np.clip(1 - (geodist_banded(touches((H, W)), 1500.0) - 150.0)/250.0, 0, 1)
def _edt_km(mask):
    W_ = mask.shape[1]
    d = np.zeros((H, W_), np.float32)
    for j0 in range(0, H, 50):
        j1 = min(j0 + 50, H); jm = (j0 + j1)//2; s = slice(max(j0 - 100, 0), min(j1 + 100, H))
        dd = ndi.distance_transform_edt(mask[s], sampling=(kmy, max(kmx[jm, 0], 2.0)))
        d[j0:j1] = dd[j0 - s.start:j0 - s.start + (j1 - j0)]
    return d
NM = 9; ZK = norm.ppf((np.arange(NM) + 0.5)/NM); SIG = 0.5
CONC = np.zeros((12, NM, H, W), np.float16)
for m in range(12):
    ice = SEA & (SST[m] <= -1.75)
    # F6: from the edge itself (half a cell from the first ice cell) the ice thickens evenly over 80 km to the old curve
    _d = geodist_exact(~(ice | LAND), 4000.0); _vi = np.where(_d < 80, -1.75 - 0.45*np.clip((_d - 10)/70, 0, 1), -1.8 - _d/200.0)
    V = np.where(ice, _vi*(1 - _WT) + (-1.8 - edt_km(ice | LAND)/200.0)*_WT, SST[m])          # km to open water only: the coast is no edge (landfast ice, Dec 2026)
    for k, z in enumerate(ZK):
        v = V + z*SIG
        c = np.where(SEA & (v <= -1.75), np.clip(0.15 + 0.85*(-1.75 - v)/0.75, 0.15, 1.0), 0)
        # fifth review Y7: loose ice beyond the 15 % edge, to nothing where the sea is 0.25 C above freezing (the
        # concentration stepped from 0 to about 20 %); the extent, counted from 15 %, is the same
        c = np.where(SEA & (v > -1.75) & (v < -1.5), 0.149*(-1.5 - v)/0.25, c)
        CONC[m, k] = c
MED = CONC[:, NM//2].astype(np.float32)                              # median year
PROB = (CONC >= 0.15).mean(1).astype(np.float32)                       # share of years with ice
ICEMON = (MED >= 0.15).sum(0).astype(np.int8)
NH = LAT > 0
ext = {h: [float(area[(MED[m] >= 0.15) & (NH if h == 'north' else ~NH)].sum()/1e6) for m in range(12)] for h in ('north', 'south')}
# ------------------------------------------------------------ 2. Antargis ice sheet (south polar stereographic)
E8 = np.load('ioaa_elev.npy').astype(np.float32)                     # bed and land surface, 2000 x 4000
TF = cv2.resize(TM.max(0), (4000, 2000), interpolation=cv2.INTER_LINEAR)
LF = cv2.resize(L8.astype(np.uint8), (4000, 2000), interpolation=cv2.INTER_NEAREST) > 0
NS = 1400; RMAX = 2*6371*np.tan(np.radians((90 - 52)/2))               # grid edge at 52 S
g = (np.arange(NS) + 0.5)/NS*2*RMAX - RMAX; GX, GY = np.meshgrid(g, g)  # x east, y toward 0 E (map up)
GR = np.hypot(GX, GY); GLAT = -(90 - 2*np.degrees(np.arctan(GR/(2*6371)))); GLON = np.degrees(np.arctan2(GX, GY))
mx = ((GLON + 180)/360*4000 - 0.5).astype(np.float32) % 4000; my = ((90 - GLAT)/180*2000 - 0.5).astype(np.float32)
samp = lambda A, it=cv2.INTER_LINEAR: cv2.remap(A.astype(np.float32), mx, my, it, borderMode=cv2.BORDER_WRAP)
SBED = samp(E8); SBED = ndi.gaussian_filter(SBED, 5)      # the equirectangular relief is stretched near the pole
SLAND = samp(LF.astype(np.float32), cv2.INTER_NEAREST) > 0.5
STF = samp(TF)
cell = (2*RMAX/NS)**2/((1 + (GR/(2*6371))**2)**2/4*4)                 # true area of a cell, km2 (scale factor k = 1/cos^2)
k_sc = 1/(1 + (GR/(2*6371))**2)*1                                    # placeholder, replaced below
kfac = (2/(1 + np.cos(np.radians(90 + GLAT))))                       # stereographic scale (polar aspect)
cell = (2*RMAX/NS)**2/kfac**2
ICE0 = SLAND & (STF < 0) & (GLAT < -60)
lab, nl = ndi.label(ICE0); sz = ndi.sum(np.ones_like(lab), lab, range(1, nl + 1))
SHEET = np.isin(lab, np.where(sz >= 2000)[0] + 1)
SHEET = ndi.binary_fill_holes(SHEET) & SLAND | SHEET
dpx = ndi.distance_transform_edt(SHEET)*(2*RMAX/NS)/kfac              # km from the margin (true distance, approx.)
h0 = 70e3/(917*9.81)                                                 # m
NYE = np.sqrt(2*h0*dpx*1000)
# review H7: the map's elevation bands are the ice *surface* (as Plate 1 and every other plate use them); the thickness
# is the perfectly plastic (Nye) profile from the margin, and the bed lies that far below the surface (below sea level
# where the ice is thick, as under much of the Earth's Antarctic ice)
SURF = np.where(SHEET, np.maximum(SBED, 0), np.nan)
THK = np.where(SHEET, np.maximum(NYE, 80.0), np.nan)
SBED = np.where(SHEET, SURF - THK, SBED)
SS = ndi.gaussian_filter(np.nan_to_num(SURF), 3)
gy, gx = np.gradient(SS)
FLOWX = np.where(SHEET, -gx, 0).astype(np.float32); FLOWY = np.where(SHEET, -gy, 0).astype(np.float32)
sheet_area = float(cell[SHEET].sum()); vol = float((cell*np.nan_to_num(THK)/1000)[SHEET].sum())
_lat1 = 90 - (np.arange(L8.shape[0]) + 0.5)*180/L8.shape[0]
OCEAN_KM2 = float(((np.pi*6371/L8.shape[0])*(2*np.pi*6371/L8.shape[1])*np.cos(np.radians(_lat1))[:, None]*np.ones((1, L8.shape[1])))[~L8].sum())
sle = vol*0.917/OCEAN_KM2*1000                                    # review H8: Eurth's own ocean area, not the Earth's
# ------------------------------------------------------------ 3. permafrost and glaciers (2000 x 4000)
SN = np.load('ioaa_snow.npz'); MAXD = SN['maxd'].astype(np.float32); PERM = SN['perm']; GLAC = SN['glac']
Ec = cv2.resize(E8, (W, H), interpolation=cv2.INTER_AREA)
TA = cv2.resize(TM.mean(0), (4000, 2000)) - 0.0065*(E8 - cv2.resize(Ec, (4000, 2000)))
MAGT = TA + np.clip(MAXD/30, 0, 3)
PF = np.zeros((2000, 4000), np.int8)
PF[LF & (MAGT < -1)] = 3; PF[LF & (MAGT < -3)] = 2; PF[LF & (MAGT < -7)] = 1
PF[PERM] = 0
GLC = LF & (PERM | GLAC)
lat2 = 90 - (np.arange(2000) + 0.5)*180/2000; area2 = (np.pi*6371/2000)*(2*np.pi*6371/4000)*np.cos(np.radians(lat2))[:, None]*np.ones((1, 4000))
SHEETEQ = cv2.resize((TM.max(0) < 0).astype(np.uint8), (4000, 2000), interpolation=cv2.INTER_NEAREST) > 0
SHEETEQ &= LF & (lat2[:, None] < -60)
pf_area = {n: float(area2[PF == k].sum()) for k, n in ((1, 'continuous'), (2, 'discontinuous'), (3, 'sporadic'))}
glac_area = float(area2[GLC & ~SHEETEQ].sum())
# ------------------------------------------------------------ 4. icebergs
WD = np.load('ioaa_wind.npz')
U = 0.5*(WD['uj'] + WD['uu']); V_ = 0.5*(WD['vj'] + WD['vu'])
ang = np.radians(np.where(LAT < 0, 30, -30))                         # left in the south, right in the north
UD = 0.025*(U*np.cos(ang) - V_*np.sin(ang)); VD = 0.025*(U*np.sin(ang) + V_*np.cos(ang))
PSI = np.nan_to_num(np.load('ioaa_curr.npz')['psi'])                 # Sv; transport -> mean speed over 1 km
dpy, dpx_ = np.gradient(ndi.gaussian_filter(PSI, 2))
UG = np.clip(-(-dpy)/(kmy*1e3)*1e6/1000, -0.4, 0.4)*0 + np.clip(dpy/(kmy*1e3)*1e6/1000, -0.4, 0.4)
VG = np.clip(dpx_/(np.maximum(kmx, 1)*1e3)*1e6/1000, -0.4, 0.4)
UT = np.where(SEA, UD + UG, 0); VT = np.where(SEA, VD + VG, 0)
src_land = cv2.resize((LF & (PERM | (SHEETEQ))).astype(np.uint8), (W, H), interpolation=cv2.INTER_AREA) > 0
SRC = SEA & (ndi.binary_dilation(src_land, iterations=1))
sy, sx = np.nonzero(SRC)
# review 2026-12-25-2, F9: the icebergs were drawn from one stream over the list of the source cells, so one cell more or less
# at a coast drew all of them again. Now each source cell calves the same number, and every step of an iceberg takes its
# random numbers from its own cell, number and day: a change at one coast moves only that coast's icebergs
NC = 8; cell_ = np.repeat((sy*W + sx).astype(np.uint64), NC); num_ = np.tile(np.arange(NC, dtype=np.uint64), len(sy)); NP = len(cell_)
def _hash(t, k):
    with np.errstate(over='ignore'):
        h = (cell_*np.uint64(64) + num_)*np.uint64(0x9E3779B97F4A7C15) + np.uint64(t*8 + k + 1)*np.uint64(0xD1B54A32D192ED03)
        h = (h ^ (h >> np.uint64(30)))*np.uint64(0xBF58476D1CE4E5B9); h = (h ^ (h >> np.uint64(27)))*np.uint64(0x94D049BB133111EB)
        h ^= h >> np.uint64(31)
    return ((h >> np.uint64(11)).astype(np.float64) + 0.5)/2.0**53            # even over 0-1
def _pair(t, k):                                                          # two independent normal numbers (Box and Muller)
    r = np.sqrt(-2*np.log(_hash(t, k))); a = 2*np.pi*_hash(t, k + 1); return r*np.cos(a), r*np.sin(a)
py = np.repeat(sy, NC) + _hash(0, 0) - 0.5; px = np.repeat(sx, NC) + _hash(0, 1) - 0.5
mass = np.ones(NP); DEN = np.zeros((H, W))
for t in range(720):
    iy = np.clip(py.astype(int), 0, H - 1); ix = px.astype(int) % W
    DEN += np.bincount(iy*W + ix, weights=mass, minlength=H*W).reshape(H, W)
    dd = 86400/1000                                                   # km per (m/s) per day
    n1, n2 = _pair(t + 1, 0); n3, n4 = _pair(t + 1, 2)
    ny = py - VT[iy, ix]*dd/kmy + 0.6*n1                                  # eddies: about 12 km a day
    nx = px + UT[iy, ix]*dd/np.maximum(kmx[iy, 0], 5.0) + 0.6*n2*kmy/np.maximum(kmx[iy, 0], 5.0)
    jy = np.clip(ny.astype(int), 0, H - 1); jx = nx.astype(int) % W
    ok = SEA[jy, jx]
    py = np.where(ok, ny, py + 0.3*n3); px = np.where(ok, nx, px + 0.3*n4) % W
    py = np.clip(py, 0, H - 1)
    mass *= np.exp(-(0.001 + 0.002*np.maximum(SST.mean(0)[iy, ix] + 1.8, 0)))
    mass[mass < 1e-3] = 0
# per-area density; along each row the counts are spread over about 40 km of true distance (rows near the poles
# hold very short cells, where a drifting berg crosses many cells a day)
DEN = ndi.gaussian_filter(DEN, (2, 0))
for j in range(H):
    wd = int(np.clip(40/max(kmx[j, 0], 0.05), 1, W//2))
    if wd > 1:
        cs = np.cumsum(np.concatenate([DEN[j, -wd:], DEN[j], DEN[j, :wd]]))
        DEN[j] = (cs[2*wd:2*wd + W] - cs[0:W])/(2*wd)
DEN = ndi.gaussian_filter(DEN, (0, 2), mode='wrap')/np.maximum(area, 1)
ref = np.percentile(DEN[SRC], 50)
BERG = np.zeros((H, W), np.int8)
BERG[SEA & (DEN > 0.01*ref)] = 3; BERG[SEA & (DEN > 0.05*ref)] = 2; BERG[SEA & (DEN > 0.3*ref)] = 1   # 1 frequent, 2 occasional, 3 extreme
BERG = np.where(SEA, ndi.median_filter(BERG, 5), 0).astype(np.int8)
berg_lim = {}
for h, sg in (('south', -1), ('north', 1)):
    m = (BERG >= 1) & (np.sign(LAT) == sg)
    if m.any():
        la = np.abs(LAT[m]); berg_lim[h] = dict(extreme=float(la.min()), occasional=float(np.abs(LAT[(BERG >= 1) & (BERG <= 2) & (np.sign(LAT) == sg)]).min()))
# ------------------------------------------------------------ 5. coastal places with an ice season
PL = json.load(open('../map_places_2026.json'))['places']
NAT = np.load('../nations.npy'); NATN = json.load(open('../nations_oil.json'))['names']
dsea8 = ndi.distance_transform_edt(L8)
MONS = 'JFMAMJJASOND'
ports = []
for p in PL:
    x8, y8 = int(p['x']*2), int(p['y']*2)                       # places are on the 4000 x 2000 grid
    if not (0 <= x8 < 8000 and 0 <= y8 < 4000) or dsea8[y8, x8] > 8: continue
    cx, cy = x8//4, y8//4; r = 2
    win = (slice(max(cy - r, 0), cy + r + 1), slice(max(cx - r, 0), cx + r + 1))
    mon = [(MED[m][win] >= 0.15).any() for m in range(12)]
    b = BERG[win]; b = int(b[b > 0].min()) if (b > 0).any() else 0
    if not any(mon) and b == 0: continue
    n2y, n2x = y8//2, x8//2                                   # nations.npy is 2000 x 4000
    near = np.bincount(NAT[max(n2y-6,0):n2y+7, max(n2x-6,0):n2x+7].ravel(), minlength=2)[1:]
    nat = int(NAT[n2y, n2x]) if NAT[n2y, n2x] > 0 else (int(near.argmax() + 1) if near.any() else 0)      # F137: no nation near, none given
    ports.append(dict(name=p['name'], nation=NATN[nat - 1] if nat > 0 else '', lat=float(90 - (y8 + 0.5)*180/4000),
                      months=''.join(MONS[m] if mon[m] else '·' for m in range(12)), n=int(sum(mon)), berg=b))
ports.sort(key=lambda d: (-d['n'], d['berg'] if d['berg'] else 9, d['name']))
st = dict(extent=ext, nh_max=max(ext['north']), nh_min=min(ext['north']), sh_max=max(ext['south']), sh_min=min(ext['south']),
          earth=dict(src='NSIDC Sea Ice Index, 1991-2020 medians', nh_max=15.4, nh_min=6.3, sh_max=18.6, sh_min=2.9,
                     antarctica_km2=14.0e6, antarctica_sle=58, permafrost_nh_km2=22.8e6),
          sheet_km2=sheet_area, sheet_vol_km3=vol, sheet_sle_m=sle, sheet_max_thk=float(np.nanmax(THK)), sheet_mean_thk=float(np.nanmean(THK)),
          sheet_max_surf=float(np.nanmax(SURF)),
          permafrost=pf_area, permafrost_total=sum(pf_area.values()), glaciers_km2=glac_area, berg_limits=berg_lim, ports=ports)
np.savez_compressed('ioaa_ice.npz', med=MED.astype(np.float16), prob=PROB.astype(np.float16), icemon=ICEMON, berg=BERG,
                    sthk=np.nan_to_num(THK, nan=-1).astype(np.float32), ssurf=np.nan_to_num(SURF, nan=-1).astype(np.float32),
                    sbed=SBED, sland=SLAND, sheet=SHEET, flowx=FLOWX, flowy=FLOWY, glat=GLAT.astype(np.float32), glon=GLON.astype(np.float32),
                    pf=PF, glc=GLC, rmax=np.float32(RMAX))
json.dump(dict(stats=st), open('ioaa_ice.json', 'w'), indent=1, ensure_ascii=False)
print('extent N', [round(v, 1) for v in ext['north']]); print('extent S', [round(v, 1) for v in ext['south']])
print('sheet %.1f Mkm2, vol %.1f Mkm3, SLE %.0f m, max thk %.0f, mean %.0f, max surf %.0f' % (sheet_area/1e6, vol/1e6, sle, np.nanmax(THK), np.nanmean(THK), np.nanmax(SURF)))
print('permafrost', {k: round(v/1e6, 2) for k, v in pf_area.items()}, 'glaciers kkm2', round(glac_area/1e3))
print('bergs', berg_lim, 'ports', len(ports)); print([(p['name'], p['nation'], p['months'], p['berg']) for p in ports[:30]])
# ------------------------------------------------------------ monthly ice for other tools (climatology/data/sea_ice, Dec 2026)
import os
_out = os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', 'data', 'sea_ice'); os.makedirs(_out, exist_ok=True)
_pct = np.where(MED >= 0.15, np.clip(np.round(MED*100), 0, 100), 0).astype(np.uint8)      # F7: ice from the 15 % edge, as its README says
np.savez_compressed(os.path.join(_out, 'sea_ice_monthly.npz'), conc_pct=_pct, prob_pct=np.clip(np.round(PROB*100), 0, 100).astype(np.uint8),
                    icemon=ICEMON.astype(np.uint8))
for _i, _n in enumerate(['01_jan', '02_feb', '03_mar', '04_apr', '05_may', '06_jun', '07_jul', '08_aug', '09_sep', '10_oct', '11_nov', '12_dec']):
    cv2.imwrite(os.path.join(_out, f'conc_{_n}.png'), _pct[_i])
cv2.imwrite(os.path.join(_out, 'icemon.png'), ICEMON.astype(np.uint8))
