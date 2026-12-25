"""IOAA Climate Atlas of Eurth, Plate 8a: snow.

Snowpack model in the manner of the degree-day models of hydrology (Hock, 2003) and of the snow climatology of the
NOAA NCEI (snow-cover probability, days with snow on the ground of 1 inch or more, maximum depth):
- monthly temperatures of Plate 1 brought to the 2000 x 4000 grid with the true relief (lapse rate 6.5 C/km); monthly
  precipitation of Plate 2; daily temperatures interpolated between the monthly means, with a day-to-day spread
  (2-5.5 C, more inland) that gives snow and thaw days around the mean;
- ice caps (Koppen EF of Plate 5a) are permanent snow and ice;
- each 5-day step: snowfall = precipitation x share of days below +1 C; melt = 3 mm per degree-day above 0 C, less in
  cold periods (30 % at a 5-day mean of -8 C, all from +8 C: low sun, cold content, refreezing; review H1);
- an ensemble of 9 years, warmer or colder by the interannual spread of the place (0.6-2.5 C) and wetter or drier by
  the precipitation variability of Plate 7b;
- snow on the ground: snow water equivalent of 6 mm or more, about 2.5 cm (1 inch) of settled snow (density 0.25);
- permanent snow: the snowpack survives the summer in at least five of the nine model years (review H8);
- snow line (equilibrium line, the height where the yearly snowfall equals the melt on an ice surface, as for the
  climatic snow line of glaciology): found by bisection, lapse rate 6.5 C/km, precipitation +10 % per km of height.
"""
import numpy as np, json, cv2, ctypes, os, subprocess
from scipy import ndimage as ndi
from scipy.stats import norm
HERE = os.path.dirname(os.path.realpath(__file__))
SO = '/tmp/ioaa_snow_core.so'
subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', '-fopenmp', '-shared', '-fPIC', os.path.join(HERE, 'ioaa_snow_core.c'), '-o', SO, '-lm'], check=True)
lib = ctypes.CDLL(SO); fp = np.ctypeslib.ndpointer(np.float32, flags='C_CONTIGUOUS')
lib.run.argtypes = [ctypes.c_int, fp, fp, fp, fp, fp, ctypes.c_int, fp, fp, ctypes.c_float, ctypes.c_float, fp, fp, fp, fp, fp]
lib.ela.argtypes = [ctypes.c_int, fp, fp, fp, ctypes.c_float, ctypes.c_float, ctypes.c_float, fp]
H, W = 2000, 4000
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
E = np.load('ioaa_elev.npy').astype(np.float32)
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
TM = np.load('ioaa_t.npz')['mon'].astype(np.float32)
PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
CV = np.load('ioaa_drought.npz')['cv'].astype(np.float32)
Ec = cv2.resize(E, (2000, 1000), interpolation=cv2.INTER_AREA)
dE = E - cv2.resize(Ec, (W, H))
T = np.stack([cv2.resize(m, (W, H)) for m in TM]) - 0.0065*dE
P = np.stack([np.maximum(cv2.resize(m, (W, H)), 0) for m in PM])
CVf = np.clip(cv2.resize(CV, (W, H)), 0.08, 1.0)
CVf[~np.isfinite(CVf)] = 0.3
rng = T.max(0) - T.min(0)
SD = np.clip(2.0 + 0.06*rng, 2.0, 5.5).astype(np.float32)
SY = np.clip(0.5 + 0.045*rng, 0.6, 2.5).astype(np.float32)
cand = LAND & (T.min(0) - 2.5*SY - 1.5*SD < 1.0)
idx = np.nonzero(cand.ravel())[0]; n = len(idx)
Tc = np.ascontiguousarray(T.reshape(12, -1)[:, idx].T); Pc = np.ascontiguousarray(P.reshape(12, -1)[:, idx].T)
NM = 9
zt = norm.ppf((np.arange(NM) + 0.5)/NM).astype(np.float32)
zp = zt[[4, 7, 1, 5, 0, 8, 3, 6, 2]].copy()
out = [np.zeros(n, np.float32) for _ in range(5)]
lib.run(n, Tc, Pc, SD.ravel()[idx].copy(), SY.ravel()[idx].copy(), CVf.ravel()[idx].copy(), NM, zt, zp, 3.0, 6.0, *out)
def full(v):
    A = np.zeros(H*W, np.float32); A[idx] = v; return A.reshape(H, W)
PJAN, PJUL, DAYS, MAXD, PERM = (full(v) for v in out)
MAXD = MAXD/2.5                                                     # cm of settled snow
# ice caps (EF of Plate 5a): warmest month below 0 C in the normals of Plate 1 (the model agrees with the map on every
# cell, and this also fills the old legend box of the map)
EF = LAND & (cv2.resize((TM.max(0) < 0).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0)
PERM = (PERM >= 0.5) | EF
DAYS[EF] = 365; PJAN[EF] = 1; PJUL[EF] = 1
# equilibrium line on all land
li = np.nonzero(LAND.ravel())[0]
Tl = np.ascontiguousarray(T.reshape(12, -1)[:, li].T); Pl = np.ascontiguousarray(P.reshape(12, -1)[:, li].T)
dz = np.zeros(len(li), np.float32)
lib.ela(len(li), Tl, Pl, SD.ravel()[li].copy(), 3.0, 0.0065, 0.10, dz)
ELA = np.full(H*W, np.nan, np.float32); ELA[li] = E.ravel()[li] + dz; ELA = ELA.reshape(H, W)
# regional snow line: smooth, as on climatic snow line maps
Ef = np.where(LAND, ELA, 0); wgt = ndi.gaussian_filter(LAND.astype(np.float32), 6)
ELAs = np.where(LAND, ndi.gaussian_filter(np.nan_to_num(Ef), 6)/np.maximum(wgt, 1e-3), np.nan).astype(np.float32)
GLAC = LAND & (E > ELAs) & ~PERM                                     # mountain land above the snow line
# fifth review Y11 (the owner, 24 December 2026): Tavok's values are those of a published issue (tavok_lock.py)
# the published fields were never kept, so there are none to put back yet (first=True): the snow follows from Tavok's
# locked temperature and rain; its values are stored from the first reviewed rebuild
from tavok_lock import lock_array
_l = lambda a, k: lock_array(a, 'snow', k, first=True)
PJAN, PJUL, DAYS, MAXD = _l(PJAN, 'pjan'), _l(PJUL, 'pjul'), _l(DAYS, 'days'), _l(MAXD, 'maxd')
PERM, GLAC, ELAs = _l(PERM, 'perm'), _l(GLAC, 'glac'), _l(ELAs, 'ela')
# ------------------------------------------------------------ statistics
landA = area[LAND].sum()
NH = LAT > 0
def A(m): return float(area[m].sum())
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
st = dict(jan_nh=A(LAND & NH & (PJAN >= 0.5))/1e6, jul_nh=A(LAND & NH & (PJUL >= 0.5))/1e6,
          jan_sh=A(LAND & ~NH & (PJAN >= 0.5))/1e6, jul_sh=A(LAND & ~NH & (PJUL >= 0.5))/1e6,
          nh_land=A(LAND & NH)/1e6, sh_land=A(LAND & ~NH)/1e6,
          perm_pct=100*A(PERM)/landA, perm_Mkm2=A(PERM)/1e6, glac_km2=A(GLAC),
          snow_any_pct=100*A(LAND & (DAYS >= 1))/landA, days_land=float((DAYS*area)[LAND & ~PERM].sum()/A(LAND & ~PERM)),
          earth=dict(src='Rutgers Global Snow Lab; Robinson and others (1993)', jan_nh=47.0, jul_nh=2.5, perm_pct=10.0))
# mountain ranges: highest point near the label, snow line there, land above it
FEAT = json.load(open('map_features_2026.json'))
rng_ = []
for q in FEAT['mountain labels']:
    nm = q['name'].replace('▲', '').strip()
    if nm in ('Paran Desert', 'Nusantara Island Chain', 'Cashari Island', 'Yeetland') or 'distrision' in nm: continue
    if any(r['name'] == nm for r in rng_): continue
    pt = nm.startswith('Mt') or 'Mnt' in nm or 'Pico' in nm or 'Peak' in nm
    x, y = int(q['x']/2), int(q['y']/2); R = 45 if (nm.startswith('Mt') or 'Mnt' in nm or 'Pico' in nm or 'Peak' in nm) else 80
    y0, y1, x0, x1 = max(y-R, 0), min(y+R, H), max(x-R, 0), min(x+R, W)
    sub = E[y0:y1, x0:x1]*LAND[y0:y1, x0:x1]
    if sub.max() < 1200: continue
    k = np.unravel_index(np.argmax(sub), sub.shape); py, px = y0+k[0], x0+k[1]
    win = (slice(y0, y1), slice(x0, x1))
    gl = float(area[win][(GLAC | PERM)[win] & LAND[win] & (E[win] > 500)].sum())
    dup = [r for r in rng_ if abs(r['lat'] - float(lat[py])) < 0.2 and r['peak'] == float(E[py, px])]
    if dup:
        if pt: dup[0]['summit'] = nm
        continue
    rng_.append(dict(name=nm, summit=nm if pt else None, lat=float(lat[py]), peak=float(E[py, px]), ela=float(ELAs[py, px]), ice_km2=gl,
                     jan=float(PJAN[py, px]), days_peak=float(DAYS[py, px])))
rng_.sort(key=lambda r: -r['lat'])
nat = []
for i, nmn in enumerate(NATN, 1):
    m = LAND & (NAT == i); Am = A(m)
    if Am < 2e4: continue
    nat.append(dict(name=nmn, days=float((DAYS*area)[m].sum()/Am), depth=float((np.minimum(MAXD, 400)*area)[m].sum()/Am),
                    cover_pct=100*A(m & (DAYS >= 30))/Am))
st['ranges'] = rng_
st['nations_days'] = sorted(nat, key=lambda d: -d['days'])[:12]
st['nations_never'] = sorted([d for d in nat if d['cover_pct'] < 100], key=lambda d: d['cover_pct'])[:0]
np.savez_compressed('ioaa_snow.npz', pjan=PJAN.astype(np.float16), pjul=PJUL.astype(np.float16), days=DAYS.astype(np.float16),
                    maxd=MAXD.astype(np.float16), perm=PERM, ela=ELAs.astype(np.float16), glac=GLAC)
json.dump(dict(stats=st), open('ioaa_snow.json', 'w'), indent=1, ensure_ascii=False)
print({k: round(v, 2) for k, v in st.items() if isinstance(v, float)})
for r in rng_: print(r['name'], round(r['lat']), round(r['peak']), round(r['ela']), round(r['ice_km2']), round(r['days_peak']))
print([(d['name'], round(d['days'])) for d in st['nations_days']])
