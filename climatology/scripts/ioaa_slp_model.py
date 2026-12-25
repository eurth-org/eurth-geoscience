"""IOAA Climate Atlas of Eurth, Plate 3a: mean sea-level pressure in January and July, centres of action and ITCZ.

Diagnostic model (no dynamics):
  SLP = zonal-mean SLP of the Earth for the month (Hadley, Ferrel and polar cells)
      + thermal term: -k(lat) x the large-scale anomaly of the sea-level temperature from its zonal mean
        (cold continents in winter -> highs; warm continents in summer -> heat lows; oceans the opposite)
  k grows from the equator (weak pressure gradients, small Coriolis force) to the middle latitudes.
  The temperature is the monthly mean of Plate 1 (ioaa_t.npz) reduced to sea level (6.5 C/km).
ITCZ: for each longitude, the latitude of lowest pressure within 22 S - 22 N, away from desert heat lows,
smoothed along the longitude. Centres of action: dominant highs and lows, named after the nearest sea or land.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2, re
from scipy import ndimage as ndi

T = np.load('ioaa_t.npz'); MON = T['mon'].astype(np.float32)          # 12 x 1000 x 2000
_, H, W = MON.shape
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
ELV = np.where(LAND, ELV, 0)
K = kmap(W, H)
DES = ((K >= 3) & (K <= 6)).astype(np.float32)                         # Koppen B (arid and semi-arid)
cosl = np.cos(np.radians(lat))[:, None]*np.ones((1, W))
# zonal-mean sea-level pressure of the Earth (hPa), January and July, every 10 degrees from 90 N to 90 S
ZL = np.arange(90, -91, -10)
Z_JAN = [1018, 1016, 1012, 1009, 1014, 1018, 1018, 1014, 1011, 1010, 1009, 1012, 1016, 1013, 1000, 986, 988, 1000, 1005]
Z_JUL = [1012, 1012, 1011, 1010, 1012, 1013, 1012, 1010, 1010, 1012, 1015, 1019, 1020, 1016, 1002, 987, 988, 995, 1000]
PMEAN = 1011.0                                                           # global mean sea-level pressure

def smooth(F, s):
    return ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))

def slp(m, zon):
    Tsl = MON[m] + 0.0065*ELV
    A = Tsl - Tsl.mean(1, keepdims=True)
    A = smooth(A, 28)                                                    # about 600 km: large-scale anomaly only
    A -= A.mean(1, keepdims=True)
    al = np.abs(lat)[:, None]
    k = 1.2*(0.22 + 0.78*np.clip(al/28, 0, 1)**2)*np.where(al > 70, np.clip((90 - al)/20, 0.35, 1), 1)
    # oceanic centres the thermal term alone underestimates: subtropical highs (strongest in summer) and the
    # subpolar lows of the winter storm tracks; zonal mean removed, so the zonal profile stays that of the Earth
    fo = smooth((~LAND).astype(np.float32), 18)
    summer_n = m in (4, 5, 6, 7, 8)
    sub = lambda c, a: a*np.exp(-((lat - c)/8.0)**2)
    D = np.zeros(H, np.float32)
    D += sub(33, 6.0) if summer_n else sub(28, 3.0)
    D += sub(-28, 3.0) if summer_n else sub(-33, 6.0)
    D -= sub(58, 9.0) if not summer_n else sub(60, 3.0)
    D -= sub(-55, 3.0)
    O = D[:, None]*fo
    O -= O.mean(1, keepdims=True)
    P = np.interp(-lat, -ZL, zon)[:, None] - k*A + O
    P = smooth(P, 6)
    P += PMEAN - float((P*cosl).sum()/cosl.sum())
    return P.astype(np.float32)

PJ, PU = slp(0, Z_JAN), slp(6, Z_JUL)
# review E19 (AGENTS.md rule 1): Tavok's values are those of the published issue of 24 December 2026 (tavok_lock.py)
from tavok_lock import lock_array
PJ, PU = lock_array(PJ, 'slp', 'jan'), lock_array(PU, 'slp', 'jul')
HIGH = ELV > 1500                                                         # reduction to sea level not meaningful

# ---------------------------------------------------------------- ITCZ
def itcz(P, m):
    band = np.abs(lat) <= 22
    S = P + 6.0*smooth(DES, 10) + 0.004*np.abs(lat)[:, None]**2          # avoid desert heat lows (review J5: they are penalised, not sought); keep near the equator
    S = np.where(band[:, None], S, 1e9)
    i = np.argmin(S, axis=0)
    y = lat[i]
    yy = np.concatenate([y, y, y]); yy = ndi.gaussian_filter1d(ndi.median_filter(yy, 61), 25)[W:2*W]
    return yy

IJ, IU = itcz(PJ, 0), itcz(PU, 6)
# third review W7 (review V3): the argmin of the pressure rests on one row for tens of degrees over the oceans; the line
# is smoothed and given a gentle wandering (about +-1.5 degrees) here, where it is made, so every plate reads one line
_lw = np.radians(-180 + (np.arange(W) + 0.5)*360/W)
_wv = 1.0*np.sin(5*_lw + 0.7) + 0.5*np.sin(11*_lw + 2.1)
IJ = ndi.gaussian_filter1d(IJ.astype(np.float64), 40, mode='wrap') + _wv; IU = ndi.gaussian_filter1d(IU.astype(np.float64), 40, mode='wrap') + _wv

# ---------------------------------------------------------------- centres of action
import os
labels = json.load(open('map_labels.json' if os.path.exists('map_labels.json') else '../map_labels.json'))
def clean(n):
    n = re.sub(r'\(.*?\)', '', n).replace('*', '').strip()
    n = re.sub(r'\s+', ' ', n).replace('- ', '')
    if n.isupper(): n = n.title()
    for w in (' Sea', ' Bay', ' Bight', ' Lake', ' Strait', ' Passage', ' Deep'):
        if n.endswith(w): n = n[:-len(w)]
    n = re.sub(r'^(Gulf of|Lake|Baie d\'|Bahia del) ?', '', n)
    return n.strip()
SEAS = [(clean(d['name']), d['x']*W/4000, d['y']*H/2000) for d in labels['seas'] if 'Unnamed' not in d['name'] and 'Sanctuary' not in d['name'] and 'Reef' not in d['name']]
NATS = [(clean(d['name']), d['x']*W/4000, d['y']*H/2000) for d in labels['nations'] if 'RESERVED' not in d['name']]
def dist_km(x1, y1, x2, y2):
    la1, la2 = np.radians(90 - (y1 + 0.5)*180/H), np.radians(90 - (y2 + 0.5)*180/H)
    dl = np.radians((x2 - x1)*360/W); dl = (dl + np.pi) % (2*np.pi) - np.pi
    return 6371*np.arccos(np.clip(np.sin(la1)*np.sin(la2) + np.cos(la1)*np.cos(la2)*np.cos(dl), -1, 1))
def names_for(x, y, land):
    pool = [(t, t in NATS) for t in NATS + SEAS]
    pool.sort(key=lambda u: dist_km(x, y, u[0][1], u[0][2])*(1.0 if u[1] == land else 1.6))
    out = []
    for (n, _, _), _ in pool:
        n = n.split()[-1] if len(n.split()) > 2 else n
        if n not in out: out.append(n)
    return out
def extrema(P, sign, thr, size=110):
    Q = np.where(HIGH, np.nan, P)
    Qf = np.nan_to_num(Q, nan=PMEAN)
    Qe = np.concatenate([Qf, Qf, Qf], 1)
    f = ndi.maximum_filter if sign > 0 else ndi.minimum_filter
    M = (f(Qe, size=size, mode='nearest') == Qe)[:, W:2*W]
    out = []
    for i, j in zip(*np.nonzero(M)):
        v = P[i, j]
        if HIGH[i, j] or (sign > 0 and v < thr) or (sign < 0 and v > thr) or abs(lat[i]) > 84: continue
        if sign > 0 and abs(lat[i]) < 12: continue
        # prominence: the centre must stand out from its surroundings (ring at about 2000 km)
        ring = P[max(0, i-90):i+90, :].take(np.arange(j-90, j+90) % W, axis=1)
        if sign > 0 and v - np.percentile(ring, 25) < 3: continue
        if sign < 0 and np.percentile(ring, 75) - v < 3: continue
        out.append((int(i), int(j), float(v)))
    out.sort(key=lambda t: -sign*t[2]); keep = []
    for t in out:
        if all(dist_km(t[1], t[0], u[1], u[0]) > 1500 for u in keep): keep.append(t)
    return keep

CENT = []
for mon, P in (('January', PJ), ('July', PU)):
    for sign, thr, kind in ((1, 1018, 'High'), (-1, 1006, 'Low')):
        for i, j, v in extrema(P, sign, thr):
            CENT.append(dict(month=mon, kind=kind, i=i, j=j, p=round(v, 0), lat=float(lat[i]), lon=float(lon[j]), land=bool(LAND[i, j])))
# merge the same centre across the two months (same kind, within 1800 km), name each group once
groups = []
for c in sorted(CENT, key=lambda c: -abs(c['p'] - PMEAN)):
    for g in groups:
        if g[0]['kind'] == c['kind'] and min(dist_km(c['j'], c['i'], h['j'], h['i']) for h in g) < 1800 and all(h['month'] != c['month'] for h in g):
            g.append(c); break
    else:
        groups.append([c])
used = set()
for g in groups:
    c0 = g[0]
    if c0['lat'] < -50 and c0['kind'] == 'Low':
        nm = 'Antargis Circumpolar Trough'; season = 'semi-permanent'
    else:
        suf = 'Heat Low' if (c0['kind'] == 'Low' and c0['land'] and abs(c0['lat']) < 45) else c0['kind']
        for base in names_for(c0['j'], c0['i'], c0['land']):
            nm = f"{base} {suf}"
            if nm not in used: break
        used.add(nm)
        if len(g) == 2: season = 'semi-permanent'
        else:
            winter = (g[0]['month'] == 'January') == (g[0]['lat'] > 0)
            season = ('winter' if winter else 'summer') + (', cold anticyclone' if g[0]['land'] and c0['kind'] == 'High' else (', thermal' if g[0]['land'] else ''))
    for c in g:
        c['name'] = nm; c['season'] = season
# the circumpolar trough: keep its deepest point in each month
CENT = [c for c in CENT if c['name'] != 'Antargis Circumpolar Trough'] + \
       [min((c for c in CENT if c['name'] == 'Antargis Circumpolar Trough' and c['month'] == m), key=lambda c: c['p']) for m in ('January', 'July')]
np.savez_compressed('ioaa_slp.npz', jan=PJ, jul=PU, high=HIGH, itcz_jan=IJ.astype(np.float32), itcz_jul=IU.astype(np.float32))
json.dump(CENT, open('ioaa_slp_centres.json', 'w'), indent=1)
print('SLP Jan %.1f-%.1f  Jul %.1f-%.1f' % (np.where(HIGH, np.nan, PJ).__array__()[~HIGH].min(), PJ[~HIGH].max(), PU[~HIGH].min(), PU[~HIGH].max()))
print('ITCZ Jan mean %.1f (min %.1f max %.1f)  Jul mean %.1f (min %.1f max %.1f)' % (IJ.mean(), IJ.min(), IJ.max(), IU.mean(), IU.min(), IU.max()))
for c in sorted(CENT, key=lambda c: (c['name'], c['month'])):
    print(f"{c['name']:32s} {c['month']:8s} {c['p']:6.0f}  {c['lat']:6.1f} {c['lon']:7.1f} {'land' if c['land'] else 'sea '} {c['season']}")
