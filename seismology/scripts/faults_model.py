# SIM 2026-17b - Faults and site conditions of Eurth (sheet 2 of SIM 2026-17).
# 1. Quaternary faults and folds, after the Quaternary Fault and Fold Database (Machette and
#    others, 2003): the onshore traces that take up the plate motion of SIM 2026-1 near each
#    boundary (main trace and splays of transforms, imbricate thrusts of collision belts, the
#    two border faults of rifts, forearc and arc-parallel faults above subduction zones) and
#    slow intraplate faults; slip rate, kind, length, maximum magnitude, latest movement.
# 2. Site conditions: Vs30 (time-averaged shear-wave velocity of the top 30 m) from the
#    geologic units of SIM 2026-8, relief, lowlands, deltas and valley alluvium, after the
#    hybrid geology-slope method (Wald and Allen, 2007; Thompson and others, 2014); NEHRP
#    site classes, the site coefficient F_PGA of the building codes, and the PGA of sheet 1
#    (2% in 50 years) at the surface.
import numpy as np, json, time
from scipy import ndimage as ndi
t0 = time.time()
src = open('shaking_model.py').read().split("# ---------- moment balance ----------")[0]
src = src.replace("from shaking_gmpe import median_ln, sigma, IMS\n", "")
exec(src)
rng = np.random.default_rng(1717)
# review R7: each draw has a generator of its own, seeded by where it is, so a change in one part of the map (a moved
# boundary, a new unit) no longer shifts every later draw and redraws every fault
def _rng_at(*key): return np.random.default_rng([1717] + [int(round(k)) & 0x7fffffff for k in key])
KM = 10.0075                                                # km per pixel at the equator
LANDN = landm & ~ice                                        # land without ice
GU = np.load('geounits.npy'); LV = np.load('clim/lv_new.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
CITY = json.load(open('cities_2026.json'))['cities']
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
# ---------- 1. faults ----------
def chains(kind):
    """consecutive boundary samples of one kind as polylines: (points, rates, normals)"""
    out_ = []; cur = []
    def flush(c):
        if len(c) >= 4:
            x_ = np.unwrap(np.array([q[1] for q in c]), period=W)
            out_.append([(q[0], float(x_[i]), *q[2:]) for i, q in enumerate(c)])
    for s_ in SP:
        if s_[0] != kind:
            if cur: flush(cur); cur = []
            continue
        if cur:
            dx = (s_[1] - cur[-1][1] + W/2) % W - W/2; dy = s_[2] - cur[-1][2]
            if np.hypot(dx, dy) > 12: flush(cur); cur = []
        cur.append(s_)
    if cur: flush(cur)
    return out_
def wiggle(n, amp_km, corr=8, rng=rng):
    w = ndi.gaussian_filter1d(rng.normal(0, 1, n + 2*corr), corr, mode='nearest')[corr:corr + n]
    return w/max(np.abs(w).max(), 1e-6)*amp_km
FAULTS = []
def add_trace(pts, nrm, off_km, kind, slip, tag):
    """offset a chain along its normals, add noise, cut into segments on land without ice"""
    pts = np.array(pts, float); nrm = np.array(nrm, float); n = len(pts)
    if n < 4: return
    rng = _rng_at(pts[0, 0] % W, pts[0, 1], pts[-1, 0] % W, pts[-1, 1], off_km, len(tag))
    off = off_km + wiggle(n, 6 + 0.08*abs(off_km), rng=rng)
    x = pts[:, 0] + nrm[:, 0]*off; y = pts[:, 1] + nrm[:, 1]*off
    on = LANDN[np.clip(y.astype(int), 0, H - 1), x.astype(int) % W]
    lat_ = 90 - y/H*180; cl_ = np.maximum(np.cos(np.radians(lat_)), 0.1)
    step = np.r_[0, np.hypot(np.diff(x)*KM*cl_[1:], np.diff(y)*KM)]
    i = 0
    while i < n:
        if not on[i]: i += 1; continue
        Lk = rng.uniform(70, 380); j = i; acc = 0.0              # a segment of 70 to 380 km
        while j + 1 < n and on[j + 1] and acc + step[j + 1] < Lk and step[j + 1] < 80: j += 1; acc += step[j]
        if acc >= 40:
            seg = np.stack([x[i:j + 1], y[i:j + 1]], 1)
            sl = min(slip, 8.0) if kind == 'normal' else slip   # continental rifts open slowly
            FAULTS.append(dict(pts=seg, kind=kind, slip=float(sl*rng.uniform(0.7, 1.3)), tag=tag,
                               side=1 if off_km >= 0 else -1, nrm=nrm[i:j + 1]))
        i = j + 1 + int(rng.integers(1, 3))                       # small step-overs between segments
for ch in chains('trans'):
    p = [(c[1], c[2]) for c in ch]; v = np.mean([c[3] for c in ch])*10       # mm/yr
    t_ = np.gradient(np.array(p, float), axis=0); t_ /= np.maximum(np.hypot(t_[:, 0], t_[:, 1]), 1e-6)[:, None]
    nr = np.stack([-t_[:, 1], t_[:, 0]], 1)/KM
    add_trace(p, nr, 0, 'strike-slip', 0.7*v, 'main')
    for o in (-45, 40): add_trace(p, nr, o, 'strike-slip', 0.12*v, 'splay')
for ch in chains('coll'):
    p = [(c[1], c[2]) for c in ch]; v = np.mean([c[3] for c in ch])*10
    nr = np.array([(c[6], c[7]) for c in ch], float)          # px per km towards the lower plate
    for o, share in ((-90, 0.08), (-40, 0.12), (10, 0.15), (60, 0.10), (120, 0.05)):
        add_trace(p, nr, o, 'reverse', share*v, 'thrust belt')
for ch in chains('mega'):
    p = [(c[1], c[2]) for c in ch]; v = np.mean([c[3] for c in ch])*10
    nr = np.array([(c[6], c[7]) for c in ch], float)          # px per km landward
    add_trace(p, nr, 160, 'reverse', 0.03*v, 'forearc')
    add_trace(p, nr, 260, 'strike-slip', 0.08*v, 'arc-parallel')
for kind_ in ('rift',):
    for ch in chains(kind_):
        p = [(c[1], c[2]) for c in ch]; v = np.mean([c[3] for c in ch])*10
        t_ = np.gradient(np.array(p, float), axis=0); t_ /= np.maximum(np.hypot(t_[:, 0], t_[:, 1]), 1e-6)[:, None]
        nr = np.stack([-t_[:, 1], t_[:, 0]], 1)/KM
        for o in (-28, 28): add_trace(p, nr, o, 'normal', 0.35*v, 'rift border')
for r_ in D['IRIFT']:
    pp = np.array(r_['pts'], float)
    if len(pp) < 2: continue
    # resample at about 30 km
    d = np.r_[0, np.cumsum(np.hypot(np.diff(pp[:, 0]), np.diff(pp[:, 1])))]; s = np.arange(0, d[-1], 3.0)
    q = np.stack([np.interp(s, d, pp[:, 0]), np.interp(s, d, pp[:, 1])], 1)
    t_ = np.gradient(q, axis=0); t_ /= np.maximum(np.hypot(t_[:, 0], t_[:, 1]), 1e-6)[:, None]
    nr = np.stack([-t_[:, 1], t_[:, 0]], 1)/KM
    for o in (-20, 20): add_trace(q, nr, o, 'normal', 0.6, 'intraplate rift')
# slow intraplate faults, preferably on old orogenic belts reactivated (Pzo, Mzo)
ok = LANDN & np.isin(GU, (17, 18, 19, 20, 16))
yy, xx = np.nonzero(ok[::4, ::4])
_key = np.random.default_rng(1718).random(ok[::4, ::4].shape)        # review R7: a fixed score for every cell, so the
pick = np.argsort(_key[yy, xx])[:150]                                   # picks do not change with the size of the mask
for k in pick:
    y0, x0 = yy[k]*4 + 2.0, xx[k]*4 + 2.0; rng = _rng_at(x0, y0, 7); ang = rng.uniform(0, np.pi); n = int(rng.uniform(25, 90)/3) + 2
    lat = 90 - y0/H*180; cl = max(np.cos(np.radians(lat)), 0.15)
    s = (np.arange(n)*3.0 - n*1.5)/KM                                     # review N4: 25-90 km, 3 km steps, in pixels
    p = np.stack([x0 + s*np.cos(ang)/cl, y0 + s*np.sin(ang)], 1)
    t_ = np.array([np.cos(ang)/cl, np.sin(ang)]); t_ /= np.hypot(*t_)
    nr = np.tile([[-t_[1]/(KM*cl), t_[0]/KM]], (n, 1))
    add_trace(p, nr, 0, ['reverse', 'strike-slip', 'normal'][rng.integers(3)], float(10**rng.uniform(-2.3, -1.0)), 'intraplate')
# attributes: length, maximum magnitude (Wells and Coppersmith, 1994, table 2A, by kind of slip), latest movement
# review of 22 December N4: one relation served every kind; a long normal fault breaks in segments (the longest known
# ruptures are about 100 km), so its length counts up to 110 km (about M 7.6)
WC = {'strike-slip': (5.16, 1.12), 'reverse': (5.00, 1.22), 'normal': (4.86, 1.32)}
def max_mag(f):
    a, b = WC[f['kind']]; L = min(f['L'], 110.0) if f['kind'] == 'normal' else f['L']
    return float(min(a + b*np.log10(max(L, 10)), 8.3))
EVQ = np.load('quakes.npy')
def length_km(p):
    lat = 90 - p[:, 1]/H*180; cl = np.cos(np.radians(lat))
    dx = (np.diff(p[:, 0]) + W/2) % W - W/2
    return float(np.sum(np.hypot(dx*KM*cl[:-1], np.diff(p[:, 1])*KM)))
AGES = ['Historical (< 150 years)', 'Latest Quaternary (< 15 ka)', 'Late Quaternary (< 130 ka)',
        'Middle and late Quaternary (< 750 ka)', 'Quaternary (< 1.6 Ma)']
for f in FAULTS:
    f['L'] = length_km(f['pts']); f['M'] = max_mag(f)
    near = np.hypot((EVQ[:, 0] - f['pts'][:, 0].mean() + W/2) % W - W/2, EVQ[:, 1] - f['pts'][:, 1].mean())
    big = ((near < 0.6*f['L']/KM) & (EVQ[:, 3] >= 6.5) & (EVQ[:, 2] < 40)).any()
    s = f['slip']; rng = _rng_at(f['pts'][0, 0] % W, f['pts'][0, 1], 11)
    f['age'] = 0 if (s >= 5 and (big or rng.random() < 0.3)) else 1 if s >= 1 else 2 if s >= 0.2 else (3 if rng.random() < 0.6 else 4) if s >= 0.05 else 4
    nv = NAT[np.clip(f['pts'][:, 1].astype(int), 0, H - 1), f['pts'][:, 0].astype(int) % W]; nv = nv[nv > 0]
    f['nation'] = NATN[np.bincount(nv).argmax() - 1] if len(nv) else ''
print('faults', len(FAULTS), 'km %.0f' % sum(f['L'] for f in FAULTS), 'by age', np.bincount([f['age'] for f in FAULTS], minlength=5),
      f'{time.time()-t0:.0f} s')
# names from the nearest city on the map
CX = np.array([c['x'] for c in CITY]); CY = np.array([c['y'] for c in CITY])
used = set()
def name_of(f):
    m = f['pts'][len(f['pts'])//2]
    d = np.hypot(((CX - m[0] + W/2) % W - W/2)*np.cos(np.radians(90 - m[1]/H*180)), CY - m[1])
    # a published fault keeps its name: the cities of the nations of 26-12-2026 name only a fault that had none
    late = np.array([c['nation'] in ('Bovad', 'Halare') for c in CITY]); o_ = np.argsort(d)
    for k in list(o_[~late[o_]][:6]) + list(o_[late[o_]][:6]):
        if d[k] > 45: continue
        base = CITY[k]['name'].split(',')[0]
        if any(w in base.split() for w in ('Sea', 'Ocean', 'Gulf', 'Bay', 'coast', 'port', 'Southern', 'Northern', 'Island', 'Islands')) or base.startswith('Alharun'): continue
        nm = base + (' Thrust' if f['kind'] == 'reverse' else ' Fault Zone' if f['L'] > 300 else ' Fault')
        if nm not in used: used.add(nm); return nm
    return None
for f in sorted(FAULTS, key=lambda f: -f['slip']*f['L']):
    f['name'] = name_of(f)
# ---------- 2. site conditions ----------
UNIT_VS = {7: 270, 8: 330, 9: 420, 10: 480, 11: 700, 12: 800, 13: 620, 14: 950, 15: 1200, 16: 650, 17: 900, 18: 1000, 19: 1300, 20: 1600}
vs = np.full((H, W), np.nan, np.float32)
for u, v in UNIT_VS.items(): vs[GU == u] = v
_miss = LANDN & ~np.isfinite(vs)                                            # review N5: land whose unit has no Vs30 takes its
if _miss.any():                                                             # nearest neighbour's, not the softest class
    _, (_my, _mx) = ndi.distance_transform_edt(~np.isfinite(vs), return_indices=True); vs[_miss] = vs[_my[_miss], _mx[_miss]]
E = np.load('clim/ioaa_elev.npy').astype(np.float32)
gy, gx = np.gradient(ndi.gaussian_filter(E, 0.8))
lat = 90 - (np.arange(H) + 0.5)/H*180
slope = np.hypot(gx/(KM*1e3*np.maximum(np.cos(np.radians(lat)), 0.1)[:, None]), gy/(KM*1e3))
sref = np.median(slope[LANDN]); vs *= np.clip((np.maximum(slope, 1e-6)/sref)**0.15, 0.88, 1.35)
vs[LANDN & (LV == 1)] *= 0.9                                               # coastal and interior lowlands
riv = ndi.binary_dilation(np.load('geo_rivers8.npy').reshape(H, 2, W, 2).max(axis=(1, 3)), iterations=1)
val = LANDN & riv & (LV <= 2); vs[val] = np.minimum(vs[val], 320)*0.85       # valley alluvium
SED = np.load('sediment.npy'); coast = ndi.distance_transform_edt(LANDN | ice) < 3
delta = LANDN & (LV == 1) & (SED > 3) & coast & (GU == 7); vs[delta] *= 0.62  # deltas and soft coastal clays
noise = ndi.gaussian_filter(np.random.default_rng(1719).normal(0, 1, (H, W)).astype(np.float32), 2.5); noise /= noise[LANDN].std()
vs *= np.exp(0.10*noise); vs = np.clip(vs, 120, 2500); vs[~LANDN] = np.nan
VSB = [0, 180, 240, 300, 360, 490, 620, 760, 1500, 1e9]
CLS = np.digitize(np.nan_to_num(vs, nan=0), VSB[1:-1])                     # 0 ... 8, E to A
def nehrp(v): return 'E' if v < 180 else 'D' if v < 360 else 'C' if v < 760 else 'B' if v < 1500 else 'A'
# F_PGA, ASCE 7-16 table 11.8-1, interpolated in the rock PGA
FT = {'A': [0.8]*6, 'B': [0.9]*6, 'C': [1.3, 1.2, 1.2, 1.2, 1.2, 1.2], 'D': [1.6, 1.4, 1.3, 1.2, 1.1, 1.1], 'E': [2.4, 1.9, 1.6, 1.4, 1.2, 1.1]}
PG = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
G = np.load('shaking.npz')
def up(A):
    a = np.log(np.maximum(A, 1e-4)); a = np.concatenate([a[:, -2:], a, a[:, :2]], 1)
    z = ndi.zoom(a, (H/A.shape[0], W/A.shape[1]), order=3, mode='nearest'); off = int(round(2*W/A.shape[1]))
    return np.exp(z[:H, off:off + W])
P2 = up(G['pga2475']).astype(np.float32)
F = np.full((H, W), np.nan, np.float32)
lettr = np.full((H, W), '', '<U1')
for c in 'ABCDE':
    lo, hi = {'A': (1500, 1e9), 'B': (760, 1500), 'C': (360, 760), 'D': (180, 360), 'E': (0, 180)}[c]
    m = LANDN & (np.nan_to_num(vs) >= lo) & (np.nan_to_num(vs) < hi)
    F[m] = np.interp(P2[m], PG, FT[c])
SURF = (P2*F).astype(np.float32)
area = np.cos(np.radians(lat))[:, None]*LANDN
share = {c: float(area[LANDN & (CLS >= a) & (CLS <= b)].sum()/area.sum()) for c, (a, b) in
         {'E': (0, 0), 'D': (1, 3), 'C': (4, 6), 'B': (7, 7), 'A': (8, 8)}.items()}
print('Vs30 class shares', {k: round(v, 3) for k, v in share.items()})
# capitals
CAP = json.load(open('capitals_2026.json'))['capitals']; SJ = {c['capital'] + c['nation']: c for c in json.load(open('shaking.json'))['capitals']}
CT = []
for c in CAP:
    iy, ix = int(np.clip(c['y'], 0, H - 1)), int(c['x']) % W
    win = (slice(max(iy - 1, 0), iy + 2), slice(max(ix - 1, 0), ix + 2))
    v = np.nanmedian(vs[win]) if np.isfinite(vs[win]).any() else np.nan
    if not np.isfinite(v): continue
    rock = SJ[c['capital'] + c['nation']]['pga2475']; cl = nehrp(v)
    f_ = float(np.interp(rock, PG, FT[cl])); CT.append(dict(capital=c['capital'], nation=c['nation'], x=c['x'], y=c['y'], vs30=float(v), cls=cl, f=f_, rock=rock, surf=rock*f_))
np.savez_compressed('site.npz', vs30=np.nan_to_num(vs, nan=0).astype(np.float32), fpga=np.nan_to_num(F, nan=0), surf=np.nan_to_num(SURF, nan=0))
FJ = [dict(name=f['name'], kind=f['kind'], tag=f['tag'], slip=round(f['slip'], 3), L=round(f['L']), M=round(f['M'], 1), age=f['age'],
           nation=f['nation'], pts=[[round(float(a), 1), round(float(b), 1)] for a, b in f['pts']], side=f['side']) for f in FAULTS]
json.dump(dict(faults=FJ, ages=AGES, capitals=CT, shares=share), open('faults.json', 'w'), ensure_ascii=False)
top = sorted([f for f in FJ if f['name']], key=lambda f: -f['slip']*min(f['L'], 600))[:14]
for f in top: print(f"{f['name']:28s} {f['nation']:16s} {f['kind']:11s} L {f['L']:5d} slip {f['slip']:5.1f} M {f['M']} age {f['age']}")
print(sorted([(round(c['surf'], 2), c['capital'], c['cls'], round(c['vs30'])) for c in CT])[-10:])
print(f'done {time.time()-t0:.0f} s')
