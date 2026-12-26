# SIM 2026-18 - Volcanic hazard of Eurth, after the USGS Volcano Hazards Program.
# 1. Threat ranking of every volcano of SIM 2026-2 by the method of the National Volcanic Early
#    Warning System (Ewert and others, 2005, 2018): a hazard score (kind of volcano, largest
#    eruption, recurrence, pyroclastic flows, lahars, lava, tsunami, sector collapse, snow and
#    ice, unrest) times an exposure score (people within 10 and 30 km, airports within 300 km,
#    air routes, infrastructure, populated islands); five threat levels.
# 2. Ashfall: annual probability of 1 cm of ash or more, from every volcano's eruptions by size
#    (VEI 3 to its largest) and the winds of the IOAA Climate Atlas (Plate 3c) in January and
#    July; ash at cruise altitude in days a year; modelled air routes and their exposure.
# 3. Pyroclastic-flow zones and lahar paths of each volcano on land.
import numpy as np, json, unicodedata, time
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
D = json.load(open('volc.json')); V = D['V']
rng = np.random.default_rng(1818)
KM = 10.0075; R_E = 6371.0
LANDN = landm & ~ice
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.cos(np.radians(lat))
E = np.load('clim/ioaa_elev.npy').astype(np.float32)
_SN = np.load('clim/ioaa_snow.npz'); SNOWCAP = _SN['perm'] | _SN['glac'] | (np.nan_to_num(_SN['maxd']) >= 50)   # review A26: snow and ice of Plate 8a
LV = np.load('clim/lv_new.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
POPN = json.load(open('population_2026.json'))['population']
CITY = json.load(open('cities_2026.json'))['cities']
def norm(x): return unicodedata.normalize('NFD', x).encode('ascii', 'ignore').decode().lower().replace('-', ' ').replace('oe', 'o').strip()
PK = {norm(k): k for k in POPN}; ALIAS = {'mejilia': 'Lenelia'}
# ---------- population ----------
area = (KM*KM*CL)[:, None]*np.ones((1, W), np.float32)
POP = np.zeros((H, W), np.float32); CPOP = np.zeros((H, W), np.float32)
cities_by = {}
for c in CITY: cities_by.setdefault(norm(c['nation']), []).append(c)
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if not m.any(): continue
    key = ALIAS.get(norm(nm)) or PK.get(norm(nm))
    p = POPN.get(key, 0) if key else 0
    if p <= 0: p = 10*area[m].sum()
    w = np.where(LV >= 4, 0.3, np.where(LV == 3, 0.6, 1.0))[m]*area[m]
    cs = cities_by.get(norm(key or nm), [])
    share = 0.6 if cs else 0.0
    POP[m] += (1 - share)*p*w/w.sum()
    if cs:
        cw = np.array([3.0 if c['capital'] else 1.0 for c in cs])
        for c, ww in zip(cs, cw):
            CPOP[int(np.clip(c['y'], 0, H - 1)), int(c['x']) % W] += share*p*ww/cw.sum()
POP += ndi.gaussian_filter(CPOP, 1.2, mode=('nearest', 'wrap'))
print('population %.2f billion' % (POP.sum()/1e9), f'{time.time()-t0:.0f} s')
def gdist(x0, y0, X, Y):
    p0, l0 = np.radians(90 - y0/H*180), np.radians(x0/W*360 - 180)
    p1, l1 = np.radians(90 - Y/H*180), np.radians(X/W*360 - 180)
    a = np.sin((p1 - p0)/2)**2 + np.cos(p0)*np.cos(p1)*np.sin((l1 - l0)/2)**2
    return 2*R_E*np.arcsin(np.sqrt(np.clip(a, 0, 1)))
def pop_within(x, y, rkm):
    r = int(rkm/KM/max(np.cos(np.radians(90 - y/H*180)), 0.1)) + 2; ry = int(rkm/KM) + 2
    ys = np.arange(max(int(y) - ry, 0), min(int(y) + ry + 1, H)); xs = np.arange(int(x) - r, int(x) + r + 1)
    YY, XX = np.meshgrid(ys, xs, indexing='ij')
    d = gdist(x, y, XX + 0.5, YY + 0.5)
    return float(POP[YY, XX % W][d <= rkm].sum())
# ---------- air routes between the capitals of the larger nations ----------
caps = [c for c in CITY if c['capital']]
hub = []
for c in caps:
    key = PK.get(norm(c['nation'])) or c['nation']; p = POPN.get(key, 0)
    if p >= 8e6: hub.append((c, p))
pairs = []
for i in range(len(hub)):
    for j in range(i + 1, len(hub)):
        (a, pa), (b, pb) = hub[i], hub[j]
        d = float(gdist(a['x'], a['y'], np.array(b['x']), np.array(b['y'])))
        if d < 700: continue
        pairs.append((pa*pb/d**1.2, d, a, b))
pairs.sort(key=lambda t: -t[0]); ROUTES = []
def gc_path(a, b, n=120):
    p0, l0 = np.radians(90 - a['y']/H*180), np.radians(a['x']/W*360 - 180)
    p1, l1 = np.radians(90 - b['y']/H*180), np.radians(b['x']/W*360 - 180)
    v0 = np.array([np.cos(p0)*np.cos(l0), np.cos(p0)*np.sin(l0), np.sin(p0)]); v1 = np.array([np.cos(p1)*np.cos(l1), np.cos(p1)*np.sin(l1), np.sin(p1)])
    om = np.arccos(np.clip(v0 @ v1, -1, 1)); t = np.linspace(0, 1, n)[:, None]
    v = (np.sin((1 - t)*om)*v0 + np.sin(t*om)*v1)/np.sin(om)
    la = np.degrees(np.arcsin(v[:, 2])); lo = np.degrees(np.arctan2(v[:, 1], v[:, 0]))
    x = np.unwrap((lo + 180)/360*W, period=W); y = (90 - la)/180*H
    return np.stack([x, y], 1)
for g, d, a, b in pairs[:180]:
    ROUTES.append(dict(a=a['name'], b=b['name'], na=a['nation'], nb=b['nation'], km=d, pts=gc_path(a, b)))
RX = np.concatenate([r['pts'] for r in ROUTES])
# ---------- volcano attributes ----------
HOT = {h['code']: h for h in D['HOT']}
CX = np.array([c['x'] for c in CITY]); CY = np.array([c['y'] for c in CITY])
def bearing(dx, dy):
    a = (np.degrees(np.arctan2(dx, -dy)) + 360) % 360
    return ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW'][int((a + 22.5)//45) % 8]
P3 = {'high': 0.06, 'moderate': 0.025, 'low': 0.008, 'extinct': 0.0}
VMAX = {'arc': 5, 'caldera': 7, 'rift': 4, 'hotspot': 3, 'plateau': 2, 'leaky': 2, 'intraplate': 5, 'extinct': 0}
EXPLOSIVE = ('arc', 'caldera', 'intraplate')
VOL = []
counter = {}
for k, v in enumerate(V):
    s = v['setting']; x, y = v['x'], v['y']; iy, ix = int(np.clip(y, 0, H - 1)), int(x) % W
    land = bool(LANDN[iy, ix] or ice[iy, ix])
    vmax = VMAX[s] + (1 if (s == 'arc' and v['rate'] > 6) else 0) + (1 if (s == 'hotspot' and land) else 0)
    if not land and s in ('arc', 'rift'): vmax -= 1
    p3 = P3[v['activity']]*(1.0 if land else 0.6)
    elev = float(E[iy, ix]); snow = land and (bool(SNOWCAP[max(iy - 2, 0):iy + 3, max(ix - 2, 0):ix + 3].any()) or bool(ice[max(iy - 2, 0):iy + 3, max(ix - 2, 0):ix + 3].any()))
    # hazard factors (NVEWS)
    hz = dict(type=1 if s in EXPLOSIVE else 0, vei=max(0, min(vmax - 2, 4)), explosive500=1 if (s in EXPLOSIVE and v['activity'] in ('high', 'moderate')) else 0,
              recurrence={'high': 4, 'moderate': 3, 'low': 1, 'extinct': 0}[v['activity']], pdc=1 if vmax >= 4 else 0, lahar=1 if land and vmax >= 3 else 0,
              lava=1 if s in ('rift', 'hotspot', 'arc', 'plateau', 'leaky') else 0, hydrothermal=1 if s in ('caldera', 'arc') and v['activity'] == 'high' else 0,
              tsunami=1 if (not land or ndi.distance_transform_edt is None) else 0, collapse=1 if (s == 'arc' and land and elev > 2000) else 0,
              snow=1 if snow else 0)
    hz['tsunami'] = 1 if not land else int(not LANDN[max(iy - 3, 0):iy + 4, max(ix - 3, 0):ix + 4].all())
    pu = {'high': 0.45, 'moderate': 0.2, 'low': 0.05, 'extinct': 0}[v['activity']]
    hz['unrest'] = int(rng.random() < pu) + int(rng.random() < pu) + int(rng.random() < pu)
    if s == 'extinct': hz = {kk: 0 for kk in hz}
    p10, p30, p100, p300 = (pop_within(x, y, r) for r in (10, 30, 100, 300))
    near_route = bool((np.hypot((RX[:, 0] - x + W/2) % W - W/2, RX[:, 1] - y) < 40).any())
    dcap = min([float(gdist(x, y, np.array(c['x']), np.array(c['y']))) for c in caps])
    isl = land and ndi.label(LANDN[max(iy - 40, 0):iy + 41, max(ix - 40, 0):ix + 41])[0].max() >= 1 and \
        (lambda L, c: (L == L[c]).sum() < 1200 if L[c] > 0 else False)(ndi.label(LANDN[max(iy - 40, 0):iy + 41, max(ix - 40, 0):ix + 41])[0], (min(iy, 40), min(ix, 40)))
    ex = dict(vpi30=np.log10(max(p30, 1)), near=float(np.clip(np.log10(max(p10, 1)) - 2, 0, 4)), aviation=float(np.clip(np.log10(max(p300, 1)) - 5.5, 0, 3)),
              regional=1 if near_route else 0, power=1 if p100 > 1e6 else 0, transport=1 if p30 > 1e4 else 0,
              development=1 if dcap < 100 else 0, island=1 if (isl and p30 > 1e3) else 0)
    HS = float(sum(hz.values())); ES = float(sum(ex.values())); T = HS*ES
    if s == 'hotspot':
        code = min(HOT, key=lambda c: np.hypot(HOT[c]['x'] - x, HOT[c]['y'] - y)); name = HOT[code]['name'].replace(' Hotspot', '')
    elif v.get('code'):
        code, name = v['code'], v.get('name', '')
    else:
        pre = {'arc': 'A', 'caldera': 'C', 'rift': 'R', 'plateau': 'P', 'leaky': 'L'}[s]; counter[pre] = counter.get(pre, 0) + 1
        code, name = f"{pre}{counter[pre]}", ''
    dd = np.hypot(((CX - x + W/2) % W - W/2)*np.cos(np.radians(90 - y/H*180)), CY - y)
    dd = np.where([any(w in c['name'].split() for w in ('Sea', 'Ocean', 'Gulf', 'Bay', 'coast', 'port', 'Southern', 'Northern')) for c in CITY], 1e9, dd)
    kc = int(np.argmin(dd)); dkm = float(gdist(x, y, np.array(CX[kc]), np.array(CY[kc])))
    where = f"{dkm:.0f} km {bearing((x - CX[kc] + W/2) % W - W/2, y - CY[kc])} of {CITY[kc]['name'].split(',')[0]}" if dkm >= 5 else f"at {CITY[kc]['name']}"
    nat = NATN[NAT[iy, ix] - 1] if NAT[iy, ix] > 0 else ''
    VOL.append(dict(i=k, code=code, name=name, x=x, y=y, setting=s, land=land, activity=v['activity'], vmax=vmax, p3=p3, snow=snow,
                    pop10=p10, pop30=p30, pop100=p100, H=HS, E=ES, T=T, where=where, nation=nat))
def level(T): return 'Very high' if T >= 112 else 'High' if T >= 63 else 'Moderate' if T >= 30 else 'Low' if T >= 6 else 'Very low'
for v in VOL: v['level'] = level(v['T'])
from collections import Counter
print('threat levels', Counter(v['level'] for v in VOL), f'{time.time()-t0:.0f} s')
# ---------- ashfall and ash aloft ----------
UP = np.load('clim/ioaa_upper.npz')
def wind_at(x, y, season):
    j, i = int(x/W*2000) % 2000, int(np.clip(y/H*1000, 0, 999))
    return (float(UP['uj'][i, j]), float(UP['vj'][i, j])) if season == 'jan' else (float(UP['uu'][i, j]), float(UP['vu'][i, j]))
AREA1 = {3: 300, 4: 3e3, 5: 3e4, 6: 3e5, 7: 3e6}              # km^2 under 1 cm of ash
AREA10 = {k: v/12 for k, v in AREA1.items()}                    # under 10 cm
CLOUD = {3: 5e4, 4: 3e5, 5: 2e6, 6: 1e7, 7: 3e7}                # ash at cruise altitude
DAYS = {3: 1, 4: 3, 5: 6, 6: 15, 7: 40}
G2 = 2                                                          # field grid: 2000 x 1000 (20 km)
gh, gw = H//G2, W//G2
def _fan(step, sd=13.0, top=28):                                 # directions about the mean wind, degrees, and their weights
    a = np.arange(-top, top + 1, step); w = np.exp(-0.5*(a/sd)**2); return tuple(zip(a.tolist(), (w/w.sum()).tolist()))
FAN = dict(fine=_fan(4), coarse=_fan(7))
def ellipse(x, y, akm, u, v, aspect_k=8.0, fan='fine'):
    """window (rows, cols) and share of the eruptions whose ash reaches each cell of the 20 km grid: a downwind ellipse of area
    akm (km^2), for winds spread about the mean one, with a soft edge (review F52: one sharp ellipse for each season drew slabs
    with edges along the parallels, the wind being nearly zonal)"""
    sp = np.hypot(u, v); asp = float(np.clip(1 + sp/aspect_k, 1, 7))
    a = np.sqrt(akm*asp/np.pi); b = akm/(np.pi*a)
    th = np.arctan2(-v, u) if sp > 0.5 else 0.0                # map y grows southwards
    cx_km = 0.6*a if sp > 0.5 else 0.0
    cl = max(np.cos(np.radians(90 - y/H*180)), 0.05)
    R = 1.35*(a + cx_km)/KM/G2 + 2
    r0, r1 = max(int(y/G2 - R), 0), min(int(y/G2 + R) + 1, gh)
    cr = min(int(R/cl) + 1, gw//2); c0 = int(x/G2) - cr; cols = np.arange(c0, int(x/G2) + cr + 1) % gw
    X = (cols + 0.5)*G2; Y = (np.arange(r0, r1) + 0.5)*G2
    dx = (((X[None, :] - x + W/2) % W - W/2)*KM*cl); dy = (Y[:, None] - y)*KM*np.ones_like(dx)
    out = np.zeros(np.broadcast_shapes(dx.shape, dy.shape))
    for da, wt in (FAN[fan] if sp > 0.5 else ((0, 1.0),)):
        ux, uy = np.cos(th + np.radians(da)), np.sin(th + np.radians(da))
        s_ = dx*ux + dy*uy - cx_km; t_ = -dx*uy + dy*ux
        q = np.sqrt((s_/a)**2 + (t_/b)**2); out += wt/(1 + np.exp(np.clip((q - 1)/0.06, -40, 40)))
    out[out < 0.06] = 0                                                     # no thin tail far beyond the 1 cm line (review F71)
    return (slice(r0, r1), cols), out
def addto(A, win, m, val):
    rs, cols = win; sub = A[rs][:, cols]; sub += val*m; A[rs.start:rs.stop, cols] = sub
ASH = np.zeros((gh, gw)); ALOFT = np.zeros((gh, gw))
for v in VOL:
    if v['vmax'] < 3 or v['p3'] <= 0: continue
    for k in range(3, v['vmax'] + 1):
        pk = v['p3']*(0.3**(k - 3) - (0.3**(k - 2) if k < v['vmax'] else 0))
        for season, w_ in (('jan', 0.4), ('jul', 0.4), ('calm', 0.2)):
            u, vv = wind_at(v['x'], v['y'], season) if season != 'calm' else (0.0, 0.0)
            if v['land'] or k >= 4:
                win, m = ellipse(v['x'], v['y'], AREA1[k], u, vv); addto(ASH, win, m, w_*pk)
            win, m = ellipse(v['x'], v['y'], CLOUD[k], u, vv, 6.0, 'coarse'); addto(ALOFT, win, m, w_*pk*DAYS[k])
ASH = np.minimum(ASH, 0.5); print('ash fields', f'{time.time()-t0:.0f} s', 'max p %.4f, max days %.2f' % (ASH.max(), ALOFT.max()))
for r in ROUTES:
    p = r['pts']; j = (p[:, 0]/G2).astype(int) % gw; i = np.clip((p[:, 1]/G2).astype(int), 0, gh - 1)
    r['days'] = float(ALOFT[i, j].max()); r['mean'] = float(ALOFT[i, j].mean())
    # the volcano that most threatens it
    best = None
    for v in VOL:
        if v['vmax'] < 4: continue
        d = np.hypot((p[:, 0] - v['x'] + W/2) % W - W/2, p[:, 1] - v['y']).min()*KM
        sc = v['p3']*CLOUD[min(v['vmax'], 7)]**0.5/max(d, 50)
        if best is None or sc > best[0]: best = (sc, v['code'])
    r['source'] = best[1] if best else ''
# ---------- pyroclastic-flow zones and lahar paths ----------
RPDC = {3: 5, 4: 10, 5: 20, 6: 40, 7: 80}
Es = ndi.gaussian_filter(E, 0.6)
def lahar_paths(v, maxkm):
    out_ = []
    x0, y0 = int(v['x']) % W, int(np.clip(v['y'], 1, H - 2))
    for dx0, dy0 in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)):
        x, y = (x0 + dx0) % W, y0 + dy0; path = [(x0 + 0.5, y0 + 0.5)]; L = 0.0
        if Es[y, x] >= Es[y0, x0]: continue
        while L < maxkm and LANDN[y, x]:
            path.append((x + 0.5, y + 0.5))
            nb = [((x + a) % W, y + b) for a in (-1, 0, 1) for b in (-1, 0, 1) if (a or b) and 0 < y + b < H - 1]
            nx, ny = min(nb, key=lambda q: Es[q[1], q[0]])
            if Es[ny, nx] >= Es[y, x] - 1e-3: break
            L += KM*np.hypot((nx - x + W/2) % W - W/2, ny - y); x, y = nx, ny
        if len(path) >= 3: out_.append(path)
    out_.sort(key=len, reverse=True); return out_[:3]
for v in VOL:
    if not v['land'] or v['vmax'] < 3: v['pdc'] = 0; v['lahars'] = []; continue
    v['pdc'] = RPDC[min(v['vmax'], 7)]
    v['lahars'] = lahar_paths(v, (60 if v['vmax'] <= 4 else 120)*(1.6 if v['snow'] else 1.0))
# ---------- outputs ----------
np.savez_compressed('volchaz.npz', ash=ASH.astype(np.float32), aloft=ALOFT.astype(np.float32), pop=POP.astype(np.float32))
VJ = [{k: (round(val, 4) if isinstance(val, float) else val) for k, val in v.items()} for v in VOL]
RJ = [dict(a=r['a'], b=r['b'], na=r['na'], nb=r['nb'], km=round(r['km']), days=round(r['days'], 3), mean=round(r['mean'], 4), source=r['source'],
           pts=[[round(float(a), 1), round(float(b), 1)] for a, b in r['pts'][::3]]) for r in ROUTES]
json.dump(dict(volcanoes=VJ, routes=RJ), open('volchaz.json', 'w'), ensure_ascii=False)
for v in sorted(VOL, key=lambda v: -v['T'])[:16]:
    print(f"{v['code']:5s} {v['name'][:18]:18s} {v['setting']:10s} {v['nation'][:14]:14s} VEI{v['vmax']} H {v['H']:4.0f} E {v['E']:5.1f} T {v['T']:6.0f} {v['level']:9s} pop30 {v['pop30']/1e3:8.0f}k {v['where']}")
for r in sorted(ROUTES, key=lambda r: -r['days'])[:10]:
    print(f"{r['a']} - {r['b']}  {r['km']:.0f} km  days {r['days']:.2f}  src {r['source']}")
print(f'done {time.time()-t0:.0f} s')
