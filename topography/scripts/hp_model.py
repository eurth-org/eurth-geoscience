# SIM 2026-32 - Hydropower potential of Eurth, modelled on the World Atlas & Industry Guide of Hydropower & Dams,
# the IHA Hydropower Status Reports, the hydropower resource assessments of the USGS and of Oak Ridge National
# Laboratory (Kao and others, 2014) and the gross potential of Hoes and others (2017).
# 1. Gross theoretical potential: the power of all river water falling to the sea, P = rho g Q dh, cell by cell
#    along the drainage of SIM 2026-27 (discharge of the runoff of IOAA Plate 2c), on the land elevation of the
#    IGS base map; rivers of 1 m3/s or more; ice sheets left out.
# 2. Technical potential: 40 % of the gross on rivers of 2 m3/s or more outside protected areas (IOAA Plate 6)
#    and ice, the Earth's ratio (about 15 800 of 39 000 TWh a year, Hydropower & Dams, 2015).
# 3. Dam sites: reaches of rivers of 50 m3/s or more ranked by the power of their fall over about 80 km
#    (8 cells downstream), at least 250 km apart; output at 88 % efficiency, installed capacity from the capacity
#    factor of the river's regime (SIM 2026-27).
# 4. Pumped storage: relief of 300 m or more within about 30 km, outside ice and protected areas.
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
src = open('basins_model.py').read().split("# ---------- basins ----------")[0]
exec(src)                                                                            # drainage of SIM 2026-27 (t0, E, F, REC, QA, SINK, ...)
BZ = np.load('basins.npz'); BASIN = BZ['basin']; REG = BZ['regime']
BJ = json.load(open('basins.json')); RIV = BJ['rivers']
REGN = BJ['total']['regimes']
CF_REG = np.array([0.45, 0.45, 0.50, 0.55, 0.50, 0.38, 0.25], np.float32)           # typical capacity factors by regime
Ef = E.ravel(); q = QA.ravel(); ok = (REC >= 0) & ~SINK.ravel()
DH = np.zeros_like(Ef); DH[ok] = np.maximum(Ef[ok] - Ef[REC[ok]], 0)
PROT = np.load('clim/ioaa_biome.npz')['prot'][::2, ::2]
RIVM = (q >= 1) & ~ice.ravel() & ok
PG = np.where(RIVM, 9.81*q*DH, 0).reshape(H, W)                                     # kW, gross theoretical
# fifth review Y11 (the owner, 24 December 2026): Tavok's values are those of a published issue (tavok_lock.py)
PG = lock_array(PG, 'hydropower', 'pg', 'clim/', inside=_own)                       # lock_array, _own: basins_model.py, above
TECHM = RIVM & (q >= 2) & ~PROT.ravel()
PT = np.where(TECHM, 0.40*PG.ravel(), 0).reshape(H, W)                                     # kW, technical
TWH = lambda kw: kw*8.766/1e6
print('gross TWh', round(TWH(PG.sum())), 'technical TWh', round(TWH(PT.sum())))
# density of the gross potential, kW per km2 of land (smoothed over about 150 km)
LANDN = landm & ~ice
num = cv2.GaussianBlur(PG.astype(np.float32), (0, 0), 6); den = cv2.GaussianBlur((area*LANDN).astype(np.float32), (0, 0), 6)
DENS = np.where(LANDN, num/np.maximum(den, 1e-3), 0)
DENS = lock_array(DENS*10, 'hydropower', 'dens', 'clim/')/10                       # kept in tenths
# ---------- dam sites ----------
N8 = 8
idx = np.arange(H*W); dn = idx.copy()
for _ in range(N8):
    nx = np.where(REC[dn] >= 0, REC[dn], dn); dn = nx
HEAD = np.maximum(Ef - Ef[dn], 0)
P8 = np.where((q >= 50) & ok & ~ice.ravel() & ~PROT.ravel(), 9.81*q*HEAD, 0)        # kW over the reach
order = np.argsort(-P8); taken = np.zeros((H, W), bool); SITES = []
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
paths = [(r['name'], np.array(r['path'])) for r in RIV]
def wd(a, b): d = abs(a - b); return min(d, W - d)
def rivername(x, y, b):
    best = None
    for nm, pth in paths:
        d = np.hypot(((pth[:, 0] - x + W/2) % W - W/2), pth[:, 1] - y).min()
        if d <= 3 and (best is None or d < best[1]): best = (nm, d)
    if best: return best[0], True
    if b > 0: return 'Trib. of ' + RIV[b - 1]['name'], False
    LL = [g for g in GN if g['kind'] == 'land']
    g = min(LL, key=lambda g: wd(g['x'], x)**2 + (g['y'] - y)**2)
    if wd(g['x'], x)**2 + (g['y'] - y)**2 < 220**2: return 'Unnamed, ' + g['name'], False
    return 'Unnamed river', False
for i in order:
    if P8[i] <= 0 or len(SITES) >= 60: break
    y, x = divmod(int(i), W)
    if taken[y, x]: continue
    yy, xx = np.ogrid[max(y-25, 0):min(y+26, H), 0:W]
    dx = np.minimum(np.abs(xx - x), W - np.abs(xx - x))*CL[y, 0]
    taken[max(y-25, 0):min(y+26, H)] |= (dx**2 + (yy - y)**2) <= 25**2
    nm, main = rivername(x, y, int(BASIN[y, x]))
    nb = NAT[max(y-2, 0):y+3, max(x-2, 0):x+3].ravel(); nb = nb[nb > 0]
    nat = NATN[int(np.bincount(nb).argmax()) - 1] if len(nb) else 'unclaimed'
    reg = int(REG[y, x]) - 1 if REG[y, x] > 0 else 3                    # regimes 1-7 of SIM 2026-27
    _b = int(BASIN[y, x])                                               # review O6: a reach takes its river's regime (SIM 2026-27),
    if _b > 0 and RIV[_b - 1].get('regime') in REGN: reg = REGN.index(RIV[_b - 1]['regime'])   # not its own cell's
    mean_mw = 0.88*P8[i]/1000; cf = float(CF_REG[min(max(reg, 0), 6)])
    SITES.append(dict(x=x, y=y, river=nm, main=main, nation=nat, head=float(HEAD[i]), q=float(q[i]), mean_mw=float(mean_mw),
                      cap_gw=float(mean_mw/cf/1000), twh=float(mean_mw*8.766/1000), regime=REGN[min(max(reg, 0), 6)], cf=cf))
print('sites', len(SITES), [(s['river'], s['nation'], round(s['cap_gw'], 1), round(s['head']), round(s['q'])) for s in SITES[:15]])
# ---------- pumped storage ----------
Es = E.astype(np.float32)
REL = ndi.maximum_filter(Es, size=3, mode='wrap') - ndi.minimum_filter(Es, size=3, mode='wrap')
PS = np.where(LANDN & ~PROT, np.digitize(REL, [300, 600, 1000]), 0).astype(np.int8)    # 0 none, 1 300-600, 2 600-1000, 3 1000+
PS = lock_array(PS, 'hydropower', 'ps', 'clim/')
print('pumped storage Mkm2', [round(float(area[PS == k].sum()/1e6), 2) for k in (1, 2, 3)])
# ---------- basins ----------
BT = []
for r in RIV:
    m = BASIN == r['n']
    BT.append(dict(n=r['n'], name=r['name'], provisional=r.get('provisional', False), gross=float(TWH(PG[m].sum())), tech=float(TWH(PT[m].sum())),
                   area=float(r['area']), q=float(r['q']), nations=r['nations']))
BTW = np.zeros((H, W), np.float32)
for b in BT: BTW[BASIN == b['n']] = b['tech']
# ---------- nations ----------
LCJ = json.load(open('landcover.json')); POP = {d['name']: d['pop'] for d in LCJ['nations']}
WS = json.load(open('clim/ioaa_windpower.json'))['stats']['by_nation']
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    g, t = float(TWH(PG[m].sum())), float(TWH(PT[m].sum()))
    bs = np.bincount(BASIN[m & (BASIN > 0)].ravel(), weights=PT[m & (BASIN > 0)].ravel(), minlength=len(RIV) + 1)
    top = RIV[int(bs[1:].argmax())]['name'] if bs[1:].max() > 0 else None
    pop = POP.get(nm)
    NT.append(dict(name=nm, gross=g, tech=t, kwh_cap=t*1e9/pop if pop else None, river=top,
                   wind=WS.get(nm, {}).get('wind_twh'), solar=WS.get(nm, {}).get('solar_twh')))
NT.sort(key=lambda d: -d['tech'])
land_km2 = float(area[LANDN].sum())
DB = [2, 5, 10, 25, 50, 100, 200]
TOT = dict(gross_twh=float(TWH(PG.sum())), tech_twh=float(TWH(PT.sum())), gross_gw=float(PG.sum()/1e6), tech_gw=float(PT.sum()/1e6),
           mean_density=float(PG.sum()/land_km2), dens_bounds=DB, dens_km2=[float(area[LANDN & (np.digitize(DENS, DB) == k)].sum()) for k in range(len(DB) + 1)],
           ps_km2=[float(area[PS == k].sum()) for k in (1, 2, 3)], sites_gw=float(sum(s['cap_gw'] for s in SITES)), sites_twh=float(sum(s['twh'] for s in SITES)),
           wind_twh=float(json.load(open('clim/ioaa_windpower.json'))['stats']['twh']), solar_twh=float(json.load(open('clim/ioaa_windpower.json'))['stats']['solar_twh']),
           runoff_km3=float(BJ['total']['km3']), regimes=REGN, cf_reg=CF_REG.tolist())
np.savez_compressed('hydropower.npz', pg=np.round(PG).astype(np.int32), dens=np.round(DENS*10).astype(np.int32), ps=PS, btech=BTW.astype(np.float32))
json.dump(dict(sites=SITES, basins=BT, nations=NT, total=TOT), open('hydropower.json', 'w'), ensure_ascii=False)
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in TOT.items() if not isinstance(v, list)})
print('density classes Mkm2', [round(v/1e6, 1) for v in TOT['dens_km2']])
for n in NT[:14]: print(n['name'], round(n['gross']), round(n['tech']), n['kwh_cap'] and round(n['kwh_cap']), n['river'])
for b in sorted(BT, key=lambda b: -b['tech'])[:10]: print('basin', b['name'], round(b['tech']))
print(f'{time.time()-t0:.0f} s')
