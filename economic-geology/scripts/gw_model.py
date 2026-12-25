# Joint IGS-IOAA Map 2026-1 - Groundwater resources of Eurth, in the style of the WHYMAP map of the
# groundwater resources of the world (BGR and UNESCO, 2008; Richts and others, 2011).
# A synthesis of the aquifers of IGS SIM 2026-16 and the groundwater recharge of IOAA Plate 2c:
# 1. Three hydrogeological settings: major groundwater basins (the large porous aquifer systems of
#    SIM 2026-16), areas of complex hydrogeological structure (karst, fractured and smaller porous
#    aquifers), and areas of local and shallow aquifers (minor aquifers and strata without groundwater).
# 2. Each shaded by the mean groundwater recharge of Plate 2c in five classes (WHYMAP: < 2, 2-20,
#    20-100, 100-300, > 300 mm a year); saline groundwater from SIM 2026-16.
# 3. Renewable groundwater (recharge x area) of each basin and nation, and per person; the transboundary
#    aquifer systems (after the ISARM inventory of IGRAC and UNESCO, 2021).
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
LANDN = landm & ~ice
CLS = np.load('hydro_cls.npy'); SYS = np.load('hydro_sys.npy'); BR = np.load('hydro_brack.npy')
HJ = json.load(open('hydro.json'))
REC = cv2.resize(np.nan_to_num(np.load('clim/ioaa_recharge.npz')['rec'], nan=0).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR)
REC = np.where(LANDN, np.clip(REC, 0, None), 0)
# fifth review Y11 (the owner, 24 December 2026): Tavok's values are those of a published issue (tavok_lock.py)
import sys as _sys; _sys.path.insert(0, 'clim'); from tavok_lock import lock_array
REC = lock_array(REC, 'gw', 'recharge', 'clim/')                                         # the recharge a person follows from it
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
POP = json.load(open('population_2026.json'))['population']
import sys as _s; _s.path.insert(0, '.'); from nation_pop import pop as pop_of                                                    # review O4
# ---------- settings ----------
SET = np.zeros((H, W), np.int8)
SET[LANDN] = 3                                                                           # local and shallow aquifers
SET[LANDN & np.isin(CLS, (1, 2, 3, 4, 5))] = 2                                           # complex hydrogeological structure
SET[LANDN & (SYS > 0) & np.isin(CLS, (1, 2, 3))] = 1                                     # major groundwater basins
best = SET.copy(); bc = np.zeros((H, W), np.float32)
for v in (1, 2, 3):
    c = ndi.uniform_filter((SET == v).astype(np.float32), 7, mode=('nearest', 'wrap')); m = c > bc; best[m] = v; bc[m] = c[m]
SET = np.where(LANDN, best, 0).astype(np.int8); SET[LANDN & (SET == 0)] = 3
RB = [0, 2, 20, 100, 300, 1e9]
RCL = np.where(LANDN, np.digitize(REC, RB[1:-1]), -1).astype(np.int8)                       # 0 very low ... 4 very high
RCL = lock_array(RCL, 'gw', 'rclass', 'clim/')
SETN = ['Major groundwater basins', 'Areas of complex hydrogeological structure', 'Areas of local and shallow aquifers']
RCN = ['very low (< 2 mm/a)', 'low (2–20)', 'medium (20–100)', 'high (100–300)', 'very high (> 300 mm/a)']
VOLR = REC/1000*area*1e6/1e9                                                             # renewable groundwater, km3 a year per pixel
print('settings Mkm2', [round(float(area[SET == k].sum()/1e6), 1) for k in (1, 2, 3)], 'recharge km3/a', round(float(VOLR.sum())))
# ---------- basins ----------
BAS = []
for s in HJ['SYS']:
    m = (SYS == s['id']) & LANDN
    if m.sum() < 20: continue
    a = float(area[m].sum()); rv = float(VOLR[m].sum())
    nt = {}
    for k in np.unique(NAT[m]):
        if k > 0:
            sh = float(area[m & (NAT == k)].sum()/a)
            if sh > 0.03: nt[NATN[k - 1]] = sh
    BAS.append(dict(id=s['id'], name=s['name'], x=s['cx'], y=s['cy'], area=a, rec=float((REC*area)[m].sum()/a), renew=rv, vol=s['vol'],
                    nations=sorted(nt, key=lambda n: -nt[n]), shares=nt, brack=float(area[m & BR].sum()/a), trans=len(nt) >= 2))
BAS.sort(key=lambda b: -b['area'])
for i, b in enumerate(BAS, 1): b['n'] = i
TB = np.zeros((H, W), np.int16)
for b in BAS:
    if b['trans']: TB[(SYS == b['id']) & LANDN] = b['n']
print('basins', len(BAS), 'transboundary', sum(b['trans'] for b in BAS))
# ---------- nations ----------
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    rv = float(VOLR[m].sum()); pop = pop_of(nm)
    NT.append(dict(name=nm, area=float(area[m].sum()), renew=rv, pop=pop, percap=(rv*1e9/pop if pop else None),
                   basin=float(area[m & (SET == 1)].sum()/area[m].sum()), saline=float(area[m & BR].sum()/area[m].sum())))
PC = np.full((H, W), np.nan, np.float32)
for n in NT:
    if n['percap'] is not None: PC[(NAT == NATN.index(n['name']) + 1) & LANDN] = n['percap']
TOT = dict(renew=float(VOLR.sum()), land=float(area[LANDN].sum()), set_km2=[float(area[SET == k].sum()) for k in (1, 2, 3)],
           rec_km2=[float(area[RCL == k].sum()) for k in range(5)], saline=float(area[BR & LANDN].sum()), stored=HJ['ST']['vol'])
np.savez_compressed('gw.npz', setting=SET, rclass=RCL, recharge=np.round(REC).astype(np.int16), percap=PC, trans=TB, saline=BR & LANDN)
json.dump(dict(settings=SETN, rclasses=RCN, basins=BAS, nations=NT, total=TOT), open('gw.json', 'w'), ensure_ascii=False)
for b in BAS[:12]: print(b['n'], b['name'], round(b['area']/1e6, 2), round(b['rec']), round(b['renew']), b['nations'][:3])
for n in sorted(NT, key=lambda n: -n['renew'])[:10]: print(n['name'], round(n['renew']), n['percap'] and round(n['percap']))
print(f'done {time.time()-t0:.0f} s')
