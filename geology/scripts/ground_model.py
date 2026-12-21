# SIM 2026-19 - Landslides, subsidence and liquefaction of Eurth, after the USGS Landslide
# Hazards Program and the global models of NASA (LHASA) and the USGS Ground Failure product.
# 1. Landslide susceptibility (Stanley and Kirschbaum, 2017): slope, lithology (SIM 2026-8),
#    distance to active faults (SIM 2026-17b), rainfall (IOAA Plate 2a); five classes.
# 2. Earthquake-induced landslides (Nowicki Jessee and others, 2018): probability of
#    landsliding under the shaking of SIM 2026-17a (PGA 2% in 50 years, at the surface).
# 3. Subsidence in mm a year: groundwater pumping under towns on compressible aquifers
#    (SIM 2026-16), oil and gas withdrawal (SIM 2026-14a), compaction of deltas.
# 4. Liquefaction (Zhu and others, 2017): probability under the same shaking, from Vs30
#    (SIM 2026-17b), distance to water, rainfall and water-table depth.
import numpy as np, json, time, unicodedata
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
KM = 10.0075; LANDN = landm & ~ice
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
up2 = lambda A: ndi.zoom(np.concatenate([A[:, -2:], A, A[:, :2]], 1), 2, order=1)[:H, 4:4 + W]
E = np.load('clim/ioaa_elev.npy').astype(np.float32)
GU = np.load('geounits.npy'); HC = np.load('hydro_cls.npy'); SED = np.load('sediment.npy')
PR = np.nan_to_num(up2(np.load('clim/ioaa_prec.npz')['ann'].astype(np.float32)), nan=800.0)          # mm a year
AI = np.nan_to_num(up2(np.load('clim/ioaa_prec.npz')['ai'].astype(np.float32)), nan=1.0)           # aridity index P/PET
LV = np.load('clim/lv_new.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
SITE = np.load('site.npz'); VS = SITE['vs30']; PGA = SITE['surf']           # g, 2% in 50 years, at the surface
POP = np.load('volchaz.npz')['pop']                                         # people per map pixel
FJ = json.load(open('faults.json')); CITY = json.load(open('cities_2026.json'))['cities']
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
OIL = json.load(open('oilgas.json'))['FIELDS']
area = (KM*KM*CL)*np.ones((1, W), np.float32)
# ---------- typical hillslope from the local relief ----------
mx = ndi.maximum_filter(E, size=(3, 3), mode=('nearest', 'wrap')); mn = ndi.minimum_filter(E, size=(3, 3), mode=('nearest', 'wrap'))
REL = mx - mn
SLOPE = 32*(1 - np.exp(-REL/1300.0))                                        # degrees, a 30 km window
SLOPE[~LANDN] = 0
# ---------- 1. landslide susceptibility ----------
LITH = {7: 0.55, 8: 0.25, 9: 0.9, 10: 1.0, 11: 0.8, 12: 0.7, 13: 0.85, 14: 0.6, 15: 0.5, 16: 1.0, 17: 0.8, 18: 0.7, 19: 0.5, 20: 0.45}
lith = np.zeros((H, W), np.float32)
for u, v in LITH.items(): lith[GU == u] = v
fault = np.zeros((H, W), bool)
for f in FJ['faults']:
    p = np.array(f['pts']); xs = (p[:, 0].astype(int)) % W; ys = np.clip(p[:, 1].astype(int), 0, H - 1); fault[ys, xs] = True
dfault = ndi.distance_transform_edt(~fault)*KM
ffac = 1 + 0.35*np.exp(-dfault/25)
rain = np.clip(PR/1500.0, 0.15, 1.6)**0.6
sfac = 1/(1 + np.exp(-(SLOPE - 12)/3.5))
SUS = sfac*lith*rain*ffac; SUS[~LANDN] = 0
SB = [0, 0.05, 0.15, 0.3, 0.5, 9]                                            # very low ... very high
SCL = np.digitize(SUS, SB[1:-1])
# ---------- 2. earthquake-induced landslides ----------
pgv = np.maximum(PGA, 1e-3)*95.0                                            # cm/s, a rough PGA-PGV scaling
cti = np.clip(6 + 4*(PR/2000) - SLOPE/8, 2, 14)                             # wetness index
LITC = np.where(np.isin(GU, (7, 8, 9, 10)), -0.2, np.where(np.isin(GU, (16, 11, 12, 13)), 0.3, np.where(np.isin(GU, (19, 20, 15)), -0.6, 0.0)))
X = -7.5 + 1.65*np.log(pgv) + 0.08*SLOPE + LITC + 0.03*cti
P_ = 1/(1 + np.exp(-X))
EQL = np.where(LANDN & (PGA > 0), np.exp(-7.592 + 5.237*P_ - 3.042*P_**2 + 4.035*P_**3), 0).astype(np.float32)   # areal coverage (share of the ground), Nowicki Jessee and others (2018)
EQL[SLOPE < 2] = 0
# ---------- 3. subsidence ----------
dens = POP/area                                                              # people per km^2
compress = np.where(np.isin(HC, (1, 2, 3)), np.where(HC == 1, 1.0, np.where(HC == 2, 0.7, 0.45)), 0.05)
soft = np.where(np.isin(GU, (7,)), 1.4, np.where(np.isin(GU, (10, 8)), 1.0, 0.5))
dry = np.clip(1.3 - 0.8*np.clip(AI, 0, 1.2), 0.3, 1.3)
GW = 1.2*np.clip(dens/50, 0, None)**0.6*compress*soft*dry
GW = np.where(dens > 80, GW, GW*np.clip(dens/80, 0, 1)**2)
GW = np.minimum(GW, 220.0); GW[~LANDN] = 0
OG = np.zeros((H, W), np.float32)
for f in OIL:
    if f['off'] and f['deep']: continue
    r = 3 + 5*f['cls']; rate = 4 + 6*f['cls'] + (8 if f['fluid'] in ('gas', 'both') and f['cls'] >= 2 else 0)
    y0, x0 = int(np.clip(f['y'], 0, H - 1)), int(f['x']) % W; rp = int(r/KM) + 2
    ys = np.arange(max(y0 - rp, 0), min(y0 + rp + 1, H)); xs = np.arange(x0 - rp, x0 + rp + 1) % W
    YY, XX = np.meshgrid(ys, xs, indexing='ij'); d = np.hypot(((XX - x0 + W/2) % W - W/2)*KM*CL[YY, 0], (YY - y0)*KM)
    OG[YY, XX] = np.maximum(OG[YY, XX], rate*np.exp(-(d/r)**2))
OG[~LANDN] = 0
coast = ndi.distance_transform_edt(LANDN | ice)*KM
DELTA = np.where(LANDN & (LV == 1) & (GU == 7) & (SED > 1.5), np.clip(2 + 1.5*SED, 2, 12)*np.exp(-coast/60), 0).astype(np.float32)
SUB = (GW + OG + DELTA).astype(np.float32)
CAUSE = np.argmax(np.stack([GW, OG, DELTA]), 0)
# ---------- 4. liquefaction ----------
riv = np.load('geo_rivers8.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
water = riv | ~(LANDN | ice) | (GU == 22)
dw = ndi.distance_transform_edt(~water)*KM
wtd = np.clip(40*(1 - np.clip(AI, 0, 1)) + 2 + 0.02*np.maximum(E, 0) - 4*(LV == 1), 1, 120)
Xl = 8.801 + 0.334*np.log(pgv) - 1.918*np.log(np.maximum(VS, 100)) + 0.0005408*np.clip(PR, 0, 3000) - 0.2054*np.minimum(dw, 50) - 0.0333*wtd
Pl = 1/(1 + np.exp(-Xl))
LIQ = np.where(LANDN & (VS > 0) & (PGA > 0.02), 0.4915/(1 + 42.40*np.exp(-9.165*Pl))**2, 0).astype(np.float32)   # areal coverage, Zhu and others (2017)
for k, A in (('landslide susceptibility', SUS), ('EQ landslide p', EQL), ('subsidence mm/a', SUB), ('liquefaction p', LIQ)):
    a = A[LANDN]; print(k, 'p50 %.4f p90 %.4f p99 %.4f max %.3f' % tuple(np.percentile(a, [50, 90, 99]).tolist() + [a.max()]))
print('susceptibility classes (land share)', [round(float(area[LANDN & (SCL == c)].sum()/area[LANDN].sum()), 3) for c in range(5)])
# ---------- tables ----------
CT = []
for c in CITY:
    iy, ix = int(np.clip(c['y'], 0, H - 1)), int(c['x']) % W
    win = (slice(max(iy - 1, 0), iy + 2), slice(max(ix - 1, 0), ix + 2))
    s = float(SUB[win].max()); k = np.unravel_index(np.argmax(SUB[win]), SUB[win].shape)
    cause = ['groundwater pumping', 'oil and gas withdrawal', 'delta compaction'][int(CAUSE[win][k])]
    CT.append(dict(city=c['name'], nation=c['nation'], sub=s, cause=cause, liq=float(LIQ[win].max()), sus=int(SCL[win].max())))
def norm(x): return unicodedata.normalize('NFD', x).encode('ascii', 'ignore').decode().lower().replace('-', ' ').strip()
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    a = area[m]
    NT.append(dict(name=nm, ls=float((a*(SCL[m] >= 3)).sum()/a.sum()), eql=float((a*(EQL[m] >= 0.01)).sum()/a.sum()),
                   liq=float((a*(LIQ[m] >= 0.01)).sum()/a.sum()), sub=float((a*(SUB[m] >= 10)).sum()/a.sum())))
np.savez_compressed('ground.npz', susceptibility=SUS.astype(np.float32), sus_class=SCL.astype(np.uint8), eq_landslide=EQL, subsidence=SUB,
                    cause=CAUSE.astype(np.uint8), liquefaction=LIQ, slope=SLOPE.astype(np.float32))
json.dump(dict(cities=CT, nations=NT), open('ground.json', 'w'), ensure_ascii=False)
for c in sorted(CT, key=lambda c: -c['sub'])[:14]: print(f"{c['city']:22s} {c['nation']:16s} {c['sub']:6.1f} {c['cause']:24s} liq {c['liq']:.2f}")
for n in sorted(NT, key=lambda n: -(n['ls'] + n['eql'] + n['liq']))[:10]: print(n)
print(f'done {time.time()-t0:.0f} s')
