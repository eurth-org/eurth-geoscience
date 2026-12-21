# SIM 2026-22 - Permafrost and glacial geology of Eurth.
# 1. Permafrost after the Circum-Arctic Map of the International Permafrost Association (Brown and
#    others, 1997): continuous, discontinuous, sporadic and isolated permafrost from the mean annual
#    ground temperature of IOAA Plate 8b (air temperature plus the insulation of the snow), relict
#    subsea permafrost on the shelves that were land and frozen at the glacial maximum (Plate 11),
#    ground-ice content (high, medium, low) from the surficial materials of SIM 2026-21, and the
#    active-layer thickness from the thawing degree-days (Stefan's equation).
# 2. Glacial geology of the last glaciation (IOAA Plate 11): ice limit, end and recessional moraines,
#    drumlin fields aligned with the flow of the ice, eskers, glacial lakes; present glaciers.
import numpy as np, json, time
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
rng = np.random.default_rng(2222)
KM = 10.0075; LANDN = landm & ~ice; LAND = landm | ice
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
up2 = lambda A, o=1: ndi.zoom(np.concatenate([A[:, -2:], A, A[:, :2]], 1), 2, order=o)[:H, 4:4 + W]
IC = np.load('clim/ioaa_ice.npz'); PF0 = IC['pf'].astype(np.uint8); GLC = IC['glc']
TT = np.load('clim/ioaa_t.npz'); TANN = TT['ann'].astype(np.float32); TMON = TT['mon'].astype(np.float32)
SN = np.load('clim/ioaa_snow.npz'); MAXD = SN['maxd'].astype(np.float32)
LG = np.load('clim/ioaa_lgm.npz'); LGJ = json.load(open('clim/ioaa_lgm.json'))['stats']
LICE = up2(LG['ice'].astype(np.uint8), 0) > 0; LSHEET = up2(LG['sheet'].astype(np.int16), 0); LTHK = np.nan_to_num(up2(np.nan_to_num(LG['thk']).astype(np.float32)))
LLAKE = up2(LG['lake'].astype(np.uint8), 0) > 0; LLAND = up2(LG['lgm_land'].astype(np.uint8), 0) > 0; LPF = up2(LG['pf'].astype(np.uint8), 0)
SF = np.load('surficial.npz'); SU = SF['units']
E = np.load('clim/ioaa_elev.npy').astype(np.float32); LV = np.load('clim/lv_new.npy').reshape(H, 2, W, 2).max(axis=(1, 3))
GU = np.load('geounits.npy'); NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
# ---------- 1. permafrost ----------
MAGT = np.nan_to_num(TANN, nan=0.0) + np.clip(np.nan_to_num(MAXD)/30, 0, 3)
PF = PF0.copy()                                                        # 1 continuous, 2 discontinuous, 3 sporadic (Plate 8b)
PF[LANDN & (PF == 0) & (MAGT < 0.5) & ~GLC] = 4                        # isolated patches
PF[~LANDN | GLC] = 0
shelf = ~LAND & LLAND & (LPF > 0)                                      # relict subsea permafrost
SUBSEA = shelf & (ndi.distance_transform_edt(~LAND)*KM < 400)
# ground ice content: fine sediments of cold lowlands hold most ice
fine = np.isin(SU, (1, 3, 4, 6, 7, 8))                                 # alluvium, lake, coastal, loess, till, outwash
GI = np.zeros((H, W), np.uint8)
GI[PF > 0] = 1
GI[(PF > 0) & fine & (PF <= 2)] = 2
GI[(PF > 0) & np.isin(SU, (3, 4, 6, 1)) & (PF == 1) & (LV <= 2)] = 3     # yedoma-like ice-rich silts
# active layer: Stefan's equation on the thawing degree-days
tdd = up2((np.clip(TMON, 0, None)*30.4).sum(0)); ALT = np.where(PF > 0, np.clip(0.045*np.sqrt(tdd)*np.where(fine, 0.8, 1.3), 0.2, 4.0), 0).astype(np.float32)
NAMES_PF = ['Continuous (90 to 100%)', 'Discontinuous (50 to 90%)', 'Sporadic (10 to 50%)', 'Isolated patches (0 to 10%)']
pfa = [float(area[PF == k].sum()) for k in (1, 2, 3, 4)]
print('permafrost Mkm2', [round(a/1e6, 2) for a in pfa], 'subsea', round(float(area[SUBSEA].sum()/1e6), 2), 'glaciers', round(float(area[GLC & LANDN].sum()/1e6), 2), f'{time.time()-t0:.0f} s')
# ---------- 2. glacial geology ----------
LIMIT = LICE & ~ndi.binary_erosion(LICE, iterations=1) & LANDN           # ice limit on present land
outer = ndi.binary_dilation(LICE, iterations=2) & ~LICE & LANDN
dist_in = ndi.distance_transform_edt(LICE)*KM
REC = LICE & LANDN & ((np.abs(dist_in - 150) < 6) | (np.abs(dist_in - 400) < 6)) & (LV <= 3)   # recessional moraines
# ice flow: down the ice-surface gradient (bed from the present relief, thickness from Plate 11)
surf_ = ndi.gaussian_filter(np.where(LICE, np.maximum(E, 0) + LTHK, 0), 3)
gy, gx = np.gradient(surf_); fx, fy = -gx/np.maximum(CL, 0.1), -gy; sp = np.hypot(fx, fy) + 1e-9
DRUM = []                                                                # drumlins: (x, y, angle)
cand = LICE & LANDN & (LV <= 2) & np.isin(SU, (7, 8)) & (dist_in > 60) & (dist_in < 900) & (sp > np.percentile(sp[LICE], 40))
ys, xs = np.nonzero(cand[::7, ::7]); ys, xs = ys*7 + 3, xs*7 + 3
for y, x in zip(ys, xs):
    if rng.random() < 0.55: DRUM.append((float(x) + rng.normal(0, 1.5), float(y) + rng.normal(0, 1.5), float(np.degrees(np.arctan2(fy[y, x], fx[y, x])))))
ESK = []                                                                 # eskers: lines along the flow towards the margin
seeds = np.argwhere(LICE[::25, ::25] & LANDN[::25, ::25] & (LV[::25, ::25] <= 2))*25
for y0, x0 in seeds:
    if rng.random() > 0.45: continue
    x, y = float(x0), float(y0); pts = []
    for _ in range(40):
        iy, ix = int(np.clip(y, 0, H - 1)), int(x) % W
        if not (LICE[iy, ix] and LANDN[iy, ix]): break
        pts.append((x, y)); a = np.arctan2(fy[iy, ix], fx[iy, ix]) + rng.normal(0, 0.35)
        x += 2.2*np.cos(a); y += 2.2*np.sin(a)
    if len(pts) >= 6: ESK.append(pts)
LAKES = [d for d in LGJ['lakes']]
GLAKE = LLAKE & ~LICE                                                    # glacial and pluvial lakes of the glacial maximum
print('drumlins', len(DRUM), 'eskers', len(ESK), 'lakes', len(LAKES), f'{time.time()-t0:.0f} s')
# ---------- tables ----------
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NAT == i) & LANDN
    if m.sum() < 30: continue
    a = area[m]; tot = a.sum()
    sh = [float((a*(PF[m] == k)).sum()/tot) for k in (1, 2, 3, 4)]
    if sum(sh) > 0.02: NT.append(dict(name=nm, cont=sh[0], disc=sh[1], spor=sh[2], iso=sh[3], glac=float((a*GLC[m]).sum()/tot), lgm=float((a*LICE[m]).sum()/tot)))
np.savez_compressed('glacial.npz', permafrost=PF, subsea=SUBSEA, ground_ice=GI, active_layer=ALT, glaciers=GLC & LANDN, lgm_ice=LICE, lgm_thk=LTHK.astype(np.float32),
                    lgm_sheet=LSHEET.astype(np.int16), limit=LIMIT, recessional=REC, lakes=GLAKE, magt=MAGT.astype(np.float32))
json.dump(dict(pf_names=NAMES_PF, pf_km2=pfa, subsea_km2=float(area[SUBSEA].sum()), glaciers_km2=float(area[GLC & LANDN].sum()),
               sheets=LGJ['sheets'], lakes=LAKES, drumlins=DRUM, eskers=ESK, nations=NT), open('glacial.json', 'w'), ensure_ascii=False)
for n in sorted(NT, key=lambda n: -(n['cont'] + n['disc'] + n['spor'] + n['iso']))[:12]: print(n)
print(f'done {time.time()-t0:.0f} s')
