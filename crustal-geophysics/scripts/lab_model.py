# SIM 2026-24 - Lithospheric thickness of Eurth: depth of the lithosphere-asthenosphere boundary (LAB).
# 1. Oceans: the plate-cooling model (Parsons and Sclater, 1977; Stein and Stein, 1992) on the age of
#    the ocean floor of SIM 2026-5: the thermal lithosphere thickens as 11 km x sqrt(age in Ma) and
#    grows to about 76 km at 80 Ma and 88 km at 160 Ma (review N6).
# 2. Continents: the thickness of each geologic province of SIM 2026-9 (deep cratonic keels under the
#    shields and platforms, thinner lithosphere under the young orogens and the rifts), combined with
#    the conductive thickness from the surface heat flow of SIM 2026-4 (z = k (T_LAB - T0) / q, after
#    Artemieva and Mooney, 2001), thinned over the mantle plumes and the large igneous provinces.
# 3. Derived: thickness of the lithospheric mantle (LAB - Moho, SIM 2026-10), effective elastic
#    thickness Te (the depth of the 450 C isotherm under the oceans, after Watts, 2001; a share of the
#    lithosphere under the continents, after Audet and Burgmann, 2011) and mantle temperature at 100 km.
import numpy as np, json, time, cv2
from scipy import ndimage as ndi
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
rng = np.random.default_rng(2424)
KM = 10.0075
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
P = np.load('provinces.npy'); PDEF = json.load(open('provinces_def.json')); PI = {p[0]: i + 1 for i, p in enumerate(PDEF)}
PROV = json.load(open('provinces_named.json'))
MOHO = np.load('moho.npy').astype(np.float32)
rs = lambda A: cv2.resize(np.nan_to_num(A, nan=np.nanmedian(A)).astype(np.float32), (W, H), interpolation=cv2.INTER_LINEAR)
HF = rs(np.load('heatflow.npy')); AGE = rs(np.load('oceanage.npy'))
D = json.load(open('volc.json')); HOT = D['HOT']; LIPS = D['LIP']
code = lambda c: P == PI[c]
OCEAN = np.isin(P, [PI[c] for c in ('RC', 'YB', 'MB', 'OB')]); MARGIN = code('CM')
CONT = ~(OCEAN | MARGIN)
def fbm(scales, amps, seed):
    r = np.random.default_rng(seed); out = np.zeros((H, W), np.float32)
    for s, a in zip(scales, amps):
        n = r.standard_normal((H//s + 3, W//s + 3)).astype(np.float32)
        out += a*cv2.resize(n, (W + 3*s, H + 3*s), interpolation=cv2.INTER_CUBIC)[s:s + H, s:s + W]
    return out
# ---------- 1. oceanic lithosphere ----------
Loc = 100*np.tanh(11.0*np.sqrt(np.clip(AGE, 0.2, 200))/100)
# ---------- 2. continental lithosphere ----------
BASE = {'SH': 265, 'PL': 205, 'PO': 135, 'MO': 115, 'CO': 95, 'RF': 70, 'LP': 120, 'BA': 160, 'IC': 175, 'LK': 140}
Lp = np.zeros((H, W), np.float32)
for c, v in BASE.items(): Lp[code(c)] = v
Lp[~CONT] = 0
# fill the ocean side with the nearest land value so the smoothing does not drag coasts to zero
_, (iy, ix) = ndi.distance_transform_edt(~CONT, return_indices=True); Lp = Lp[iy, ix]
Lp = ndi.gaussian_filter(Lp, 9.0, mode=('nearest', 'wrap'))
Lq = np.clip(9200.0/np.clip(HF, 35, 250), 45, 280)                                # conductive thickness from heat flow
Lc = 0.62*Lp + 0.38*ndi.gaussian_filter(Lq, 4.0, mode=('nearest', 'wrap')) + 9*fbm([60, 20], [1.0, 0.4], 24)
# ---------- plumes and large igneous provinces ----------
hm = np.zeros((H, W), np.uint8)
for h_ in HOT: cv2.circle(hm, (int(h_['x']) % W, int(np.clip(h_['y'], 0, H - 1))), 2, 1, -1)
dH = ndi.distance_transform_edt(hm == 0)*KM; plume = np.clip(1 - dH/450, 0, 1)**1.4
LIPm = np.zeros((H, W), np.uint8)
for l in (LIPS if isinstance(LIPS, list) else [LIPS]):
    if 'poly' in l: cv2.fillPoly(LIPm, [np.round(np.array(l['poly'])).astype(np.int32).reshape(-1, 1, 2)], 1)
Lc = Lc*(1 - 0.35*plume) - 15*ndi.gaussian_filter(LIPm.astype(np.float32), 4)
Loc = Loc*(1 - 0.30*plume)
# ---------- continental margins: thinning to the ocean over ~300 km ----------
dl = ndi.distance_transform_edt(~CONT)*KM
wm = np.clip(1 - dl/300, 0, 1)
Lmar = wm*np.minimum(Lc, 140) + (1 - wm)*Loc
LAB = np.where(CONT, Lc, np.where(MARGIN, Lmar, Loc))
LAB = ndi.gaussian_filter(LAB, 1.5, mode=('nearest', 'wrap'))
LAB = np.clip(LAB, 8, 300); LAB = np.maximum(LAB, MOHO + 6)
# ---------- 3. derived ----------
MANT = np.clip(LAB - MOHO, 0, None)
Te_oc = np.clip(2.7*np.sqrt(np.clip(AGE, 0.2, 200)), 2, 45)
Te_ct = np.clip(0.33*LAB - 10, 10, 110)
TE = np.where(CONT, Te_ct, np.where(MARGIN, wm*Te_ct + (1 - wm)*Te_oc, Te_oc)); TE = ndi.gaussian_filter(TE, 2.0, mode=('nearest', 'wrap'))
T100 = np.where(LAB > 100, 15 + (1330 - 15)*100/LAB, 1330 + 0.45*(100 - LAB))            # conductive above the LAB, adiabat below
# ---------- statistics ----------
wa = area
def wmean(m): return float((LAB*wa)[m].sum()/wa[m].sum())
NAMES = {'SH': 'Shields', 'PL': 'Platforms', 'BA': 'Intracratonic and foreland basins', 'PO': 'Paleozoic orogens', 'MO': 'Mesozoic orogens',
         'CO': 'Cenozoic orogens and active margins', 'RF': 'Continental rifts', 'LP': 'Large igneous provinces', 'IC': 'Ice-covered continent',
         'CM': 'Continental margins', 'RC': 'Ridge crests (< 10 Ma)', 'YB': 'Young ocean basins (10–40 Ma)', 'MB': 'Mature ocean basins (40–100 Ma)', 'OB': 'Old ocean basins (> 100 Ma)'}
BY = []
for c, nm in NAMES.items():
    m = code(c)
    if m.sum() < 50: continue
    v = LAB[m]
    BY.append(dict(code=c, name=nm, mean=wmean(m), p10=float(np.percentile(v, 10)), p90=float(np.percentile(v, 90)),
                   mant=float((MANT*wa)[m].sum()/wa[m].sum()), te=float((TE*wa)[m].sum()/wa[m].sum()), share=float(wa[m].sum()/wa.sum())))
ROOTS = []; mm = np.where(CONT, LAB, 0).copy(); yy, xx = np.ogrid[:H, :W]
cand = [q for q in PROV if q['code'] in ('SH', 'PL', 'BA')] or PROV
while len(ROOTS) < 10:
    y_, x_ = np.unravel_index(np.argmax(mm), mm.shape)
    if mm[y_, x_] < 190: break
    best = min(cand, key=lambda q: min(abs(q['x'] - x_), W - abs(q['x'] - x_))**2 + (q['y'] - y_)**2)
    if any(r['near'] == best['name'] for r in ROOTS):
        mm[(yy - y_)**2 + np.minimum(abs(xx - x_), W - abs(xx - x_))**2 < 60**2] = 0; continue
    ROOTS.append(dict(x=int(x_), y=int(y_), lab=float(LAB[y_, x_]), moho=float(MOHO[y_, x_]), hf=float(HF[y_, x_]), te=float(TE[y_, x_]),
                      lat=float(90 - (y_ + 0.5)/H*180), lon=float((x_ + 0.5)/W*360 - 180), near=best['name']))
    mm[(yy - y_)**2 + np.minimum(abs(xx - x_), W - abs(xx - x_))**2 < 110**2] = 0
THIN = []; mm = np.where(CONT, -LAB, -1e9).copy()
while len(THIN) < 5:
    y_, x_ = np.unravel_index(np.argmax(mm), mm.shape)
    best = min(PROV, key=lambda q: min(abs(q['x'] - x_), W - abs(q['x'] - x_))**2 + (q['y'] - y_)**2)
    THIN.append(dict(x=int(x_), y=int(y_), lab=float(LAB[y_, x_]), lat=float(90 - (y_ + 0.5)/H*180), lon=float((x_ + 0.5)/W*360 - 180), near=best['name']))
    mm[(yy - y_)**2 + np.minimum(abs(xx - x_), W - abs(xx - x_))**2 < 150**2] = -1e9
ST = dict(mean_cont=wmean(CONT), mean_ocean=wmean(OCEAN), max=float(LAB.max()), min=float(LAB.min()),
          craton_km2=float(wa[CONT & (LAB >= 200)].sum()), by=BY, roots=ROOTS, thin=THIN)
np.savez_compressed('lab.npz', lab=np.round(LAB).astype(np.int16), mantle=np.round(MANT).astype(np.int16), te=np.round(TE).astype(np.int16),
                    t100=(np.round(T100/5)*5).astype(np.int16), cont=CONT)   # whole km and 5 C steps
json.dump(ST, open('lab.json', 'w'), ensure_ascii=False, indent=1)
print({k: round(v, 1) for k, v in ST.items() if isinstance(v, float)})
for b in BY: print(f"{b['name']:40s} {b['mean']:6.0f} {b['p10']:5.0f}-{b['p90']:4.0f}  mantle {b['mant']:5.0f}  Te {b['te']:4.0f}")
for r in ROOTS: print('root', r['near'], round(r['lab']))
for r in THIN: print('thin', r['near'], round(r['lab']))
print(f'done {time.time()-t0:.0f} s')
