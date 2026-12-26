"""IOAA Climate Atlas of Eurth, Plate 10b: tropical cyclone impacts and risk.

A 1,000-year synthetic record with the model of Plate 10a (ioaa_cyclone_sim.py), in the manner of the NOAA hurricane
return periods (storms passing within 50 nautical miles, 93 km, of a point of the coast):
- return periods of hurricanes (category 1 or more) and of major hurricanes (category 3 or more) along the coasts;
  each 6-hourly fix counts as the share of a passage that its 6-hour step covers (step length / mean chord 1.57 R);
- the 100-year wind at the coast (the speed exceeded once a century) and the 100-year storm surge, in the manner of
  the SLOSH model of the National Hurricane Center reduced to its main factors: surge = 0.0011 V^2 (0.4 + 0.9 s) m,
  V in m/s, s the share of continental shelf (depth under 200 m) within 100 km offshore (broad, shallow shelves pile the
  water up); land below the surge height within 30 km of the coast is the surge zone;
- accumulated cyclone energy (ACE = 1e-4 x sum of the squared 6-hourly winds in knots, 35 knots or more; Bell and
  others, 2000) by basin;
- landfalls by nation (storm centres crossing from sea to land), per century;
- name lists for each basin, from the places of the nations its storms reach, one name per letter (A-W without Q, U),
  as the lists of the Typhoon Committee are drawn from the member nations;
  letters with no place name take a name built from the letter trigrams of the region's place names.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
from ioaa_cyclone_sim import simulate, H, W, lat, lon, LAT, area, kmy, kmx, LAND, SEA, L8
YEARS = 1000
TRK, vmax, mo, N, rng = simulate(YEARS, 20)
CY = np.load('ioaa_cyclone.npz'); BAS = CY['basin']; BB = json.load(open('ioaa_cyclone.json'))['stats']['basins']
X = TRK[:, 0]; Y = TRK[:, 1]; V = TRK[:, 2]; A = TRK[:, 3] > 0
gy0 = np.clip(Y[0].astype(int), 0, H - 1); gx0 = X[0].astype(int) % W
basin_of = BAS[gy0, gx0]
# speed of each step (km per 6 h)
dx = (np.diff(X, axis=0) + W/2) % W - W/2; dy = np.diff(Y, axis=0)
iy = np.clip(Y[:-1].astype(int), 0, H - 1)
step_km = np.hypot(dx*kmx[iy, 0], dy*kmy)
R = 93.0
wgt = np.clip(step_km/(1.57*R), 0.02, 1.0)
def within(Cn, R=R):
    out = ndi.gaussian_filter(Cn, (R/kmy/2, 0))
    for j in range(H):
        wd = int(np.clip(R/kmx[j, 0], 1, W//2))
        cs = np.cumsum(np.concatenate([out[j, -wd:], out[j], out[j, :wd]])); out[j] = cs[2*wd:2*wd + W] - cs[:W]
    return out*(2*R/kmy)/YEARS
act = A[:-1]
fy = np.clip(Y[:-1][act].astype(int), 0, H - 1); fx = X[:-1][act].astype(int) % W; fv = V[:-1][act]; fw = wgt[act]
THR = np.arange(18, 86, 2.0)
RATE = np.zeros((len(THR), H, W), np.float32)
for k, th in enumerate(THR):
    c = np.zeros((H, W)); m = fv >= th
    np.add.at(c, (fy[m], fx[m]), fw[m]); RATE[k] = within(c)
r1 = RATE[np.searchsorted(THR, 33)]; r3 = RATE[np.searchsorted(THR, 50)]
RP1 = np.where(r1 > 0, 1/np.maximum(r1, 1e-9), np.inf); RP3 = np.where(r3 > 0, 1/np.maximum(r3, 1e-9), np.inf)
# 100-year wind: the threshold whose rate is 0.01 a year
V100 = np.zeros((H, W), np.float32)
for k, th in enumerate(THR):
    V100 = np.where(RATE[k] >= 0.01, th, V100)
# coasts
COAST_L = LAND & ndi.binary_dilation(SEA, iterations=1)
SH = cv2.resize(np.load('shelf.npy').astype(np.uint8), (W, H), interpolation=cv2.INTER_AREA).astype(np.float32)
SH = np.where(SEA, SH, 0)
shelf_share = ndi.uniform_filter(SH, int(2*100/kmy) + 1)/np.maximum(ndi.uniform_filter(SEA.astype(np.float32), int(2*100/kmy) + 1), 1e-3)
_, (jy, jx) = ndi.distance_transform_edt(LAND, return_indices=True)               # nearest sea cell for land cells
s_coast = shelf_share[jy, jx]
SURGE = np.where(V100 > 0, 0.0011*V100**2*(0.4 + 0.9*np.clip(s_coast, 0, 1)), 0).astype(np.float32)
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
dco = geodist(~(LAND), 4000.0)
ZONE = LAND & (dco <= 30) & (ELV < np.maximum(SURGE[jy, jx], 0)) & (SURGE[jy, jx] >= 1)
# ACE by basin
kt = V/0.5144
ace_storm = 1e-4*np.where(A & (kt >= 35), kt**2, 0).sum(0)
for b in BB:
    sel = basin_of == b['id']
    b['ace'] = float(ace_storm[sel].sum()/YEARS); b['ace_storm'] = float(ace_storm[sel].mean())
    b['hur_year'] = float((vmax[sel] >= 33).sum()/YEARS); b['major_year'] = float((vmax[sel] >= 50).sum()/YEARS)
# landfalls by nation
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
iyA = np.clip(Y.astype(int), 0, H - 1); ixA = X.astype(int) % W
onl = LAND[iyA, ixA] & A
lf = onl[1:] & ~onl[:-1] & A[:-1]
lf_y = iyA[1:][lf]; lf_x = ixA[1:][lf]; lf_v = V[:-1][lf]; lf_s = np.nonzero(lf)[1]
lf_nat = NAT[lf_y, lf_x]
# a storm counts once for each nation it strikes (first crossing onto its coast)
key_ = lf_s.astype(np.int64)*1000 + lf_nat
_, first = np.unique(key_, return_index=True); keep = np.zeros(len(key_), bool); keep[first] = True
keep &= lf_nat > 0
lf_y, lf_x, lf_v, lf_s, lf_nat = lf_y[keep], lf_x[keep], lf_v[keep], lf_s[keep], lf_nat[keep]
nat = []
for i, nm in enumerate(NATN, 1):
    m = lf_nat == i
    if m.sum() == 0: continue
    nat.append(dict(name=nm, landfalls=float(m.sum()/YEARS*100), hurricanes=float(((lf_v >= 33) & m).sum()/YEARS*100),
                    major=float(((lf_v >= 50) & m).sum()/YEARS*100), strongest=float(lf_v[m].max()*3.6)))
nat.sort(key=lambda d: -d['hurricanes'])
for b in BB:
    sel = np.isin(lf_s, np.nonzero(basin_of == b['id'])[0])
    cnt = np.bincount(lf_nat[sel], minlength=len(NATN) + 1); cnt[0] = 0
    b['nations'] = [NATN[j - 1] for j in np.argsort(cnt)[::-1] if cnt[j] >= max(0.02*cnt.sum(), 1)][:10]
    b['landfalls_year'] = float(sel.sum()/YEARS)
# places at risk
PL = json.load(open('../map_places_2026.json'))['places']
dsea8 = ndi.distance_transform_edt(L8)
places = []
for p in PL:
    x8, y8 = int(p['x']*2), int(p['y']*2)                       # places are on the 4000 x 2000 grid
    if not (0 <= x8 < 8000 and 0 <= y8 < 4000) or dsea8[y8, x8] > 12: continue
    cy, cx = y8//4, x8//4
    if not np.isfinite(RP1[cy, cx]) or RP1[cy, cx] > 200: continue
    nb = NAT[max(cy-3, 0):cy+4, max(cx-3, 0):cx+4].ravel(); nb = nb[nb > 0]
    nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    places.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', rp1=float(RP1[cy, cx]), rp3=float(RP3[cy, cx]) if np.isfinite(RP3[cy, cx]) else None,
                       v100=float(V100[cy, cx]*3.6), surge=float(SURGE[cy, cx]), lat=float(lat[cy])))
places.sort(key=lambda d: d['rp1'])
# name lists
import os
LET = 'ABCDEFGHIJKLMNOPRSTVW'
used = set(); clean = lambda s_: s_.split('(')[0].strip()
LBLP = json.load(open('../map_labels.json'))['places']
allp = [(q['x']/2, q['y']/2, q['name']) for q in PL] + [(q['x']/2, q['y']/2, q['name']) for q in LBLP]
for b in BB:
    reach = geodist(~(BAS != b['id']), 4000.0) <= 1500
    pool = {}
    for (x_, y_, nm) in allp:
        x_, y_ = int(x_) % W, int(np.clip(y_, 0, H - 1))
        if not reach[y_, x_] or ((y_ < H/2) != (b['hemisphere'] == 'north')): continue
        nm = clean(nm).replace('▣', '').replace('⚓', '').strip()
        w_ = nm.split()
        if not w_: continue
        nm = max(w_, key=len) if len(w_) > 1 else w_[0]
        if nm.isalpha() and 3 <= len(nm) <= 11 and nm[0].upper() in LET and nm not in used:
            pool.setdefault(nm[0].upper(), set()).add(nm.capitalize() if nm.isupper() else nm)
    # letters with no place name: a name built from the sounds of the region (letter trigrams of its place names)
    words = sorted(set(w for v in pool.values() for w in v))
    tri = {}; bi = {}
    for w_ in words:
        w2 = '^^' + w_.lower() + '$'
        for i in range(len(w2) - 2): tri.setdefault(w2[i:i+2], []).append(w2[i+2])
        for i in range(2, len(w2) - 1): bi.setdefault(w2[i], []).append(w2[i+1])
    gen_rng = np.random.default_rng(abs(hash(b['name'])) % 2**32 if False else 7 + b['id'])
    def make(L_):
        for _ in range(400):
            w2 = '^' + L_.lower()
            while len(w2) < 14:
                nxt = tri.get(w2[-2:]) or bi.get(w2[-1])
                if not nxt: break
                c_ = nxt[gen_rng.integers(len(nxt))]
                if c_ == '$': break
                w2 += c_
            nm = w2[1:].capitalize()
            if 4 <= len(nm) <= 9 and nm[1].lower() != nm[0].lower() and nm not in used and nm not in words: return nm
        return None
    lst = []; made = []
    for L_ in LET:
        c = sorted(pool.get(L_, []))
        if c:
            pick = c[(len(c)*7 + ord(L_)) % len(c)]
        else:
            pick = make(L_); made.append(pick)
        if pick: lst.append(pick); used.add(pick)
    b['names'] = lst; b['names_made'] = [m for m in made if m]
# review 2026-12-25-2, F19: the lists are those published (a list changed with the nations its storms reach); a basin without a
# recorded list takes the one made here
if not (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')):
    _NL = json.load(open('ioaa_names_2026.json'))['cyclone_lists']
    for b in BB:
        if b['name'] in _NL: b.update(_NL[b['name']])
st = dict(years=YEARS, storms_year=N/YEARS, hurricanes_year=float((vmax >= 33).sum()/YEARS), major_year=float((vmax >= 50).sum()/YEARS),
          ace_total=float(ace_storm.sum()/YEARS), landfalls_year=float(len(lf_s)/YEARS), hur_landfalls_year=float((lf_v >= 33).sum()/YEARS),
          zone_km2=float(area[ZONE].sum()), basins=BB, nations=nat[:14], places=places[:16],
          earth=dict(ace_total=770, ace_nwp=300, ace_na=120, src='Bell and others (2000); Maue (2011)'))
np.savez_compressed('ioaa_cyclone_risk.npz', rp1=np.where(np.isfinite(RP1), RP1, 1e6).astype(np.float32), rp3=np.where(np.isfinite(RP3), RP3, 1e6).astype(np.float32),
                    v100=V100, surge=SURGE, zone=ZONE, coast=COAST_L)
json.dump(dict(stats=st), open('ioaa_cyclone_risk.json', 'w'), indent=1, ensure_ascii=False)
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in st.items() if k not in ('basins', 'nations', 'places', 'earth')})
for b in BB: print(b['name'], round(b['ace']), round(b['landfalls_year'], 1), b['nations'][:6], len(b['names']), b['names'])
print([(d['name'], round(d['hurricanes'], 1), round(d['major'], 1)) for d in nat[:14]])
print([(p['name'], p['nation'], round(p['rp1']), p['rp3'] and round(p['rp3']), round(p['surge'], 1)) for p in places[:16]])
