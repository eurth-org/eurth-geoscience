# SIM 2026-20 - Physiographic provinces of Eurth, after Fenneman's map of the physical divisions
# of the United States (Fenneman and Johnson, 1946): divisions, provinces and sections of the relief.
# Landform types from the elevation and local relief of the IOAA elevation model, the rocks of
# SIM 2026-8 and the sediments of SIM 2026-12; provinces are the connected regions of one landform
# on one continent (the political map's seven), small ones merged into their neighbours; large
# provinces are cut into sections; divisions group the provinces of one kind on one continent.
# Names come from the cartographers' labels of the political map (ranges, deserts, seas).
import numpy as np, json, re, time, os
from scipy import ndimage as ndi
from PIL import Image, ImageDraw
t0 = time.time()
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
KM = 10.0075; LANDN = landm & ~ice; LAND = landm | ice
lat = 90 - (np.arange(H) + 0.5)/H*180; CL = np.maximum(np.cos(np.radians(lat)), 0.05)[:, None]
area = (KM*KM*CL)*np.ones((1, W), np.float32)
E = np.load('clim/ioaa_elev.npy').astype(np.float32); GU = np.load('geounits.npy'); SED = np.load('sediment.npy')
NAMES_ = json.load(open('geo_names_2026.json'))['labels']; CONT = json.load(open('continents_2026.json'))['paths']
# ---------- continents ----------
def raster(d):
    im = Image.new('L', (W, H), 0); dr = ImageDraw.Draw(im)
    for sub in re.split(r'[Mm]', d)[1:]:
        nums = [float(v) for v in re.findall(r'-?\d+\.?\d*', sub)]
        pts = [(nums[i]/2, nums[i + 1]/2) for i in range(0, len(nums) - 1, 2)]
        if len(pts) >= 3: dr.polygon(pts, fill=1)
    return np.array(im, bool)
CONTS = ['Alharu', 'Antargis', 'Argis', 'Aurelia', 'Europa', 'Marenesia', 'Thalassa']
SUBS = ['Amutia', 'Azania', 'Burania', 'Marenesia-Major', 'Marenesia-Minor', 'Mesothalassa', 'Occident', 'Orient']
CM = np.zeros((H, W), np.uint8)
for i, c in enumerate(CONTS, 1): CM[raster(CONT[c]) & LAND] = i
# land the outlines miss goes to the nearest continent
miss = LAND & (CM == 0)
if miss.any():
    _, (iy, ix) = ndi.distance_transform_edt(CM == 0, return_indices=True); CM[miss] = CM[iy[miss], ix[miss]]
SM = np.zeros((H, W), np.uint8)
for i, c in enumerate(SUBS, 1): SM[raster(CONT[c]) & LAND] = i
print('continents', [round(float(area[CM == i].sum()/1e6), 1) for i in range(1, 8)], f'{time.time()-t0:.0f} s')
# ---------- landform types ----------
mx = ndi.maximum_filter(E, size=(7, 7), mode=('nearest', 'wrap')); mn = ndi.minimum_filter(E, size=(7, 7), mode=('nearest', 'wrap'))
REL = ndi.gaussian_filter(mx - mn, 1.5, mode=('nearest', 'wrap'))
Es = ndi.gaussian_filter(E, 2.0, mode=('nearest', 'wrap'))
coast = ndi.distance_transform_edt(LAND)*KM
T = np.zeros((H, W), np.uint8)
# 1 mountains, 2 hills and uplands, 3 plateaus, 4 interior plains, 5 coastal plains, 6 basins, 7 shields, 8 volcanic plateaus, 9 ice
T[LANDN] = 4
T[LANDN & (REL >= 450)] = 2
T[LANDN & ((REL >= 1300) | ((Es >= 2200) & (REL >= 800)))] = 1
T[LANDN & (Es >= 700) & (REL < 900) & (T != 1)] = 3
T[LANDN & (T == 4) & (coast < 180) & (Es < 250)] = 5
T[LANDN & (T == 4) & (SED > 2.5) & (coast >= 180)] = 6
T[LANDN & np.isin(GU, (19, 20)) & (REL < 700) & (Es < 900)] = 7
volc = ndi.uniform_filter(np.isin(GU, (13, 14)).astype(np.float32), 9, mode=('nearest', 'wrap'))
T[LANDN & (volc > 0.5) & np.isin(T, (2, 3, 4))] = 8
T[ice] = 9
# majority smoothing
def majority(A, mask, k, rounds=2):
    for _ in range(rounds):
        best = np.zeros_like(A); bc = np.zeros(A.shape, np.float32)
        for v in range(1, 10):
            c = ndi.uniform_filter((A == v).astype(np.float32), k, mode=('nearest', 'wrap'))
            m = c > bc; best[m] = v; bc[m] = c[m]
        A = np.where(mask, best, 0).astype(np.uint8)
    return A
T = majority(T, LAND, 25, 3)
T[ice] = 9; T[LAND & (T == 0)] = 4
print('types (land share)', [round(float(area[T == v].sum()/area[LAND].sum()), 3) for v in range(1, 10)], f'{time.time()-t0:.0f} s')
# ---------- provinces: connected regions of one type on one continent ----------
KEY = (CM.astype(np.int32)*16 + T).astype(np.int32); KEY[~LAND] = 0
P = np.zeros((H, W), np.int32); nP = 0
for k in np.unique(KEY[KEY > 0]):
    lab, n = ndi.label(KEY == k, structure=np.ones((3, 3)))
    # wrap across the date line: join labels touching both edges
    for a, b in zip(lab[:, 0], lab[:, -1]):
        if a and b and a != b: lab[lab == b] = a
    m = lab > 0; P[m] = lab[m] + nP; nP += n
def areas(P):
    return np.bincount(P.ravel(), weights=area.ravel(), minlength=P.max() + 1)
MIN = 350000.0                                                              # km^2
for it in range(40):
    A = areas(P); small = [i for i in np.unique(P[P > 0]) if A[i] < MIN]
    if not small: break
    sl = ndi.find_objects(P)
    for i in sorted(small, key=lambda i: A[i]):
        if i - 1 >= len(sl) or sl[i - 1] is None: continue
        ys, xs = sl[i - 1]
        y0, y1 = max(ys.start - 2, 0), min(ys.stop + 2, H)
        if xs.start <= 1 or xs.stop >= W - 1:                       # touches the date line: use the whole width
            x0, x1 = 0, W
        else: x0, x1 = xs.start - 2, xs.stop + 2
        win = P[y0:y1, x0:x1]; m = win == i
        if not m.any(): continue
        ring = ndi.binary_dilation(m, iterations=1) & ~m & (win > 0)
        if not ring.any(): continue
        nb = np.bincount(win[ring], minlength=i + 1); nb[i] = 0
        k_ = int(np.argmax(nb)); win[m] = k_
        # review F52: the province that takes the cells grows, so its box grows too; with the old box a province merged later in
        # the same pass was cut along the box's sides (edges of up to 182 pixels on a parallel)
        a_ = sl[k_ - 1]
        sl[k_ - 1] = (slice(min(a_[0].start, ys.start), max(a_[0].stop, ys.stop)), slice(min(a_[1].start, xs.start), max(a_[1].stop, xs.stop)))
        sl[i - 1] = None
# islands and other small provinces with no land neighbour join the nearest province of their continent
A = areas(P)
for _ in range(3):
    A = areas(P); small = [i for i in np.unique(P[P > 0]) if A[i] < MIN]
    if not small: break
    big = np.isin(P, [i for i in np.unique(P[P > 0]) if A[i] >= MIN])
    for c in range(1, 8):
        tgt = big & (CM == c)
        if not tgt.any(): continue
        _, (iy, ix) = ndi.distance_transform_edt(~tgt, return_indices=True)
        mv = np.isin(P, small) & (CM == c); P[mv] = P[iy[mv], ix[mv]]
ids = [i for i in np.unique(P[P > 0])]; remap = np.zeros(P.max() + 1, np.int32)
A = areas(P)
# order provinces by continent, then by longitude of their middle
cents = {}
for i in ids:
    yy, xx = np.nonzero(P == i); cents[i] = (int(np.bincount(CM[yy, xx]).argmax()), float(np.median(yy)), float(np.median(xx)))
ids.sort(key=lambda i: (cents[i][0], -int(np.bincount(T[P == i]).argmax()) if False else 0, cents[i][1] // 150, cents[i][2]))
for n_, i in enumerate(ids, 1): remap[i] = n_
P = remap[P]; NPROV = len(ids)
# third review W11: the provinces keep the numbers of the latest map of record where they are the same province (the
# greatest overlap, one for one), so a small change does not renumber them and recolour the overlay; new ones fill the gaps
# F67: that map is a record (physio_record_2026.npz, the provinces published on 26 December 2026), with the names below
RNAME = {}
if os.environ.get('IGS_NEW_RECORD', '0') in ('', '0'):
    if not os.path.exists('physio_record_2026.npz'): raise SystemExit('physio_model: physio_record_2026.npz is missing; set IGS_NEW_RECORD=1 to name the provinces again')
    PO = np.load('physio_record_2026.npz')['province'].astype(np.int64); _names = np.load('physio_record_2026.npz')['names']
    if PO.shape == P.shape:
        no = int(PO.max()); pair = np.bincount((P.astype(np.int64)*(no + 1) + PO).ravel(), minlength=(NPROV + 1)*(no + 1)).reshape(NPROV + 1, no + 1)
        pair[0, :] = 0; pair[:, 0] = 0
        order = np.dstack(np.unravel_index(np.argsort(-pair, axis=None), pair.shape))[0]
        newid = {}; taken = set()
        for i_, j_ in order:
            if pair[i_, j_] <= 0: break
            if i_ in newid or j_ in taken: continue
            newid[int(i_)] = int(j_); taken.add(int(j_))
        free = [k for k in range(1, NPROV + 1) if k not in taken]
        for i_ in range(1, NPROV + 1):
            if i_ not in newid or newid[i_] > NPROV: newid[i_] = free.pop(0)
        # a province takes the recorded name of the province of its own kind that it covers most of, one for one
        _types = np.load('physio_record_2026.npz')['types']; _kind = [0] + [int(np.bincount(T[P == i_], weights=area[P == i_]).argmax()) for i_ in range(1, NPROV + 1)]
        _asz = pair.sum(0); _tk = set()
        for i_, j_ in order:
            if pair[i_, j_] <= 0: break
            if newid[int(i_)] in RNAME or j_ in _tk or _types[j_] != _kind[i_] or pair[i_, j_] < 0.5*_asz[j_]: continue
            RNAME[newid[int(i_)]] = str(_names[j_]); _tk.add(int(j_))
        rm = np.zeros(NPROV + 1, np.int32)
        for i_, j_ in newid.items(): rm[i_] = j_
        P = rm[P]
        print('provinces kept their numbers:', sum(1 for i_, j_ in newid.items() if j_ <= no and pair[i_, j_] > 0))
print('provinces', NPROV, f'{time.time()-t0:.0f} s')
# ---------- names ----------
LBL = [l for l in NAMES_ if l['kind'] in ('land',) and not l['name'].startswith('▲') and not l['name'].endswith('▲')]
RNG = [l for l in LBL if re.search(r'Mts\.|Range|Mountains|Cordillera|Peaks', l['name'])]
DES = [l for l in LBL if 'Desert' in l['name']]
ISL = [l for l in LBL if 'Island' in l['name'] or 'land' in l['name'].lower() and 'Island' not in l['name']]
SEA = [l for l in NAMES_ if l['kind'] == 'sea' and 'UBPSSIF' not in l['name']]
SUBL = {l['name']: l for l in NAMES_ if l['kind'] == 'subcontinent'}
GENUS = {1: 'Ranges', 2: 'Uplands', 3: 'Plateau', 4: 'Plains', 5: 'Coastal Plain', 6: 'Basin', 7: 'Shield', 8: 'Volcanic Plateau', 9: 'Ice Plateau'}
GROUP = {1: 'Mountain System', 2: 'Highlands', 3: 'Plateaus', 8: 'Plateaus', 4: 'Interior Plains', 6: 'Interior Plains', 5: 'Coastal Plain', 7: 'Shield', 9: 'Ice Plateau'}
def dkm(x0, y0, x1, y1):
    return float(np.hypot(((x1 - x0 + W/2) % W - W/2)*KM*np.cos(np.radians(90 - y0/H*180)), (y1 - y0)*KM))
def clean(n):
    n = n.replace('Mts.', 'Mountains').replace('Mnt.', 'Mountain'); n = re.sub(r'\s*\(.*\)', '', n)
    return re.sub(r'\b(Sea|Gulf|Bay|Ocean|of|the)\b', '', n).strip().replace('  ', ' ') if n.split()[-1] in ('Sea', 'Gulf', 'Bay', 'Ocean') or n.startswith(('Gulf', 'Bay')) else n
def compass(dx, dy):
    a = (np.degrees(np.arctan2(dx, -dy)) + 360) % 360
    return ['North', 'Northeast', 'East', 'Southeast', 'South', 'Southwest', 'West', 'Northwest'][int((a + 22.5)//45) % 8]
PROV = []; used = {}
dt = None
for n_ in range(1, NPROV + 1):
    m = P == n_; yy, xx = np.nonzero(m)
    t = int(np.bincount(T[m], weights=area[m]).argmax()); c = int(np.bincount(CM[m]).argmax())
    # label point: the deepest point of the province
    sub = m[yy.min():yy.max() + 1]; cols = np.unique(xx)
    d = ndi.distance_transform_edt(np.pad(m, 1))[1:-1, 1:-1]; k = int(np.argmax(d)); ly, lx = np.unravel_index(k, d.shape)
    s_ = int(np.bincount(SM[m]).argmax()) if (SM[m] > 0).mean() > 0.5 else 0
    region = SUBS[s_ - 1].replace('-', ' ') if s_ else CONTS[c - 1]
    name = None
    if t in (1, 2, 3, 8):
        cand = sorted(RNG, key=lambda l: dkm(lx, ly, l['x'], l['y']))
        for l in cand[:3]:
            if dkm(lx, ly, l['x'], l['y']) < 900 and m[int(np.clip(l['y'], 0, H - 1)), int(l['x']) % W] or dkm(lx, ly, l['x'], l['y']) < 450:
                base = clean(l['name']); name = base if t == 1 else base.replace('Mountains', '').replace('Range', '').strip() + ' ' + GENUS[t]; break
    if name is None and t in (4, 6):
        for l in sorted(DES, key=lambda l: dkm(lx, ly, l['x'], l['y']))[:1]:
            if dkm(lx, ly, l['x'], l['y']) < 700: name = clean(l['name']).replace(' Desert', '') + (' Desert Basin' if t == 6 else ' Desert Plains')
    if name is None and t == 5:
        for l in sorted(SEA, key=lambda l: dkm(lx, ly, l['x'], l['y']))[:1]:
            if dkm(lx, ly, l['x'], l['y']) < 900: name = clean(l['name']) + ' Coastal Plain'
    if name is None:
        cx, cy = np.median(np.nonzero(CM == c)[1]), np.median(np.nonzero(CM == c)[0])
        if s_: cy_, cx_ = np.median(np.nonzero(SM == s_)[0]), np.median(np.nonzero(SM == s_)[1]); cx, cy = cx_, cy_
        name = f"{compass((lx - cx + W/2) % W - W/2, ly - cy)} {region} {GENUS[t]}" if area[m].sum() < 4e6 else f"{region} {GENUS[t]}"
    if n_ in RNAME: name = RNAME[n_]
    elif name in RNAME.values(): used.setdefault(name, 1)
    if n_ in RNAME: pass
    elif name in used:
        used[name] += 1; name = f"{name} {['', '', 'II', 'III', 'IV', 'V', 'VI', 'VII'][min(used[name], 7)]}"
    else: used[name] = 1
    _nr = 2                                                                # F92: no name twice, recorded or generated
    while n_ not in RNAME and (name in RNAME.values() or name in [q['name'] for q in PROV]):
        name = re.sub(r' (II|III|IV|V|VI|VII)$', '', name) + ' ' + ['II', 'III', 'IV', 'V', 'VI', 'VII'][min(_nr, 7) - 2]; _nr += 1
        if _nr > 9: break
    PROV.append(dict(n=n_, name=name, type=t, genus=GENUS[t], cont=CONTS[c - 1], region=region, group=GROUP[t],
                     area=float(area[m].sum()), x=float(lx) + 0.5, y=float(ly) + 0.5,
                     elev=float(np.median(E[m])), rel=float(np.median(REL[m]))))
# ---------- divisions and sections ----------
DIVS = []; DV = np.zeros((H, W), np.int32)
for c in CONTS:
    for g in ('Mountain System', 'Highlands', 'Plateaus', 'Interior Plains', 'Coastal Plain', 'Shield', 'Ice Plateau'):
        ps = [p for p in PROV if p['cont'] == c and p['group'] == g]
        if not ps: continue
        DIVS.append(dict(n=len(DIVS) + 1, name=f"{c} {g}", cont=c, group=g, provinces=[p['n'] for p in ps], area=sum(p['area'] for p in ps)))
        for p in ps: p['div'] = len(DIVS); DV[P == p['n']] = len(DIVS)
SEC = np.zeros((H, W), np.int32); ns = 0
for p in PROV:
    m = P == p['n']; k = int(np.clip(round(p['area']/1.1e6), 1, 4)); p['sections'] = []
    yy, xx = np.nonzero(m)
    if k == 1:
        ns += 1; SEC[m] = ns; p['sections'].append(dict(s=ns, letter='A', area=p['area'])); continue
    # k-means on position (x wrapped about the province's middle, in km)
    x0 = np.median(xx); X = np.stack([((xx - x0 + W/2) % W - W/2)*CL[yy, 0], yy.astype(float)], 1)
    rng = np.random.default_rng(p['n']); C_ = X[rng.choice(len(X), k, replace=False)]
    for _ in range(25):
        lab = np.argmin(((X[:, None, :] - C_[None])**2).sum(2), 1)
        C_ = np.array([X[lab == j].mean(0) if (lab == j).any() else C_[j] for j in range(k)])
    order = np.argsort(C_[:, 1]*1000 + C_[:, 0])                            # north to south, then west to east
    for li, j in enumerate(order):
        ns += 1; sel = lab == j; SEC[yy[sel], xx[sel]] = ns
        p['sections'].append(dict(s=ns, letter='ABCD'[li], area=float(area[yy[sel], xx[sel]].sum()),
                                  x=float(np.median(xx[sel])) + 0.5, y=float(np.median(yy[sel])) + 0.5))
print('divisions', len(DIVS), 'sections', ns, f'{time.time()-t0:.0f} s')
np.savez_compressed('physio.npz', province=P.astype(np.int16), section=SEC.astype(np.int16), division=DV.astype(np.int16), type=T, continent=CM, relief=REL.astype(np.float32))
json.dump(dict(provinces=PROV, divisions=DIVS, types=GENUS), open('physio.json', 'w'), ensure_ascii=False)
for p in PROV: print(p['n'], p['name'], p['cont'], p['genus'], f"{p['area']/1e3:.0f}k", len(p['sections']))
print(f'done {time.time()-t0:.0f} s')
