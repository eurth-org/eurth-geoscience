"""IOAA Climate Atlas of Eurth, Plate 6: biomes and ecoregions (after WWF, Olson and others 2001; Dinerstein and others 2017).

1. Terrestrial biomes: the 14 biomes of WWF, from the Koppen map of record (cls3.npy, the ground colour of the political
   map comes from it), the relief and the IOAA normals (annual precipitation, dry months, dryness threshold):
   - Rock and ice: EF.  Tundra: ET (polar).  Montane grasslands and shrublands: ET in mountains equatorward of 60
     degrees, dry climates above 3,000 m, cool highland climates (Cwc, Csc, Cfc) above 2,800 m in the tropics.
   - Boreal forests (taiga): Dfc, Dfd, Dwc, Dwd, Dsc, Dsd.
   - Temperate conifer forests: Dsb, Cfc, Cwc, Csc; Csb above 800 m; Cfb with more than 2,000 mm (temperate rainforests);
     Dfb above 1,500 m.
   - Temperate broadleaf and mixed forests: Cfa, Cfb, Dfa, Dfb, Dwa, Dwb, Cwb poleward of 30 degrees, Cwa with less than
     1,300 mm poleward of 35 degrees.
   - Temperate grasslands (steppe): BSk below 3,000 m, Dsa, and C or D climates whose precipitation is within 40 % of the
     dryness threshold (forest steppe).
   - Mediterranean forests, woodlands and scrub: Csa, Csb (below 800 m).
   - Tropical and subtropical moist broadleaf forests: Af, Am, Aw with 1,800 mm or more and at most 4 dry months; Cwa
     with 1,300 mm or more; Cfa equatorward of 30 degrees with 1,500 mm or more.
   - Tropical and subtropical dry broadleaf forests: Aw with 1,000-1,800 mm and at most 7 dry months.
   - Tropical and subtropical coniferous forests: Cwb equatorward of 30 degrees (pine-oak forests).
   - Tropical and subtropical grasslands and savannas: other Aw, BSh below 3,000 m.
   - Deserts and xeric shrublands: BWh, BWk below 3,500 m, BS with less than 250 mm.
   - Flooded grasslands and savannas: lowlands (0-50 m) within 40 km of a river or lake, with 3 or more dry months and
     600-1,800 mm, in tropical or subtropical climates (Sudd, Pantanal, Okavango type).
   - Mangroves: low, wet (1,200 mm or more) tropical coasts (within 6 km of the sea) where the coldest month of the sea is
     20 C or more, in sheltered bays or near river mouths.
2. Ecoregions: each biome split into connected regions (cleaned at 20 km), named after the mountain range, desert,
   sub-continent or nation they contain (labels of the political map).
3. Marine biomes (link with Plate 4), as the zones where they grow (within 20-25 km of the coast): coral reefs on shelves with a coldest-month sea surface of 20 C or more, out of
   upwelling and away from large river mouths; kelp forests on cool shelves (warmest month 20 C or less, coldest 2 C or
   more) with upwelling or along cold currents; and the reefs named in the lore (Dobbarrier Reef).
4. Protected areas: those of the lore (UBPSSIF Underwater Marine Sanctuary).
5. Lore requests for the regional flora (biome_lore.json): in Tavok, Cfb is temperate conifer forest (fir and spruce, Pacific
   Northwest type, as the Puget lowlands at 1,000-1,200 mm) and Csb is temperate broadleaf and mixed forest.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2, os
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
from classes import C, IDX

H8, W8 = 4000, 8000
K = np.load('cls3.npy').astype(np.int16)
lv = np.load('lv_new.npy')
LAND = lv >= 1
_, (_iy, _ix) = ndi.distance_transform_edt(~(K >= 0), return_indices=True)
K = np.where(LAND & (K < 0), K[_iy, _ix], K)
up = lambda A, interp=cv2.INTER_LINEAR: cv2.resize(A.astype(np.float32), (W8, H8), interpolation=interp)
ELEV = up(np.load('ioaa_elev.npy'))
PR = np.load('ioaa_prec.npz'); P = up(PR['ann']); PTH = up(PR['pth'])
NDRY = up(np.load('ioaa_prec_mon.npz')['ndry'])
S = np.load('ioaa_sst.npz'); _sm = np.nan_to_num(S['mon'].astype(np.float32), nan=-2)
SSTc = up(_sm.min(0)); SSTw = up(_sm.max(0)); del _sm
CU = np.load('ioaa_curr.npz'); UPW = up(cv2.dilate((np.nan_to_num(CU['upm'], nan=0) > 0).astype(np.uint8), np.ones((5, 5), np.uint8)))   # upwelling coasts
RIV = np.load('../geo_rivers8.npy') & LAND
SHELF = np.load('shelf.npy')
lat = 90 - (np.arange(H8) + 0.5)*180/H8; LAT = lat[:, None]*np.ones((1, W8), np.float32); AL = np.abs(LAT)
cw = np.cos(np.radians(LAT)); area = (np.pi*6371/H8)*(2*np.pi*6371/W8)*cw
km = 5.0                                                                    # about 5 km per pixel (N-S)
# second check S12: the latitude tests of the biome rules carry a noise of about 3 degrees, so they draw no parallels
_nz = cv2.resize(ndi.gaussian_filter(np.random.default_rng(31).normal(0, 1, (H8//20, W8//20)), 2, mode=('nearest', 'wrap')).astype(np.float32), (W8, H8))
ALn = AL + 3.0*_nz/max(float(_nz.std()), 1e-6)
code = np.array([c[0] for c in C] + ['-'])[np.where(K >= 0, K, len(C))]
isin = lambda *c: np.isin(code, list(c))
B_ = [None, 'Tropical and subtropical moist broadleaf forests', 'Tropical and subtropical dry broadleaf forests',
      'Tropical and subtropical coniferous forests', 'Temperate broadleaf and mixed forests', 'Temperate conifer forests',
      'Boreal forests and taiga', 'Tropical and subtropical grasslands, savannas and shrublands',
      'Temperate grasslands, savannas and shrublands', 'Flooded grasslands and savannas', 'Montane grasslands and shrublands',
      'Tundra', 'Mediterranean forests, woodlands and scrub', 'Deserts and xeric shrublands', 'Mangroves', 'Rock and ice']
NOUN = [None, 'moist forests', 'dry forests', 'pine-oak forests', 'broadleaf and mixed forests', 'conifer forests', 'taiga',
        'savannas', 'steppe', 'flooded savannas', 'montane grasslands', 'tundra', 'Mediterranean woodlands', 'desert', 'mangroves', 'ice']
BIO = np.zeros((H8, W8), np.int8)
# temperate and boreal
BIO[isin('Cfa', 'Cfb', 'Dfa', 'Dfb', 'Dwa', 'Dwb')] = 4
BIO[isin('Cwb') & (ALn >= 30)] = 4
BIO[isin('Cwa') & (ALn >= 35) & (P < 1300)] = 4
# review E1, E2: total rain does not part conifer from broadleaf forest on the Earth (conifers grow in the Csb lowlands of
# the Pacific Northwest at about 1,000 mm, on its Cfb outer coast at 2,500-3,000 mm and in oceanic Scotland under 1,000 mm,
# Braemar 939; the very wet forests of Chile and New Zealand are broadleaf and mixed); cold and dry summers do. Every
# conifer class now has the same humidity test, and Dsa and Dsb are forest where wet enough, steppe where not
HUMID = P >= np.maximum(1.3*np.maximum(PTH, 1), 350)          # second check S10: in cold climates PTH is small; forest needs about 350 mm
BIO[isin('Dsb', 'Cfc', 'Cwc', 'Csc')] = 5
BIO[isin('Csb') & (ELEV > 800)] = 5
BIO[isin('Dfb') & (ELEV > 1500)] = 5
BIO[isin('Dsa') & HUMID] = 4
BIO[isin('Dfc', 'Dfd', 'Dwc', 'Dwd', 'Dsc', 'Dsd')] = 6
BIO[isin('Csa') | isin('Csb') & (ELEV <= 800)] = 12
# review E4: a Mediterranean climate with more than 1,500 mm is forest, not scrub (the wet slopes of the Earth's Cs lands)
BIO[isin('Csa') & (P > 1500)] = 4
BIO[isin('Csb') & (P > 1500)] = 5
BIO[isin('BSk') | isin('Dsa') & ~HUMID] = 8
_TD = np.load('tavok_lock.npz'); _tb = _TD['box4']; _TV = np.zeros((2000, 4000), np.uint8)
_TV[int(_tb[0]):int(_tb[1]), int(_tb[2]):int(_tb[3])] = _TD['mask4'][:int(_tb[1]) - int(_tb[0]), :int(_tb[3]) - int(_tb[2])]
_TV = cv2.dilate(cv2.resize(_TV, (W8, H8), interpolation=cv2.INTER_NEAREST), np.ones((15, 15), np.uint8)) > 0
BIO[isin('Dsb', 'Cfc', 'Cwc', 'Csc', 'Csb') & (BIO == 5) & ~HUMID] = 8
# third check S10: Dfb above 1,500 m too; review R6: not in Tavok, whose biomes are those of its locked climate as
# published before the third check
BIO[isin('Dfb') & (BIO == 5) & ~HUMID & ~_TV] = 8
forest_steppe = isin('Cfa', 'Cfb', 'Dfa', 'Dfb', 'Dwa', 'Dwb', 'Cwa') & (P < 1.4*np.maximum(PTH, 1)) & (BIO == 4)
BIO[forest_steppe] = 8
# tropical
BIO[isin('Af', 'Am')] = 1
aw = isin('Aw/As')
# review E5, E6: the Earth's tropical moist forests take in the wetter monsoon lands (2,000 mm and up to 6 dry months);
# savannas run to about 1,500 mm where the dry season is long
BIO[aw & (P >= 2000) & (NDRY <= 6) | aw & (P >= 1700) & (NDRY <= 3)] = 1
BIO[aw & (BIO != 1) & (P >= 1200) & (NDRY <= 7)] = 2
BIO[aw & ((P < 1300) | (NDRY > 6) | (P < 1700) & (NDRY > 4))] = 7     # review E9: savanna is about 16 % of the Earth's ice-free land
BIO[isin('Cwa') & (P >= 1300) & (ALn < 35)] = 1                                 # review E2: not poleward of 35 degrees
BIO[isin('Cwa') & (P < 1300) & (ALn < 35)] = 2
BIO[isin('Cfa') & (ALn < 30) & (P >= 1500)] = 1
# review E2: Cwb is pine-oak forest on dry or high ground, montane moist forest where wet and below 2,000 m
BIO[isin('Cwb') & (ALn < 30)] = 3
BIO[isin('Cwb') & (ALn < 30) & (P >= 1800) & (ELEV < 2000)] = 1
BIO[isin('Cwb') & (ALn < 30) & (P < 700)] = 7
BIO[isin('BSh')] = 7
# review E3: the Earth's taiga gets about 200-750 mm (Yakutsk 235, none known under 100); under 200 mm it opens to cold steppe, or to tundra where the summer is cool
_TW = up(np.load('ioaa_t.npz')['warm'])
BIO[(BIO == 6) & (P < 200) & (_TW >= 14)] = 8
BIO[(BIO == 6) & (P < 200) & (_TW < 14)] = 11
# dry
BIO[isin('BWh', 'BWk')] = 13
BIO[isin('BSh', 'BSk') & (P < 250)] = 13
# polar and mountains
BIO[isin('ET')] = 11
BIO[isin('EF')] = 15
mont = (isin('ET') & (ELEV > 1200) & (AL < 60)) | (isin('BSk', 'BWk', 'BSh') & (ELEV > 3000) & ~(isin('BWk') & (ELEV < 3500))) \
       | (isin('Cwc', 'Csc', 'Cfc') & (ELEV > 2800) & (ALn < 35))
BIO[mont] = 10
# lore requests (biome_lore.json): regional flora within a nation's outline; no change to climate or rainfall
NATL = cv2.resize(np.load('../nations.npy').astype(np.int16), (W8, H8), interpolation=cv2.INTER_NEAREST)
_names = json.load(open('../nations_oil.json'))['names']
for rq in json.load(open('biome_lore.json'))['requests']:
    inside = LAND & (NATL == _names.index(rq['nation']) + 1)
    for kc, b in rq['classes'].items():
        BIO[inside & isin(kc) & ~mont] = b
# flooded grasslands
seasonal = isin('Aw/As', 'Am', 'BSh', 'Cwa', 'Cwb')
lowflat = ndi.gaussian_filter((lv == 1).astype(np.float32), 6) > 0.9
near_riv = geodist(~(~RIV), 4000.0) < 40
fl = LAND & seasonal & lowflat & near_riv & (NDRY >= 3) & (P >= 600) & (P <= 1800)
fl = ndi.binary_opening(fl, iterations=3)
_l, _n = ndi.label(fl)
if _n:
    _s = ndi.sum(np.ones_like(_l), _l, range(1, _n + 1)); fl &= np.isin(_l, 1 + np.where(_s >= 400)[0])
BIO[fl] = 9
# mangroves
SEA = ~LAND
dsea = geodist(~(LAND), 4000.0)
seafrac = ndi.uniform_filter(SEA.astype(np.float32), 13)
mouth = geodist(RIV & (dsea < 15), 4000.0) < 60
sst_near = ndi.grey_dilation(np.where(SEA, SSTc, -9), size=9)
mouth = geodist(RIV & (dsea < 10), 4000.0) < 50
man = LAND & (dsea <= 6) & (lv <= 1) & (sst_near >= 20) & (ALn < 36) & ((seafrac < 0.5) | mouth) & np.isin(BIO, [1, 2, 7, 9, 13])   # review A20: arid coasts too (Red Sea), to about 32 N and 38 S
_l, _n = ndi.label(man, structure=np.ones((3, 3)))
if _n: man &= np.isin(_l, 1 + np.where(ndi.sum(np.ones_like(_l), _l, range(1, _n + 1)) >= 5)[0])
# Aurora (Dec 2026, lore request): mangroves on the sheltered southern coasts of Aurora, on its warm gulf (Plates 10a-10b),
# like those of southern Florida at 25-27 N: low coasts and estuaries south of 27 N with a warm sea, even with a drier year.
_NA = json.load(open('../nations_oil.json'))['names']
_AU = cv2.resize(np.load('../nations.npy').astype(np.int16), (LAND.shape[1], LAND.shape[0]), interpolation=cv2.INTER_NEAREST) == _NA.index('Aurora') + 1
_LT = (90 - (np.arange(LAND.shape[0]) + 0.5)*180/LAND.shape[0])[:, None]
man_au = LAND & _AU & (dsea <= 8) & (lv <= 1) & (sst_near >= 20) & (_LT < 27) & (P >= 600) & ~np.isin(BIO, [15])
man |= man_au
print('Aurora mangroves km2', round(float(area[man_au].sum())))
BIO[man] = 14
BIO[~LAND] = 0
BIO[LAND & (BIO == 0)] = 4                                                      # anything left (rare): broadleaf
# small specks join their surroundings
for b in range(1, 16):
    m = BIO == b
    if not m.any() or b in (9, 14): continue
    lab_, n_ = ndi.label(m)
    sz = np.bincount(lab_.ravel())[1:]                                   # (memory: no array of ones)
    small = (np.r_[False, sz < 40])[lab_]; del lab_
    if small.any():
        BIO[small] = 0
_iy, _ix = ndi.distance_transform_edt(~((BIO > 0) | ~LAND), return_distances=False, return_indices=True)
BIO = np.where(LAND & (BIO == 0), BIO[_iy, _ix], BIO); del _iy, _ix
BIO[~LAND] = 0
# ---------------------------------------------------------------- marine biomes
doff = geodist(~(SEA), 4000.0)                                     # sea: distance from the coast
big_mouth = geodist(RIV & (dsea < 15) & (ndi.uniform_filter(RIV.astype(np.float32), 21) > 0.04), 4000.0) < 80
REEF = SEA & SHELF & (doff <= 20) & (SSTc >= 20) & (SSTw <= 31) & (UPW < 0.5) & ~big_mouth
KELP = SEA & SHELF & (doff <= 25) & (SSTw <= 20) & (SSTc >= 2) & ((UPW > 0.5) | (SSTc <= 12)) & (AL >= 25) & (AL <= 60)
for M in (REEF, KELP):
    M[:] = ndi.binary_opening(M, iterations=1)
PRO = json.load(open('protected_lore.json'))
PROT = np.zeros((H8, W8), np.uint8)
for a in PRO['areas']: cv2.fillPoly(PROT, [np.array(a['polygon'], np.int32).reshape(-1, 1, 2)], 1)
for r in PRO['reefs']: cv2.circle(REEF.view(np.uint8), (r['x'], r['y']), 18, 1, -1)
REEF &= SEA
# ---------------------------------------------------------------- ecoregions
FEAT = json.load(open('map_features_2026.json'))
LBL = json.load(open('../map_labels.json'))
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W8, H8), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
clean = lambda s_: s_.replace('▲', '').replace('▣', '').replace('⚓', '').replace('  ', ' ').strip()
mts = [(q['x'], q['y'], clean(q['name'])) for q in FEAT.get('mountain labels', []) if not clean(q['name']).startswith('Mt') and 'Mnt' not in q['name']
       and 'Island' not in q['name'] and 'Yeetland' not in q['name']]
subs = [(q['x'], q['y'], q['name']) for q in FEAT.get('sub-continents', [])]
conts = [(q['x'], q['y'], q['name']) for q in FEAT.get('continents', [])]
f4 = 2                                                                         # 4000 x 2000 grid
B4 = cv2.resize(BIO, (W8//f4, H8//f4), interpolation=cv2.INTER_NEAREST)
a4 = cv2.resize(area.astype(np.float32), (W8//f4, H8//f4), interpolation=cv2.INTER_AREA)*f4*f4
ECO = np.zeros(B4.shape, np.int32); ECOS = []
for b in range(1, 16):
    m = ndi.binary_opening(B4 == b, iterations=1)
    lab_, n_ = ndi.label(m, structure=np.ones((3, 3)))
    if n_ == 0: continue
    sz = ndi.sum(a4, lab_, range(1, n_ + 1))
    for k in np.where(sz >= 60000)[0] + 1:                                     # main ecoregions: 60,000 km2 or more
        mm = lab_ == k
        ys, xs = np.nonzero(mm)
        e_id = len(ECOS) + 1; ECO[mm] = e_id
        cy, cx = int(np.median(ys)), int(np.median(xs))
        if not mm[cy, cx]:
            i = np.argmin((ys - cy)**2 + (xs - cx)**2); cy, cx = int(ys[i]), int(xs[i])
        inside = lambda lst: [nm for x, y, nm in lst if 0 <= int(y)//f4 < mm.shape[0] and 0 <= int(x)//f4 < mm.shape[1]
                               and ndi.binary_dilation(mm[max(0, int(y)//f4-15):int(y)//f4+16, max(0, int(x)//f4-15):int(x)//f4+16]).any()]
        mt = inside(mts)
        nat = np.bincount(NAT[::f4, ::f4][mm].ravel(), minlength=len(NATN) + 1); nat[0] = 0
        nname = NATN[int(nat.argmax()) - 1] if nat.max() > 0.4*mm.sum() else None
        def nearest(lst):
            d = [(((cx*f4 - x + W8/2) % W8 - W8/2)**2 + (cy*f4 - y)**2, nm) for x, y, nm in lst]; return min(d)[1]
        lat_c0 = 90 - (cy*f4 + 0.5)*180/H8
        natlbl = [(q_['x']*2, q_['y']*2, q_['name'].title() if q_['name'].isupper() else q_['name']) for q_ in LBL['nations']]
        dom = NATN[int(nat.argmax()) - 1] if nat.max() > 0 else None
        if b == 15: q = 'Antargis' if lat_c0 < -55 else nearest(conts)
        elif b in (5, 10, 3, 6, 11) and mt: q = mt[0]
        elif b == 13 and any('Desert' in n for n in mt): q = [n for n in mt if 'Desert' in n][0]
        elif dom: q = dom.split(' (')[0]
        else: q = nearest(natlbl).split(' (')[0]
        lat_c = 90 - (cy*f4 + 0.5)*180/H8
        name = q if ('Desert' in q and b == 13) else (f"{q} ice sheet" if b == 15 else f"{q} {NOUN[b]}")
        ECOS.append(dict(id=e_id, biome=b, name=name, area_km2=float(sz[k-1]), x=int(cx*f4), y=int(cy*f4), lat=float(lat_c),
                         lon=float((cx*f4 + 0.5)/W8*360 - 180)))
# unique names: the same name twice gets a direction
from collections import Counter
cnt = Counter(e['name'] for e in ECOS)
for nm, c_ in cnt.items():
    if c_ < 2: continue
    grp = [e for e in ECOS if e['name'] == nm]
    for e in grp:
        others = [o for o in grp if o is not e]
        mx = np.mean([o['x'] for o in others]); my = np.mean([o['y'] for o in others])
        dx, dy = e['x'] - mx, my - e['y']
        dirn = ('Northern' if dy > 0 else 'Southern') if abs(dy) > abs(dx)*0.5 else ('Eastern' if dx > 0 else 'Western')
        e['name'] = f"{dirn} {nm}"
cnt = Counter(e['name'] for e in ECOS)
for nm, c_ in cnt.items():
    if c_ > 1:
        for i, e in enumerate([e for e in ECOS if e['name'] == nm]): e['name'] = f"{nm} {['', 'II', 'III', 'IV', 'V', 'VI'][min(i, 5)]}".strip()
ECOS.sort(key=lambda e: -e['area_km2'])
# review E20: a region named after the nation with the most of it changed name when a border of a few cells moved; the
# recorded ones keep theirs (if another region holds the name, the two change names)
_bid = np.zeros(int(ECO.max()) + 1, int)
for e in ECOS: _bid[e['id']] = e['biome']
_taken = set()
for r in ([] if (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')) else json.load(open('ioaa_names_2026.json'))['ecoregions']):
    # the region of the same biome nearest to the recorded point, within about 300 km
    i_, j_ = int(r['y']/f4), int(r['x']/f4); c_ = max(np.cos(np.radians(90 - (i_ + 0.5)*180/ECO.shape[0])), 0.1); n_ = int(round(300/(20015/ECO.shape[0])))
    ii = np.arange(max(i_ - n_, 0), min(i_ + n_ + 1, ECO.shape[0])); jj = np.arange(j_ - int(n_/c_), j_ + int(n_/c_) + 1)
    S_ = ECO[np.ix_(ii, jj % ECO.shape[1])]; D_ = np.where((S_ > 0) & (_bid[np.maximum(S_, 0)] == r['biome']) & ~np.isin(S_, list(_taken)), np.hypot(ii[:, None] - i_, (jj[None] - j_)*c_), np.inf)
    own = next((e['id'] for e in ECOS if e['name'] == r['name'] and e['biome'] == r['biome'] and e['id'] not in _taken), 0)
    if own and np.isfinite(D_[S_ == own]).any(): _taken.add(own); continue                      # it has its name, and lies there
    if not D_.min() <= n_: print('ecoregion: no region of its biome near the recorded', r['name']); continue
    e = next(e for e in ECOS if e['id'] == int(S_.flat[D_.argmin()])); _taken.add(e['id'])
    for o in ECOS:
        if o['name'] == r['name'] and o is not e: o['name'] = e['name']
    if e['name'] != r['name']: print('ecoregion', e['name'], '->', r['name'], round(e['area_km2']/1e3), 'kkm2')
    e['name'] = r['name']
# ---------------------------------------------------------------- statistics
landA = area[LAND].sum()
share = {B_[b]: 100*float(area[BIO == b].sum()/landA) for b in range(1, 16)}
st = dict(share=share, reef_zone_km2=float(area[REEF].sum()), kelp_zone_km2=float(area[KELP].sum()), mangrove_km2=float(area[BIO == 14].sum()),
          protected=[dict(name=a['name'], kind=a['kind'], area_km2=float(area[PROT > 0].sum())) for a in PRO['areas']],
          n_eco=len(ECOS))
np.savez_compressed('ioaa_biome.npz', bio=BIO, reef=REEF, kelp=KELP, prot=PROT.astype(bool), eco=ECO.astype(np.int16))
json.dump(dict(stats=st, biomes=B_[1:], ecoregions=ECOS), open('ioaa_biome.json', 'w'), indent=1, ensure_ascii=False)
print({k: round(v, 1) for k, v in share.items()})
print('reef %.0f kkm2, kelp %.0f kkm2, mangroves %.0f kkm2, ecoregions %d' % (st['reef_zone_km2']/1e3, st['kelp_zone_km2']/1e3, st['mangrove_km2']/1e3, len(ECOS)))
for e in ECOS[:45]: print(e['id'], e['name'], round(e['area_km2']/1e3), 'kkm2')
