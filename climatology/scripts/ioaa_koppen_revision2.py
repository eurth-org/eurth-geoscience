"""Second revision of the Koppen map of Eurth (cls3.npy, 19 December 2026 -> 22 December 2026), after the review of
22 December 2026 (sections A.1, I and H5 of the review).

Tavok and the nations of active players are not changed (their climates are lore). Everywhere else:

A. The hard lines of latitude of the rules that made the map (addclim.py) become gradual. A threshold of latitude or
   height moves with a smooth noise field and with height, so no class edge runs along a parallel:
   A1-A2  Cfb / Cfc: subpolar oceanic where  lat + 4.5 * warm-current factor ... (see cfc_line), instead of exactly 57
          degrees, and 50 degrees on warm-current coasts.
   A3     the strip of 50-51.75 S that skipped every rule is treated like the rest; only the Antargis continent (land
          joined to the pole) keeps its classes.
   A4     the tree line (ET) falls with latitude: 4,000 m equatorward of 40 degrees, 3,000 m at 55, 2,000 m at 65,
          in place of a step from 4,000 to 3,000 m at 50 degrees.
   A9     mediterranean highlands become Dsb/Dsc above a height that rises equatorward (1,700 m at 35 degrees,
          2,300 m at 28), not only poleward of 35 degrees.
I. Conflicts between the map and relief or latitude (review, section I):
   I1     D climates equatorward of about 33 degrees on low ground take the C class of the same regime;
   I2-I3  tropical (A) land poleward of about 27 degrees takes the humid subtropical class;
   I4     Cs within 15 degrees of the equator on low ground takes Aw/As (dry-summer tropical);
   I5     BWh/BSh within 8 degrees of the equator on low ground take the next wetter class (BSh, Aw/As);
   I6/H5  Dfc north of about 72 degrees, and Dfc on coasts that face sea ice in September, take ET;
   I7     BWh/BSh above about 2,000 m take BWk/BSk;
   I8     Dfa/Dfb above 3,000 m take Dfc.
The changed pixels are cleaned of specks (patches under 64 pixels take their surroundings). Writes cls3.npy (the class
map of record that every model reads) and koppen_revision2.json (areas changed, by rule and by class pair).
usage: python3 ioaa_koppen_revision2.py
"""
import json, numpy as np, cv2
from scipy import ndimage as ndi
from classes import C, IDX as I

# third review W1 (the owner, 24 December 2026: always the latest maps): the rules act on the latest map of record,
# climatology/data/cls3.npy.gz as published, not on the map of 19 December; on that map they change only what a new
# rule or a new input (the September ice) changes. Tavok and the protected nations keep it as it is.
import os
FROM_19DEC = os.environ.get('IOAA_KOPPEN_FROM_19DEC') == '1'
# fourth review X9: the map of record is read from the published file in data/ (cls3.npy.gz), never from the build's
# cls3.npy, which this script writes, so a second run reports against the record, not against its own output
import gzip as _gz, io as _io
_rec = os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', 'data', 'cls3.npy.gz')
REF = np.load(_io.BytesIO(_gz.open(_rec).read())); H, W = REF.shape   # the latest map of record
F0 = np.load('cls3_19122026.npy') if FROM_19DEC else REF.copy()
land = np.load('land.npy')
lat = (90 - (np.arange(H) + 0.5)/H*180)[:, None]*np.ones((1, W), np.float32); alat = np.abs(lat)
area = np.cos(np.radians(lat))*(40030/W)*(20015/H)
E = cv2.resize(cv2.GaussianBlur(np.load('e_final.npy').astype(np.float32), (0, 0), 1.5), (W, H), interpolation=cv2.INTER_LINEAR)

# ---- protected land: Tavok and the nations of active players (lore)
PLAYERS = ['Tavok', 'Sunseong', 'Orioni', 'Aurora', 'Tagmatium', 'Ionio', 'Baltica', 'Centennia-Cardina', 'Flaca-Vul', 'Kíziáuke',
           'Mikochi', 'Piekinigaje', 'Welkija', 'Charkov', 'Cruciastâda', 'Esonice', 'Aldace', 'Rhodellia', 'Nova Occidentalis', 'Kolhar',
           'Ymutz-Mizlan', 'Denawar', 'Bamraland', 'Arneland', 'Verraine', 'Ralzawr', 'Helsium', 'Sahra', 'Mejilia', 'Ahrana', 'Marchyydion',
           'Pentium', 'Poja', 'Stedoria', 'Garindina', 'Erisoria', 'Iverica', 'Cherkessk', 'Ealis', 'Gaellicia', 'Gallambria', 'Luterna',
           'Neusrya', 'Sokhanistan', 'Suminto', 'Tabaristan', 'Zuydland', 'Breugua', 'Caliveis', 'Coedana', 'Marcendy', 'Kalei',
           'Sonnenland', 'Shinkaigan', 'Tonkah', 'Rutenland', 'Īrīvet', 'Basahlan', 'Munyara', 'Kaseka', 'Bovad', 'Halare']
NAT = np.load('../nations.npy'); NN = json.load(open('../nations_oil.json'))['names']
ids = [NN.index(n) + 1 for n in PLAYERS if n in NN]
miss = [n for n in PLAYERS if n not in NN]
if miss: print('not on the nations raster:', miss)
# fourth check (R5): the protected land is the nations' own land, drawn from the map's borders (nations.geojson), not
# the oil model's raster, which also gives each nation the sea and coast of its 370 km zone
def _poly_mask(names):
    G = json.load(open('../nations.geojson')); m = np.zeros((H, W), np.uint8)
    for f_ in G['features']:
        _nm = {f_['properties']['name'], f_['properties']['id']}
        _nm |= {n_.replace('â', 'a') for n_ in _nm}
        if not (_nm & names) and not ({n_.replace('-', ' ').replace('â', 'a') for n_ in names} & _nm): continue   # (fourth check R5)
        gm = f_['geometry']; polys = gm['coordinates'] if gm['type'] == 'MultiPolygon' else [gm['coordinates']]
        for poly in polys:
            for k_, ring in enumerate(poly):
                r = np.array(ring, float); px = np.round(np.stack([(r[:, 0] + 180)/360*W, (90 - r[:, 1])/180*H], 1)*8 - 4).astype(np.int32)
                cv2.fillPoly(m, [px], 0 if k_ else 1, shift=3)
    return m > 0
prot = _poly_mask(set(PLAYERS)) & land
prot = cv2.dilate(prot.astype(np.uint8), np.ones((5, 5), np.uint8)) > 0                    # and their borders
tav = _poly_mask({'Tavok'}) & land

# ---- Antargis: the land joined to the south pole (the old rule used every row south of 51.75 S)
lab, k = ndi.label(land)
south = np.unique(lab[-40:][lab[-40:] > 0])
ant = np.isin(lab, south) & (lat < -58)          # second check S12 (A3): land joined to the pole but north of 58 S is not Antargis
print('Antargis: %.1f million km2' % (area[ant].sum()/1e6))

# ---- smooth noise fields (fixed seed), so thresholds wander and no edge follows a parallel
rng = np.random.default_rng(22)
def nz(sc):
    z = ndi.gaussian_filter(rng.standard_normal((H//8, W//8)).astype(np.float32), sc, mode=('nearest', 'wrap'))
    z = z/z.std(); return cv2.resize(z, (W, H), interpolation=cv2.INTER_LINEAR)
N1, N2, N3 = nz(4), nz(6), nz(3)

ok = land & ~prot & ~ant
F = F0.copy()
done = {}
def change(mask, frm, to, rule):
    frm = [I[c] for c in ([frm] if isinstance(frm, str) else frm)]
    m = mask & ok & np.isin(F, frm)
    if isinstance(to, dict):
        for a, b in to.items():
            mm = m & (F == I[a]); F[mm] = I[b]; done[rule] = done.get(rule, 0) + float(area[mm].sum())
    else:
        F[m] = I[to]; done[rule] = done.get(rule, 0) + float(area[m].sum())

# third review W1: the rules A and I were applied once, to the map of 19 December, and their result is the map of
# record; they are not idempotent (applied again they move about 300,000 km2 more), so they run only when the input is
# the map of 19 December (IOAA_KOPPEN_FROM_19DEC=1); otherwise the map of record keeps them, and only the cleaning
# rules below act on it
if FROM_19DEC:
    # ---- A1-A3: Cfb / Cfc
    cur = cv2.imread('ocean_currents.png')[..., ::-1].astype(int)
    warm = (cur[..., 0] > 200) & (cur[..., 1] < 60) & (cur[..., 2] < 60)
    warm = cv2.resize(warm.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
    from geodist import geodist                                                           # km on the sphere (second check S12)
    dsea = geodist(~land, 1000.0)
    dwarm = geodist(warm, 1500.0)
    wf = np.clip(1 - dwarm/450, 0, 1)*np.clip(1 - dsea/225, 0, 1)                        # warm-current coast, 0-1
    lat_cfc = 57 - 6.0*wf - E/400 + 1.2*N1                                               # Cfc poleward of this latitude
    oceanic = np.isin(F, [I['Cfb'], I['Cfc']]) & (alat >= 46) & (E < 1500)
    change(oceanic & (alat >= lat_cfc), 'Cfb', 'Cfc', 'A1-A3 Cfb to Cfc')
    change(oceanic & (alat < lat_cfc - 0.5), 'Cfc', 'Cfb', 'A1-A3 Cfc to Cfb')

    # ---- A4: tree line falling with latitude
    zt = np.interp(alat, [0, 40, 55, 65, 75], [4000, 4000, 3000, 2000, 1000]) + 150*N2
    was_et_rule = (F == I['ET']) & (alat < 62) & (E > 2900)                                # ET made by the old height rule
    nonet = {**{c: c for c in []}}
    # below the new line: back to the class of the surrounding non-ET land
    below = was_et_rule & (E < zt - 100) & ok
    if below.any():
        other = (F != I['ET']) & (F != I['EF']) & land & (F >= 0)
        _, (iy, ix) = ndi.distance_transform_edt(~other, return_indices=True)
        nb = F[iy, ix]
        m = below; F[m] = nb[m]; done['A4 ET below the tree line'] = float(area[m].sum())
    above = (E > zt) & ok & ~np.isin(F, [I['ET'], I['EF']]) & (F >= 0)
    F[above] = I['ET']; done['A4 ET above the tree line'] = float(area[above].sum())

    # ---- A9: mediterranean highlands
    zds = 1700 + np.clip(35 - alat, 0, 10)*85 + 120*N3
    change((alat >= 25) & (E > zds) & (E <= zds + 900), ['Csa', 'Csb'], 'Dsb', 'A9 Cs to Dsb')
    change((alat >= 25) & (E > zds + 900), ['Csa', 'Csb', 'Csc'], 'Dsc', 'A9 Cs to Dsc')

    # ---- I1: D climates in the low subtropics
    lat_d = 33 - np.clip(E/1500, 0, 1)*8 + 1.0*N1
    D2C = {'Dfa': 'Cfa', 'Dfb': 'Cfb', 'Dfc': 'Cfb', 'Dfd': 'Cfb', 'Dsa': 'Csa', 'Dsb': 'Csb', 'Dsc': 'Csb', 'Dsd': 'Csb',
           'Dwa': 'Cwa', 'Dwb': 'Cwb', 'Dwc': 'Cwb', 'Dwd': 'Cwb'}
    change((alat < lat_d) & (E < 1500), list(D2C), D2C, 'I1 D to C')
    # ---- I2-I3: tropical land too far poleward
    lat_a = 27 + 1.0*N2
    change(alat > lat_a, ['Af', 'Am'], 'Cfa', 'I3 Af/Am to Cfa')
    change(alat > lat_a, 'Aw/As', 'Cwa', 'I3 Aw to Cwa')
    # ---- I4: mediterranean climates at the equator
    change((alat < 15 + 1.0*N3) & (E < 1000), ['Csa', 'Csb'], 'Aw/As', 'I4 Cs to As')
    # ---- I5: hot deserts on the equator
    change((alat < 8 + 0.8*N1) & (E < 1000), 'BSh', 'Aw/As', 'I5 BSh to Aw')
    change((alat < 8 + 0.8*N1) & (E < 1000), 'BWh', 'BSh', 'I5 BWh to BSh')
    # ---- I6/H5: subarctic forest in the high Arctic and on coasts against summer sea ice
    ice9 = np.load('ioaa_ice.npz')['med'][8].astype(np.float32)
    if ice9.max() > 1.5: ice9 = ice9/100
    icy = cv2.resize((ice9 >= 0.5).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
    icy &= ~land
    near_ice = geodist(icy, 200.0) < 30
    change((lat > 72 + 1.0*N2) | (near_ice & (lat > 60)), ['Dfc', 'Dfd'], 'ET', 'I6/H5 Dfc to ET')
    # ---- I7: hot deserts on high ground
    zk = 2000 + 150*N3
    change(E > zk, 'BWh', 'BWk', 'I7 BWh to BWk'); change(E > zk, 'BSh', 'BSk', 'I7 BSh to BSk')
    # ---- I8: warm-summer continental on high ground
    change(E > 3000 + 150*N1, ['Dfa', 'Dfb'], 'Dfc', 'I8 Dfa/Dfb to Dfc')

    # ---- specks of the changes take their surroundings
    chg = (F != F0) & land
    for _ in range(2):
        lab2, k2 = ndi.label(chg, structure=np.ones((3, 3)))
        sz = np.bincount(lab2.ravel()); small = (sz < 64); small[0] = False
        sm = small[lab2]
        F[sm] = F0[sm]; chg = (F != F0) & land

# second check (addendum): lone specks of 15 px or fewer against land of another zone (an island of one zone is not
# one) take the commonest class round them, outside the protected nations; old specks of the map of 19 December too
spk = 0
for _pass in range(2):
    for c in np.unique(F[land & (F >= 0)]):
        labc, nc = ndi.label(land & (F == c), structure=np.ones((3, 3)))
        if nc == 0: continue
        szc = np.bincount(labc.ravel()); cand = np.nonzero((szc <= 15) & (np.arange(len(szc)) > 0))[0]
        if len(cand) == 0: continue
        sl = ndi.find_objects(labc)
        for k in cand:
            y0, y1 = max(sl[k - 1][0].start - 1, 0), min(sl[k - 1][0].stop + 1, H)
            x0, x1 = max(sl[k - 1][1].start - 1, 0), min(sl[k - 1][1].stop + 1, W)
            m = labc[y0:y1, x0:x1] == k
            if (prot[y0:y1, x0:x1] & m).any(): continue
            ring = ndi.binary_dilation(m, structure=np.ones((3, 3))) & ~m
            nb = F[y0:y1, x0:x1][ring & land[y0:y1, x0:x1]]
            nb = nb[(nb >= 0) & (nb != c)]
            if len(nb) == 0: continue                                          # an island of one zone
            F[y0:y1, x0:x1][m] = np.bincount(nb).argmax(); spk += int(m.sum())
done['specks of 15 px or fewer'] = float(spk)*float(area[land].mean())
# third check A3: a class edge that runs along a parallel for 60 px or more (the wedge at 51.75 S, inherited from the map
# of 19 December) is given a wavy course, up to 6 px either side, outside the protected nations
wav = 0
_xx = np.arange(W)
_rw = ndi.gaussian_filter1d(np.random.default_rng(5123).standard_normal(W), 9, mode='wrap')   # review R10: an irregular
_sh = np.round(np.clip(_rw/np.abs(_rw).max()*7, -6, 6)).astype(int)                          # course, not a set wave
_sh[_sh == 0] = np.where(_rw[_sh == 0] >= 0, 1, -1)                                          # no straight piece left
_d = (F[1:] != F[:-1]) & land[1:] & land[:-1] & (F[1:] >= 0) & (F[:-1] >= 0)
for y in np.nonzero(_d.sum(1) >= 30)[0] + 1:   # review R10: from 30 px
    row = _d[y - 1].astype(np.int8); e = np.diff(np.concatenate([[0], row, [0]]))
    for x0, x1 in zip(np.nonzero(e == 1)[0], np.nonzero(e == -1)[0]):
        if x1 - x0 < 30: continue
        for x in range(x0, x1):
            k = _sh[x]
            up, dn = F[y - 1, x], F[y, x]
            rr = range(y, min(y + k, H)) if k > 0 else range(max(y + k, 0), y)
            for yy in rr:
                if prot[yy, x] or not land[yy, x]: continue
                nv = up if k > 0 else dn
                if F[yy, x] != nv: F[yy, x] = nv; wav += 1
done['edges along a parallel made wavy'] = float(wav)*float(area[land].mean())
# the owner, 24 December 2026: always the latest map. Tavok and the protected nations keep the classes of the latest
# map of record (the cls3.npy this run starts from, the published one), the rest follows the rules (review V6)
# review V7: the rules are checked before the protected land is set, so the asserts can fail
assert not ((F != F0) & tav).any(), 'a rule changed Tavok'
assert not ((F != F0) & prot).any(), 'a rule changed a protected nation'
F = np.where(prot | tav, REF, F)
chg = (F != F0) & land
pairs = {}
for a, b in zip(F0[chg].tolist(), F[chg].tolist()):
    pairs[(a, b)] = pairs.get((a, b), 0) + 1
tot = float(area[chg].sum())
rep = dict(changed_km2=tot, share_of_land=tot/float(area[land].sum()), by_rule={k: round(v) for k, v in done.items()},
           by_pair=sorted([[C[a][0], C[b][0], round(float(n)*float(area[chg].mean()))] for (a, b), n in pairs.items()], key=lambda r: -r[2])[:40],
           protected=PLAYERS)
np.save('cls3.npy', F)
# fourth review X9: the report of the rules of 19 December is kept; a run from the map of record writes its own report
json.dump(rep, open('koppen_revision2.json' if FROM_19DEC else 'koppen_record.json', 'w'), indent=1, ensure_ascii=False)
print('changed %.2f million km2 (%.1f %% of land)' % (tot/1e6, 100*rep['share_of_land']))
for k_, v in done.items(): print(' ', k_, round(v/1e3), 'thousand km2')
