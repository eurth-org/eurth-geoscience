"""IOAA Climate Atlas of Eurth, Plate 22: marine habitats and coral reefs (with the Ionian Geological Survey).

Modelled on NOAA Coral Reef Watch, the Allen Coral Atlas, the UNEP-WCMC Ocean Data Viewer (reefs, seagrass,
salt marsh, mangroves, kelp), the marine ecoregions of Spalding and others (2007) and the cumulative human
impact of Halpern and others (2008, 2019). Grid 4000 x 2000; reefs, kelp and mangroves at 8000 x 4000 (Plate 6).

- Coral reef zone, kelp forest zone and mangroves: Plate 6 (zones where they grow). Living reef area: 15 % of the
  reef zone, the share of the Earth's (about 250 000 km2 of reef in some 1.7 million km2 of shallow tropical shelf).
- Seagrass meadows: the inner shelf (to about 70 m on the grid of SIM 2026-25) within 20 km of the coast, sea of 6 to 31 C, outside reefs,
  kelp, large river mouths and sea ice. Salt marshes and tidal flats: coastal lowland (Plate 16) at 25 to 65 degrees
  in estuaries or with a spring tide of 2 m or more, outside mangroves; tidal flats where the spring range is 3 m or more (Plate 15).
- Cold-water coral and sponge grounds: continental slopes of 200 to 1,500 m (IGS SIM 2026-25) under seas of 4 to 20 C.
- Seamounts (SIM 2026-25); hydrothermal vent fields about one per 100 km of mid-ocean ridge (Beaulieu and others, 2013).
- Sea-ice habitat: months of ice (Plate 8b).  Pelagic productivity: net primary production (Plate 4c).
- Bleaching heat stress of 2026 (Coral Reef Watch): degree heating weeks from the 2026 sea-surface anomaly of
  Plate 12, the summer anomaly taken as 1.5 times the annual, over waters whose warmest month is 24 C or more.
- Coral species: an index of richness from the density of reef within about 800 km and the warmth of the sea,
  scaled to the Earth's richest reefs (about 600 species of hard coral, the Coral Triangle).
- Human pressure: people within 100 km of the coast (IGS SIM 2026-30), fishing catch (Plate 4c) and river
  discharge at the mouths (SIM 2026-27), on the ocean within 300 km of land, as a 0-1 index.
"""
import numpy as np, json, cv2
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
H, W = 2000, 4000
lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W))
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
up = lambda A, o=cv2.INTER_LINEAR: cv2.resize(np.nan_to_num(A.astype(np.float32)), (W, H), interpolation=o)
L8 = np.load('lv_new.npy') >= 1
LAND = L8[::2, ::2]; SEA = ~LAND
BI = np.load('ioaa_biome.npz')
dn8 = lambda M: cv2.resize(M.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA) >= 0.5
REEF = dn8(BI['reef']) & SEA; KELP = dn8(BI['kelp']) & SEA; MANG = dn8(BI['bio'] == 14) & LAND
PROT = dn8(BI['prot'])
SSTM = np.load('ioaa_sst.npz')['mon'].astype(np.float32)
SSTw = up(np.nanmax(SSTM, 0)); SSTc = up(np.nanmin(SSTM, 0)); SSTa = up(np.nanmean(SSTM, 0))
# fill the coast (the SST grid is coarser than the land mask)
def fill(A, valid):
    _, (iy, ix) = ndi.distance_transform_edt(~valid, return_indices=True); return A[iy, ix]
v = cv2.resize((~np.isnan(SSTM[0])).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
SSTw, SSTc, SSTa = fill(SSTw, v), fill(SSTc, v), fill(SSTa, v)
BZ = np.load('../bathy.npz'); DEP = BZ['depth'].astype(np.float32); GEO = BZ['geo']
SHELF = np.load('shelf.npy')[::2, ::2] & SEA
doff = geodist(~(SEA), 4000.0)                                           # km from the coast
dsea = geodist(~(LAND), 4000.0)                                          # km inland
ICEM = cv2.resize(np.load('ioaa_ice.npz')['icemon'].astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST)
SL = np.load('ioaa_sealevel.npz'); LECZ = SL['lecz']
TD = np.load('ioaa_tide.npz'); SPR = cv2.resize(np.nan_to_num(TD['spring']).astype(np.float32), (W, H), interpolation=cv2.INTER_NEAREST)
SPR = fill(SPR, cv2.resize(TD['wet'].astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0)
QA = np.load('../basins.npz')['qa'].astype(np.float32)
mouthQ = np.where(LAND & (dsea <= 10), QA, 0)
bigmouth = geodist(~(~(mouthQ > 3000)), 4000.0) < 80
# ---------------------------------------------------------------- habitats
SEAG = SEA & SHELF & (DEP <= 70) & (doff <= 20) & (SSTc >= -1) & (SSTw <= 31) & ~REEF & ~KELP & ~bigmouth & (ICEM == 0)
estuary = geodist(~(~(mouthQ > 500)), 4000.0) < 120
MARSH = LAND & (dsea <= 10) & LECZ & ~MANG & (estuary | (SPR >= 2.0))          # review A19: wherever mangroves do not grow (no latitude test)
TFLAT = LAND & (dsea <= 10) & LECZ & (SPR >= 3.0) & ~MANG
CWC = SEA & (GEO == 1) & (DEP <= 1500) & (SSTa >= 0) & (DEP >= np.where(SSTa > 20, 700, np.where(SSTa > 12, 450, 200)))   # review K7: the water at 200-1,500 m is cold under warm seas too
SMT = SEA & (GEO == 7)
SEAICE = SEA & (ICEM >= 1)
NPP = up(np.load('ioaa_deep.npz')['npp']); NPP = fill(NPP, cv2.resize((~np.isnan(np.load('ioaa_deep.npz')['npp'])).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0)
# class raster: 0 none/land, 1 reef, 2 kelp, 3 seagrass, 4 mangrove, 5 salt marsh / tidal flat, 6 cold-water coral, 7 seamount,
# 8 seasonal ice, 9 perennial ice, 10 other shelf, 11-13 open ocean by productivity
HAB = np.zeros((H, W), np.int8)
HAB[SEA] = np.where(NPP[SEA] < 90, 11, np.where(NPP[SEA] < 200, 12, 13))
HAB[SEA & SHELF] = 10
HAB[SEAICE & (ICEM < 11)] = 8; HAB[SEA & (ICEM >= 11)] = 9
HAB[SMT] = 7; HAB[CWC] = 6
HAB[MARSH | TFLAT] = 5; HAB[MANG] = 4; HAB[SEAG] = 3; HAB[KELP] = 2; HAB[REEF] = 1
HABN = ['Coral reef zone', 'Kelp forest zone', 'Seagrass meadows', 'Mangroves', 'Salt marshes and tidal flats', 'Cold-water coral and sponge grounds',
        'Seamounts', 'Seasonal sea ice', 'Perennial sea ice', 'Other continental shelf', 'Open ocean, low productivity', 'Open ocean, moderate productivity',
        'Open ocean, high productivity']
hab_km2 = [float(area[HAB == k].sum()) for k in range(1, 14)]
# vents along the ridges
BJ = json.load(open('../bathy.json'))
VENTS = []; ridge_km = 0.0
for f in BJ['features']:
    if f['kind'] != 'Mid-ocean ridge': continue
    pts = np.array(f['pts']); ridge_km += f['length']
    seg = np.r_[0, np.cumsum(np.hypot(np.diff(pts[:, 0])*np.cos(np.radians(90 - pts[1:, 1]*180/H))*10, np.diff(pts[:, 1])*10))]
    for s in np.arange(300, seg[-1], 700):
        k = int(np.searchsorted(seg, s)); k = min(k, len(pts) - 1)
        VENTS.append(dict(x=float(pts[k, 0]), y=float(pts[k, 1]), ridge=f['name']))
n_vents = int(round(ridge_km/100))
# ---------------------------------------------------------------- bleaching 2026
SSTA26 = fill(up(np.load('ioaa_soc.npz')['ssta']), cv2.resize((~np.isnan(np.load('ioaa_soc.npz')['ssta'])).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0)
HOT = 1.5*SSTA26 - 0.3                                                     # hotspot: warm-season anomaly over the climatology
DHW = 12*np.clip(HOT - 1.0, 0, None)                                        # review K8: only hotspots of 1 C or more accumulate (NOAA Coral Reef Watch)
CORALW = SEA & (SSTw >= 24)
BL = np.where(~CORALW, -1, np.select([DHW >= 12, DHW >= 8, DHW >= 4, DHW >= 1, HOT > -0.2], [5, 4, 3, 2, 1], 0)).astype(np.int8)
BLN = ['No stress', 'Watch', 'Warning', 'Alert level 1', 'Alert level 2', 'Alert level 3 or more']
reef_alert = float(area[REEF & (BL >= 3)].sum()/area[REEF].sum())
# ---------------------------------------------------------------- coral species
r1 = cv2.resize(REEF.astype(np.float32), (1000, 500), interpolation=cv2.INTER_AREA)
dens = cv2.GaussianBlur(np.pad(r1, ((0, 0), (200, 200)), mode='wrap'), (0, 0), 20)[:, 200:-200]
dens = cv2.resize(dens, (W, H), interpolation=cv2.INTER_LINEAR)
tf = np.clip((SSTa - 20)/6, 0, 1)*np.clip((31 - SSTw)/2, 0, 1)
RICH = 600*(dens/max(dens[SEA].max(), 1e-6))**0.55*tf
RICH = np.where(SEA & (SSTc >= 16) & (doff <= 800), RICH, np.nan)
# ---------------------------------------------------------------- human pressure
DENS = np.load('../landcover.npz')['density'].astype(np.float32)
POP = np.where(LAND, DENS*area, 0)
def blur_wrap(A, s):
    p = int(4*s); return cv2.GaussianBlur(np.pad(A, ((0, 0), (p, p)), mode='wrap'), (0, 0), s)[:, p:-p]
P100 = blur_wrap(POP, 5)*(2*np.pi*25)                                                # people within about 100 km
CATCH = fill(up(np.load('ioaa_deep.npz')['catch']), cv2.resize((~np.isnan(np.load('ioaa_deep.npz')['catch'])).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0)
RIVQ = blur_wrap(mouthQ, 8)*(2*np.pi*64)
coastal = SEA & (doff <= 300)
def nrm(A):
    a = np.log1p(np.clip(A, 0, None)); hi = np.percentile(a[coastal], 99); return np.clip(a/hi, 0, 1)
IMP = np.where(coastal, 0.45*nrm(P100) + 0.35*nrm(CATCH) + 0.20*nrm(RIVQ), np.nan)
IMP = np.where(coastal, blur_wrap(np.nan_to_num(IMP), 2)/np.maximum(blur_wrap(coastal.astype(np.float32), 2), 1e-3), np.nan)
IB = [0.2, 0.35, 0.5, 0.65]
# ---------------------------------------------------------------- nations (sea to the nearest nation's coast, 370 km)
NAT = np.load('../nations.npy').astype(np.int16); NATN = json.load(open('../nations_oil.json'))['names']
landnat = LAND & (NAT > 0)
dist_n, (iy, ix) = ndi.distance_transform_edt(~landnat, return_indices=True)
NATS = np.where(LAND, NAT, np.where(dist_n*10 <= 370, NAT[iy, ix], 0))
NT = []
for i, nm in enumerate(NATN, 1):
    m = NATS == i
    if not m.any(): continue
    d = dict(name=nm, reef=float(area[m & REEF].sum()), kelp=float(area[m & KELP].sum()), seagrass=float(area[m & SEAG].sum()),
             mangrove=float(area[m & MANG].sum()), marsh=float(area[m & (MARSH | TFLAT)].sum()), shelf=float(area[m & SHELF].sum()))
    d['alert'] = float(area[m & REEF & (BL >= 3)].sum()/d['reef']) if d['reef'] > 0 else None
    d['impact'] = float(np.nanmean(IMP[m & coastal])) if (m & coastal).any() else None
    d['species'] = float(np.nanmax(np.where(m & REEF, RICH, np.nan))) if (m & REEF).any() else None
    d['total'] = d['reef'] + d['kelp'] + d['seagrass'] + d['mangrove'] + d['marsh']
    if d['total'] > 0: NT.append(d)
NT.sort(key=lambda d: -d['reef'])
# ---------------------------------------------------------------- reef systems
GN = json.load(open('../geo_names_2026.json'))['labels']
SEAS = [g for g in GN if g['kind'] in ('sea', 'ocean')]
PRO = json.load(open('protected_lore.json'))['reefs']
lab, n = ndi.label(ndi.binary_dilation(REEF, iterations=1), structure=np.ones((3, 3)))   # review K7: reefs within about 30 km joined, as the note says
lab = np.where(REEF, lab, 0)
for y in np.nonzero((lab[:, 0] > 0) & (lab[:, -1] > 0))[0]:            # review C: both ends painted (not a bitwise AND of labels)
    a_, b_ = lab[y, 0], lab[y, -1]
    if a_ and b_ and a_ != b_: lab[lab == b_] = a_
ids, cnt = np.unique(lab[lab > 0], return_counts=True)
sz = ndi.sum(area, lab, ids)
def wd(a, b): d = abs(a - b); return min(d, W - d)
_, (_ry, _rx) = ndi.distance_transform_edt(~np.isfinite(RICH), return_indices=True); RICH_F = RICH[_ry, _rx]   # a small system in cooler water takes the nearest richness
SYS = []
pick = list(ids[np.argsort(-sz)][:16])
for r in PRO:
    w_ = lab[int(r['y']/2) - 12:int(r['y']/2) + 13, int(r['x']/2) - 12:int(r['x']/2) + 13]
    if w_.max() > 0 and int(np.bincount(w_[w_ > 0]).argmax()) not in pick: pick.append(int(np.bincount(w_[w_ > 0]).argmax()))
for k in pick:
    m = lab == k; ys, xs = np.nonzero(m)
    ang = xs/W*2*np.pi; cx = (np.arctan2(np.sin(ang).mean(), np.cos(ang).mean())/(2*np.pi)*W) % W; cy = ys.mean()
    dxs = ((xs - cx + W/2) % W - W/2)*np.cos(np.radians(lat[ys]))*10; dys = (ys - cy)*10
    length = float(np.hypot(dxs.max() - dxs.min(), dys.max() - dys.min()))
    name = None; canon = False
    for r in PRO:
        if ((np.abs(xs - r['x']/2) < 12) & (np.abs(ys - r['y']/2) < 12)).any(): name = r['name']; canon = True
    if name is None:
        g = min(SEAS, key=lambda g: wd(g['x'], cx)**2 + (g['y'] - cy)**2)
        name = (g['name'].replace(' Ocean', '') + ' reefs') if wd(g['x'], cx)**2 + (g['y'] - cy)**2 < 450**2 else None
    nb = np.bincount(NATS[m].ravel(), minlength=len(NATN) + 1); nb[0] = 0
    nats = [NATN[j - 1] for j in np.argsort(-nb)[:3] if nb[j] > 0.1*nb.sum()]
    if name is None: name = (nats[0] + ' reefs') if nats else 'Unnamed reefs'
    SYS.append(dict(name=name, canon=canon, x=float(cx), y=float(cy), zone=float(sz[list(ids).index(k)]), length=length, nations=nats,
                    species=float(np.nanmax(RICH[m])) if np.isfinite(RICH[m]).any() else float(RICH_F[m].max()), alert=float(area[m & (BL >= 3)].sum()/area[m].sum())))
from collections import Counter
c_ = Counter(s['name'] for s in SYS)
for nm_, c in c_.items():
    if c > 1:
        for i, s in enumerate([s for s in SYS if s['name'] == nm_]):
            s['name'] = f"{['Northern', 'Southern', 'Eastern', 'Western', 'Central', 'Outer'][i]} {nm_}" if False else nm_ + ' ' + ['I', 'II', 'III', 'IV', 'V', 'VI'][i]
P6 = json.load(open('ioaa_biome.json'))['stats']                                          # totals at the full resolution of Plate 6
hab_km2[0], hab_km2[1], hab_km2[3] = P6['reef_zone_km2'], P6['kelp_zone_km2'], P6['mangrove_km2']
TOT = dict(hab_names=HABN, hab_km2=hab_km2, reef_zone=P6['reef_zone_km2'], reef_live=0.15*P6['reef_zone_km2'],
           kelp=P6['kelp_zone_km2'], seagrass=float(area[SEAG].sum()), mangrove=P6['mangrove_km2'], marsh=float(area[MARSH].sum()),
           tflat=float(area[TFLAT].sum()), cwc=float(area[CWC].sum()), ridge_km=ridge_km, vents=n_vents, reef_alert=reef_alert,
           bl_names=BLN, bl_km2=[float(area[BL == k].sum()) for k in range(6)], reef_bl=[float(area[REEF & (BL == k)].sum()) for k in range(6)],
           rich_max=float(np.nanmax(RICH)), npp_mean=float((NPP*area)[SEA].sum()/area[SEA].sum()),
           imp_bounds=IB, imp_km2=[float(area[coastal & (np.digitize(np.nan_to_num(IMP), IB) == k)].sum()) for k in range(5)],
           prot_km2=float(area[PROT].sum()))
np.savez_compressed('ioaa_marine.npz', hab=HAB, bl=BL, dhw=DHW.astype(np.float16), rich=RICH.astype(np.float16), imp=IMP.astype(np.float16), npp=NPP.astype(np.float16))
json.dump(dict(total=TOT, nations=NT, systems=SYS, vents=VENTS), open('ioaa_marine.json', 'w'), indent=1, ensure_ascii=False)
print('reef alert share', round(reef_alert, 3)); print({k: (round(v) if isinstance(v, float) else v) for k, v in TOT.items() if not isinstance(v, list)})
print([(nm, round(a/1e3)) for nm, a in zip(HABN, hab_km2)])
print('bleach reef shares', [round(a/max(TOT['reef_zone'], 1), 2) for a in TOT['reef_bl']])
for s in SYS[:12]: print(s['name'], round(s['zone']/1e3), round(s['length']), s['nations'], round(s['species']), round(s['alert'], 2))
for d in NT[:14]: print(d['name'], round(d['reef']/1e3), round(d['kelp']/1e3), round(d['seagrass']/1e3), round(d['mangrove']/1e3), d['alert'] and round(d['alert'], 2), d['impact'] and round(d['impact'], 2))
