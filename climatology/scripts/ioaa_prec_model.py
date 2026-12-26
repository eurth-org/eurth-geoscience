"""IOAA Climate Atlas of Eurth, Plate 2a: annual total precipitation, 1991-2020 normals.

1. Physical first guess (January and July, averaged):
   sea:  rain of the ITCZ (Plate 3a) and of the storm tracks (Eady growth rate, Plate 3c), suppressed under the
         subtropical highs (Plate 3a), more over warm seas (SST, Plate 4a);
   land: the same sources times the moisture carried inland by the wind of Plate 3b (semi-Lagrangian transport from
         the sea, e-folding 1800 km, rained out by ascent over the relief), more on windward slopes, less in their lee;
   Clausius-Clapeyron factor of the temperature of Plate 1 (cold air holds little water); storm tracks stronger and
   nearer the equator in winter; windward coasts in the storm tracks get more frontal rain.
2. Consistency with the Koppen map of Eurth (cls3.npy, the lore map): the Koppen dryness threshold
   Pth = 20 T + 280 (summer rain), + 140 (even) or + 0 (winter rain) mm must hold: BW below Pth/2, BS between Pth/2
   and Pth, all other classes above Pth; tropical rainforest (Af) from a soft floor of 1500 mm, monsoon (Am) 1300 (review G1), savanna (Aw)
   700-2200 mm; ice caps (EF) at most 300 mm.
3. Means scaled to the Earth's (GPCP: about 1000 mm a year over the globe, 770 over land) + 2 % for Eurth's 0.9 C
   warmer climate.
Also the aridity index P/PET (UNEP 1992), PET by Thornthwaite (1948) from the monthly temperatures of Plate 1.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2, os, re
from scipy import ndimage as ndi

def opn(f): return f if os.path.exists(f) else '../' + f
T = np.load('ioaa_t.npz'); MON = T['mon'].astype(np.float32); _, H, W = MON.shape
TANN = MON.mean(0)
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
SEA = ~LAND
K = kmap(W, H)
# land without a class in the source map (lakes, its legend box) takes the nearest class, as in Plate 5a
_, (_iy, _ix) = ndi.distance_transform_edt(~(K >= 0), return_indices=True); K = np.where(LAND & (K < 0), K[_iy, _ix], K)
ELV = np.where(LAND, cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA), 0)
km = 180.0/H*111.2
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
SLP = np.load('ioaa_slp.npz'); UP = np.load('ioaa_upper.npz'); WD = np.load('ioaa_wind.npz'); SD = np.load('ioaa_sst.npz')
SST = np.nan_to_num(SD['ann'].astype(float), nan=np.nan)
SSTf = np.where(np.isfinite(SST), SST, sm(np.nan_to_num(SST, nan=10), 1))
# ---------------------------------------------------------------- moisture transport over land
dx = 2*np.pi*6371e3/W*cw; dy = np.pi*6371e3/H
STEP = 100e3
def transport(u, v, n_iter=45, L=1800e3, hscale=2200.0):
    s = np.hypot(u, v) + 1e-6
    ex, ey = u/s, v/s
    ii, jj = np.mgrid[0:H, 0:W].astype(np.float32)
    # upwind point 100 km away
    uj = (jj - ex*STEP/dx).astype(np.float32) % W
    ui = np.clip(ii + ey*STEP/dy, 0, H - 1).astype(np.float32)
    hs = sm(ELV, 2)
    hu = cv2.remap(hs.astype(np.float32), uj, ui, cv2.INTER_LINEAR, borderMode=cv2.BORDER_WRAP)
    climb = np.maximum(hs - hu, 0)
    decay = np.exp(-STEP/L)*np.exp(-climb/hscale)
    Q = SEA.astype(np.float32)
    for _ in range(n_iter):
        Qu = cv2.remap(Q, uj, ui, cv2.INTER_LINEAR, borderMode=cv2.BORDER_WRAP)
        Q = np.where(SEA, 1.0, Qu*decay).astype(np.float32)
    lift = np.clip((hs - hu)/600.0, -1, 1.5)                                 # windward ascent (+), lee descent (-)
    return Q, lift
QJ, LJ = transport(WD['uj'], WD['vj']); QU, LU = transport(WD['uu'], WD['vu'])
# windward coasts: moisture fraction with a short e-folding (300 km) is about 1 on coasts facing the wind and 0 on lee coasts
QcJ, _ = transport(WD['uj'], WD['vj'], n_iter=12, L=300e3); QcU, _ = transport(WD['uu'], WD['vu'], n_iter=12, L=300e3)
# ---------------------------------------------------------------- sources
def gauss(x, w): return np.exp(-(x/w)**2)
# the ITCZ moves between its January and July positions through the year: the half-year around each month is used
_ij, _iu = SLP['itcz_jan'].astype(float)[None, :], SLP['itcz_jul'].astype(float)[None, :]
# (the ITCZ is smoothed and wanders in ioaa_slp_model.py, third review W7)
def itc_half(start):
    acc = 0
    for m in range(6):
        ph = np.cos(np.pi*((start + m) % 12)/6.0)                         # 1 in January, -1 in July
        acc = acc + gauss(LAT - ((_ij + _iu)/2 + ph*(_ij - _iu)/2), 5.0)
    return acc/6.0*1.6
itJ, itU = itc_half(10), itc_half(4)                                      # November-April and May-October
# third review W13: soft limits and no step at 27 degrees or at the equator, so the subtropical dry belts draw no rain
# edges along parallels
_sc = lambda x, c: c*np.tanh(np.maximum(x, 0)/c)
hsJ = _sc((sm(SLP['jan'].astype(float), 8) - 1013)/7.0, 1.5); hsU = _sc((sm(SLP['jul'].astype(float), 8) - 1013)/7.0, 1.5)
# subsidence dries the air under the subtropical highs (about 15-35 degrees); poleward of them, high pressure is the
# equatorward flank of the westerlies and does not stop the frontal rain (Valdivia, the west coast of New Zealand)
_wsub = np.exp(-((np.abs(LAT) - 27)/9.0)**2)
_eq27 = 1/(1 + np.exp((np.abs(LAT) - 27)/2.0))
hsJ, hsU = hsJ*np.maximum(_wsub, _eq27), hsU*np.maximum(_wsub, _eq27)
stJ = _sc((UP['ej'].astype(float) - 0.3)/0.9, 1.2); stU = _sc((UP['eu'].astype(float) - 0.3)/0.9, 1.2)
# the storm tracks of the Earth are stronger in winter (about +25 %) and lie farther from the pole (about 3 degrees):
# the Eady index of Plate 3c, from monthly-mean thermal winds, shows little of this, so it is added here. In January
# both hemispheres' tracks lie farther south (northern winter, southern summer), in July farther north.
_wn = np.tanh(LAT/3.0)
_sh = int(round(3.0/(180.0/H)))
stJ = np.roll(stJ, _sh, 0)*(1 + 0.25*_wn); stU = np.roll(stU, -_sh, 0)*(1 - 0.25*_wn)
MON_ = WD['monsoon'].astype(float)
warm = np.clip((SSTf - 18)/10.0, 0, 1.2)
def source(it, hs_, st_, mon_w):
    return 420 + 1300*it*(0.4 + 0.6*warm) + 1100*st_ + 700*mon_w - 520*hs_*(1 - np.clip(it, 0, 1))
_sn = 0.5 + 0.5*np.tanh(LAT/2.0)
PJ0 = source(itJ, hsJ, stJ, MON_*(1 - _sn)); PU0 = source(itU, hsU, stU, MON_*_sn)
cc = np.clip(np.exp(0.055*(np.where(LAND, TANN, SSTf) - 15)), np.where(LAND, 0.08, 0.40), 1.6)    # Clausius-Clapeyron (the sea never dries out)
def land(P0, Q, lift, Qc=0.0, st_=0.0):
    # windward coasts in the storm tracks get the frontal rain lifted by the coast and its hills (Earth: 1,500-3,000 mm
    # on exposed oceanic coasts in the westerlies)
    return P0*(0.15 + 0.85*Q)*(1 + 0.9*np.clip(lift, 0, None) + 0.45*np.clip(lift, None, 0))*(1 + 2.2*np.clip(st_, 0, 1.2)*Qc)
P = np.where(SEA, (PJ0 + PU0)/2, (land(PJ0, QJ, LJ, QcJ, stJ) + land(PU0, QU, LU, QcU, stU))/2)*cc
P = np.maximum(sm(P, 2), 25)
# ---------------------------------------------------------------- Koppen consistency
code = {i: c for i, c in enumerate(['Af', 'Am', 'Aw', 'BWh', 'BSh', 'BWk', 'BSk', 'Cfa', 'Cfb', 'Cfc', 'Csa', 'Csb', 'Csc', 'Cwa', 'Cwb', 'Cwc',
                                    'Dfa', 'Dfb', 'Dfc', 'Dfd', 'Dsa', 'Dsb', 'Dsc', 'Dsd', 'Dwa', 'Dwb', 'Dwc', 'Dwd', 'ET', 'EF'])}
Kc = np.where(LAND, K, -1)
summer = np.isin(Kc, [1, 2, 13, 14, 15, 24, 25, 26, 27])
winter = np.isin(Kc, [10, 11, 12, 20, 21, 22, 23])
# review A6: the hot dry classes take the summer-rain threshold gradually between 20 and 30 degrees (not at exactly 25)
sw = np.where(np.isin(Kc, [3, 4]), np.clip((30 - np.abs(LAT))/10, 0, 1), summer.astype(float))
PTH = 20*TANN + 140 + 140*sw - 140*winter
PTH = np.maximum(PTH, 60)
_QN = ndi.gaussian_filter(np.random.default_rng(4711).standard_normal(LAND.shape).astype(np.float32), 6, mode='wrap')
_QN = _QN/_QN.std()
# fourth check U1: inside each remapped class the new distribution is reached over about 60 km from the class's edge,
# so the rain does not step where the class meets its neighbour
def _inner(sel):
    # review V1: only an edge against other land counts (the coast is no class edge), and the blend is 2 cells wide
    d = cv2.distanceTransform((sel | ~LAND).astype(np.uint8), cv2.DIST_L2, 3)
    t = np.clip((d - 0.5)/2.0, 0, 1); return t*t*(3 - 2*t)
_BW = {c: _inner(m) for c, m in (('af', Kc == 0), ('am', Kc == 1), ('cs', Kc == 10),
                                  ('dc', np.isin(Kc, [18, 19, 22, 23, 26, 27])), ('et', Kc == 28), ('csb', Kc == 11),
                                  ('csc', Kc == 12), ('aw', Kc == 2))}
def koppen(P):
    Q = P.copy()
    BW = np.isin(Kc, [3, 5]); BS = np.isin(Kc, [4, 6]); B = BW | BS
    r = Q/np.maximum(PTH, 1)                                               # the physical guess keeps its rank within the class
    Q = np.where(BW, np.maximum(PTH*0.48*np.clip(r/1.6, 0.04, 1), 10), Q)
    Q = np.where(BS, PTH*(0.52 + 0.46*np.clip(r/2.2, 0, 1)), Q)
    nonB = LAND & ~B & (Kc >= 0)
    # review G5: narrower gaps at the class thresholds
    Q = np.where(nonB, np.maximum(Q, 1.02*PTH), Q)
    # review G1, G3: soft floors (sqrt(Q^2 + F^2)) instead of hard ones, so no class piles up on its minimum:
    # rainforest from 1,500 mm (mostly 2,000-3,500), monsoon from 1,300, cold humid forest from 250, tundra from 120
    # second check S7: a cell under its floor F is lifted into 0.65-1 F in proportion (its rank kept), not onto F, so
    # no class gathers in the band above its floor
    # third check T4: the floors still made each class gather in the band its limit sent it to (the rain model under
    # them gives the rainforest too little and Csa too much). Within Af, Am, Csa and the cold humid forest the cells now
    # keep their rank and take the class's Earth distribution (log-linear between the 5, 50 and 95 % quantiles), so the
    # class has its Earth range and its own geography, and no band gathers
    def qmap(Q, sel, q5, q50, q95, bw=None, top=None):
        top = top or 1.25*q95
        v = Q[sel]
        if v.size < 10: return Q
        # review R1: cells of equal rain (the 15 and 25 mm floors) were ranked by their place in the array, in rows, and
        # came out in stripes along the parallels; ties are now broken by a smooth noise field, with no direction
        v = np.log(np.maximum(v, 1)) + 0.002*_QN[sel]                               # V13: a tie-break, not a reordering of near values
        u = (np.argsort(np.argsort(v)) + 0.5)/v.size
        z = np.interp(u, [0, 0.05, 0.5, 0.95, 1], np.log([0.85*q5, q5, q50, q95, top]))
        if bw is not None:
            # third review W3: no clip (it piled the edge cells on the bound); a cell whose own value lies outside the
            # class's range is drawn the more toward its rank's value the farther outside it lies
            zr = np.log(np.maximum(Q[sel], 1)); lo_, hi_ = np.log(0.85*q5), np.log(top)
            out_ = np.clip(np.maximum(lo_ - zr, zr - hi_)/0.4, 0, 1)
            w_ = np.maximum(bw[sel], out_)
            z = zr + w_*(z - zr)
        Q = Q.copy(); Q[sel] = np.exp(z); return Q
    Q = qmap(Q, Kc == 0, 1750, 2500, 4000, _BW['af'])                                 # Af: from 1,500, mostly 2,000-3,500
    Q = qmap(Q, Kc == 1, 1500, 2200, 3600, _BW['am'])
    Q = np.where((Kc == 1) & (Q < 1150), 1060 + 90*np.exp((Q - 1150)/90), Q)   # V2, W3: a soft floor at 1,060 mm (no month rule can make Am under ~1,000)
    Q = qmap(Q, np.isin(Kc, [18, 19, 22, 23, 26, 27]), 270, 450, 850, _BW['dc'])      # cold humid forest: from 250 mm
    # fourth review X7: the tundra, Aw, Csb and Csc take their Earth ranges by rank too, in place of a soft floor at 120 mm
    # (27 % of ET in one 50 mm bin), the clip at 700-2,200 mm (16 % of Aw on the ceiling) and the soft cap
    Q = qmap(Q, Kc == 28, 120, 280, 700, _BW['et'])                                 # ET
    # review G2: mediterranean rain has a soft ceiling (Earth: Csa mostly 350-800 mm, over 1,000 only on a few steep
    # coasts; Csb up to about 2,000 on west coasts); Csa runs smoothly toward 950 mm above 600 (second check S7)
    cap = lambda Q, C: Q/(1 + (Q/C)**4)**0.25
    # (fourth review X1: the spread above the dryness threshold is done once, by rank, in Plate 2b's model)
    Q = np.where(Kc == 10, np.maximum(qmap(Q, Kc == 10, 340, 560, 950, _BW['cs']), 1.02*PTH), Q)
    Q = np.where(Kc == 11, np.maximum(qmap(Q, Kc == 11, 450, 800, 1700, _BW['csb']), 1.02*PTH), Q)
    Q = np.where(Kc == 12, np.maximum(qmap(Q, Kc == 12, 380, 750, 1500, _BW['csc']), 1.02*PTH), Q)
    # fifth review Y2: Aw needs a month drier than 100 - P/25, which no month can be from 2,500 mm on: the class ends at
    # 2,250 mm (a limit of 10 mm), approached softly above 2,000 by the cells near its edges
    Q = np.where(Kc == 2, np.maximum(qmap(Q, Kc == 2, 750, 1250, 1900, _BW['aw'], top=2200), 1.02*PTH), Q)
    Q = np.where((Kc == 2) & (Q > 2000), 2000 + 250*(1 - np.exp(-(Q - 2000)/250)), Q)
    Q = np.where(Kc == 29, np.minimum(Q, 300), Q)
    return Q
# scale toward the Earth's means (+2 % for the warmer climate), then enforce the classes; repeat
TG, TL = 1000*1.02, 770*1.02
# fourth review X6: over the open ocean the rain was a function of latitude for tens of degrees (edges of 1,120 px along
# 47.5 S, 580 px along 24.5 S); the Earth's ocean rain varies along the parallels with the sea surface and the storm
# tracks: a smooth field of about +-6 % is laid on the sea, fading out toward the coasts
_rz = ndi.gaussian_filter(np.random.default_rng(476).standard_normal(P.shape).astype(np.float32), (P.shape[0]/90, P.shape[1]/90), mode=('nearest', 'wrap'))
_rz = _rz/max(float(_rz.std()), 1e-6)
from geodist import geodist
_sea_w = np.clip(geodist(LAND, 400.0)/300.0, 0, 1)
P = np.where(LAND, P, P*(1 + 0.06*np.clip(_rz, -2.5, 2.5)*_sea_w))
for it in range(6):
    Pk = koppen(P)
    gl = float((Pk*area).sum()/area.sum()); ll = float((Pk*area)[LAND].sum()/area[LAND].sum())
    lo = float((Pk*area)[SEA].sum()/area[SEA].sum())
    so = (TG*area.sum() - TL*area[LAND].sum())/area[SEA].sum()/lo
    P = np.where(LAND, P*(TL/ll)**0.8, P*so)
P = np.where(LAND, koppen(np.maximum(sm(P, 1), 15)), P)            # the class rules once (the soft floors are not idempotent)
# ---------------------------------------------------------------- PET (Thornthwaite) and aridity
from tavok_lock import lock
P = lock(P.astype(np.float32), 'p_ann')                                 # Tavok's rain is lore (AGENTS.md rule 1; here so that Plate 2b's rerun of this tail keeps it too)
Tm = np.maximum(MON, 0)
I = ((Tm/5.0)**1.514).sum(0); a = 6.75e-7*I**3 - 7.71e-5*I**2 + 1.792e-2*I + 0.49239
days = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]); doy = np.cumsum(days) - days/2
PET = np.zeros((H, W))
phi = np.radians(LAT)
for m in range(12):
    dec = 0.409*np.sin(2*np.pi*doy[m]/365 - 1.39)
    ws = np.arccos(np.clip(-np.tan(phi)*np.tan(dec), -1, 1)); N = 24/np.pi*ws
    pe = np.where(Tm[m] > 0, 16*(10*Tm[m]/np.maximum(I, 1e-3))**a, 0)
    pe = np.where(MON[m] > 26.5, -415.85 + 32.24*MON[m] - 0.43*MON[m]**2, pe)
    PET += pe*(N/12)*(days[m]/30)
AI = np.where(LAND, P/np.maximum(PET, 1), np.nan)
ARC = np.full((H, W), -1, np.int8)
for k, (a_, b_) in enumerate(((0, 0.05), (0.05, 0.2), (0.2, 0.5), (0.5, 0.65), (0.65, 99))): ARC[LAND & (AI >= a_) & (AI < b_)] = k
ARC[LAND & (((TANN < -5) & (PET < 300)) | (Kc == 29) | (LAT < -60))] = 5     # cold and ice: not classified (UNEP)
# ---------------------------------------------------------------- statistics
def mean(F, m): return float((F*area)[m].sum()/area[m].sum())
P_land_vol = float((P*area)[LAND].sum()*1e-3*1e6/1e9)                        # km3 per year (mm x km2)
iw = np.unravel_index(np.argmax(np.where(LAND, P, 0)), P.shape); idr = np.unravel_index(np.argmin(np.where(LAND & (Kc != 29), P, 1e9)), P.shape)
dry = LAND & (ARC >= 0) & (ARC <= 3)
cls_share = {n: 100*float(area[LAND & (ARC == k)].sum()/area[LAND].sum()) for k, n in enumerate(['hyper-arid', 'arid', 'semi-arid', 'dry sub-humid', 'humid', 'cold'])}
viol = 0
B = np.isin(Kc, [3, 4, 5, 6])
viol += int((LAND & ~B & (Kc >= 0) & (P < PTH)).sum()) + int((np.isin(Kc, [3, 5]) & (P > 0.5*PTH)).sum())
st = dict(glob=mean(P, np.ones_like(LAND)), land=mean(P, LAND), ocean=mean(P, SEA), land_km3=P_land_vol,
          wettest=float(P[iw]), wettest_at=[float(lat[iw[0]]), float(lon[iw[1]])], driest=float(P[idr]), driest_at=[float(lat[idr[0]]), float(lon[idr[1]])],
          drylands_pct=100*float(area[dry].sum()/area[LAND].sum()), aridity_shares=cls_share, koppen_violations=viol,
          pet_land=mean(PET, LAND))
zl = lambda F, m: [float(F[r][m[r]].mean()) if m[r].sum() > 10 else None for r in range(0, H, 5)]
np.savez_compressed('ioaa_prec.npz', ann=P.astype(np.float32), pet=PET.astype(np.float32), ai=AI.astype(np.float32), arc=ARC, pth=PTH.astype(np.float32))
json.dump(dict(stats=st, zonal=dict(lat=lat[::5].tolist(), land=zl(P, LAND), ocean=zl(P, SEA), all=[float(v) for v in P[::5].mean(1)])),
          open('ioaa_prec.json', 'w'), indent=1)
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in st.items()})
