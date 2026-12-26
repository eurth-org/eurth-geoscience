"""IOAA Climate Atlas of Eurth, Plate 2b: seasonality of precipitation (monthly precipitation, 1991-2020 normals).

1. Physical monthly guess, as for Plate 2a but month by month: the ITCZ between its January and July positions,
   pressure, storm tracks, moisture transport and winds interpolated between January and July, monsoon rain in
   the summer half-year, Clausius-Clapeyron factor of the monthly temperature of Plate 1.
2. Its first annual harmonic gives the month of the rainy peak and the concentration k of a regime curve
   w(m) = exp(k cos(2 pi (m - peak)/12)), normalised to the annual total of Plate 2a.
3. The curve is made consistent with the Koppen map of Eurth (cls3.npy) by moving k to the nearest value that
   satisfies the class: Af all months >= 60 mm; Am driest month < 60 and >= 100 - P/25; Aw driest month below both;
   Cs, Ds rainy peak in winter, driest summer month < 40 mm and < 1/3 of the wettest winter month; Cw, Dw peak in
   summer, wettest summer month >= 10 x driest winter month; Cf, Df neither of these two, with the peak in winter on
   coasts facing the westerlies (35-65 degrees).
4. The Koppen dryness threshold is checked again with the monthly regime (summer or winter rain from the >= 70 %
   shares, as in Plate 5a) and the annual totals are scaled where needed; Plate 2a is updated with them.
Seasonality index of Walsh and Lawler (1981): SI = (1/R) sum |x_m - R/12|.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2
from scipy import ndimage as ndi

T = np.load('ioaa_t.npz'); MON = T['mon'].astype(np.float32); _, H, W = MON.shape
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
SEA = ~LAND
K = kmap(W, H)
# land without a class in the source map (lakes, its legend box) takes the nearest class, as in Plate 5a
_, (_iy, _ix) = ndi.distance_transform_edt(~(K >= 0), return_indices=True); K = np.where(LAND & (K < 0), K[_iy, _ix], K)
Kc = np.where(LAND, K, -1)
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
PA = np.load('ioaa_prec.npz')['ann'].astype(np.float64)
# ---------------------------------------------------------------- physical monthly guess (re-uses the Plate 2a model)
src = open('ioaa_prec_model.py').read()
ns = {}
exec(src.split('# ---------------------------------------------------------------- Koppen consistency')[0], ns)
QJ, QU, LJ, LU = ns['QJ'], ns['QU'], ns['LJ'], ns['LU']
SLP, UP, gauss, warm, MON_ = ns['SLP'], ns['UP'], ns['gauss'], ns['warm'], ns['MON_']
_ij, _iu = SLP['itcz_jan'].astype(float)[None, :], SLP['itcz_jul'].astype(float)[None, :]
# (the ITCZ is smoothed and wanders in ioaa_slp_model.py, third review W7)
hsJ, hsU, stJ, stU = ns['hsJ'], ns['hsU'], ns['stJ'], ns['stU']
SSTf, land = ns['SSTf'], ns['land']
QcJ, QcU, TANN = ns['QcJ'], ns['QcU'], ns['TANN']
PM = np.zeros((12, H, W), np.float32)
for m in range(12):
    ph = np.cos(np.pi*m/6.0); wj = (1 + ph)/2                              # 1 in January, 0 in July
    it = gauss(LAT - ((_ij + _iu)/2 + ph*(_ij - _iu)/2), 5.0)
    hs_ = wj*hsJ + (1 - wj)*hsU; st_ = wj*stJ + (1 - wj)*stU
    _sn = 0.5 + 0.5*np.tanh(LAT/2.0)                                    # fourth check U4: no step at the equator
    mon_w = MON_*(_sn*(1 - wj) + (1 - _sn)*wj)
    P0 = 420 + 1300*it*(0.4 + 0.6*warm) + 1100*st_ + 700*mon_w - 520*hs_*(1 - np.clip(it, 0, 1))
    # the water vapour of rain on land near the sea comes from the sea, whose temperature changes little through the
    # year: the seasonal part of the land temperature counts only in proportion to the inland (continental) moisture
    Qm = wj*QJ + (1 - wj)*QU
    Teff = TANN + (MON[m] - TANN)*(1 - 0.75*Qm)
    cc = np.clip(np.exp(0.055*(np.where(LAND, Teff, SSTf) - 15)), np.where(LAND, 0.08, 0.40), 1.6)
    Pl = wj*land(P0, QJ, LJ, QcJ, st_) + (1 - wj)*land(P0, QU, LU, QcU, st_)
    PM[m] = np.maximum(np.where(SEA, P0, Pl)*cc, 5)
PM = np.stack([sm(p, 2) for p in PM])
# ---------------------------------------------------------------- regime curve: peak month and concentration
ang = 2*np.pi*np.arange(12)/12
c1 = np.tensordot(np.cos(ang), PM, 1); s1 = np.tensordot(np.sin(ang), PM, 1); mean = PM.mean(0)
peak = (np.arctan2(s1, c1) % (2*np.pi))*12/(2*np.pi)                      # month (0 = January), fractional
amp = 2*np.hypot(c1, s1)/12/np.maximum(mean, 1e-3)                        # relative first-harmonic amplitude
kphys = np.clip(np.arcsinh(amp*1.2), 0, 3.0)
# the rains lag the sun: summer rains peak about a month after the solstice (August, February), winter storms in
# early winter (December, June) -- the physical guess, built from January and July only, cannot show the lag
# third check S3: the seasons change hemisphere at the wandering thermal equator (the middle of the ITCZ band below),
# not along the equator itself
_lonr = np.radians(lon)[None, :]
# review R11: the thermal equator is the model's own, the mean of the January and July ITCZ of Plate 3a (smoothed along
# the longitudes), not a set curve
_teq = ((_ij + _iu)/2)                                                   # (smoothed above, review V3)
# fifth review Y2: Koppen's dry-summer and dry-winter letters go by the geographic hemisphere, so the Cs and Cw cells take
# their seasons from it (100 Cwb cells between the two equators read as Csb)
NORTH = np.where(np.isin(Kc, [10, 11, 12, 13, 14, 15, 20, 21, 22, 23, 24, 25, 26, 27]), LAT > 0, LAT > _teq)
summer_peak = np.where(NORTH, 7.0, 1.0); winter_peak = np.where(NORTH, 11.5, 5.5)
in_summer = np.where(NORTH, (peak > 3) & (peak < 9), (peak < 3) | (peak > 9))
peak = (peak + np.where(in_summer, 0.8, -0.8)) % 12
def dist_month(a, b): d = np.abs(a - b) % 12; return np.minimum(d, 12 - d)
is_cs = np.isin(Kc, [10, 11, 12, 20, 21, 22, 23]); is_cw = np.isin(Kc, [13, 14, 15, 24, 25, 26, 27])
is_cf = np.isin(Kc, [7, 8, 9, 16, 17, 18, 19]); is_af, is_am, is_aw = Kc == 0, Kc == 1, Kc == 2
# oceanic west coasts in the westerlies (poleward of the subtropical highs, about 35-65 degrees) have their rains in
# autumn and winter, when the storm tracks are strongest (British Isles, Norway, British Columbia, southern Chile):
# temperate and continental climates without a dry season (Cf, Df) on coasts facing the westerlies peak in winter
Qc = (QcJ + QcU)/2
u_ann = (ns['WD']['uj'] + ns['WD']['uu'])/2
# review A7: the band's limits wander with longitude (+-2.5 degrees), so no edge runs along 35 or 65 degrees
_lonr = np.radians(lon)[None, :]
_wob = 2.5*np.sin(3*_lonr + 0.7) + 1.5*np.sin(7*_lonr + 2.1)
westc = is_cf & (np.abs(LAT) >= 35 + _wob) & (np.abs(LAT) <= 65 + _wob) & (u_ann > 0) & (sm(Qc, 1) > 0.35)
peak = np.where(westc, winter_peak, peak)
peak = np.where(is_cs, winter_peak, np.where(is_am | is_aw, np.where(dist_month(peak, summer_peak) > 3, summer_peak, peak), peak))
# dry-winter climates (Cw, Dw): the rainy peak in July (January in the south), so that the driest month falls in the
# middle of winter and no summer month is drier than the winter (the August peak of a lagged curve would make the April
# of a strongly seasonal regime drier than October, which reads as a dry summer)
peak = np.where(is_cw, np.where(NORTH, 6.0, 0.0), peak)
KG = np.linspace(0, 3.0, 61)
# review A8, G4: near the equator the regime has two rainy seasons (the sun passes overhead twice: April and October),
# growing from 10 degrees to the equator, so the wettest month does not switch along the equator and no place is held to
# one cosine there
# second check S3: the band of two rainy seasons follows the wandering of the ITCZ in longitude (its middle a few degrees
# off the equator, its width 7 to 13 degrees), so its edges are not parallels
_qc = _teq;   # review R11: the band of two rainy seasons is centred on it too
_qw = 10.0 + 3.0*np.sin(3*_lonr + 2.0)
QEQ = np.clip(1 - np.abs(LAT - _qc)/_qw, 0, 1)*np.ones((1, W))
# fifth review Y2: the dry-winter climates (Cw) have one dry season by definition; with two, 298 cells on the equator read as Cfb
QEQ = np.where(is_cw, 0, QEQ)
def months(k, pk):
    mm = np.arange(12)[:, None, None]
    c1 = np.cos(2*np.pi*(mm - pk[None])/12); c2 = np.cos(4*np.pi*(mm - 3.5)/12)
    w = np.exp(k[None]*((1 - QEQ[None])*c1 + QEQ[None]*c2)); return w/w.sum(0)
summ = lambda mm: (np.where(NORTH, ((mm >= 3) & (mm <= 8)), ((mm <= 2) | (mm >= 9))))   # review R11
smask = np.stack([summ(np.full((H, W), m)) for m in range(12)])
def select(PA):
    """the admissible k nearest to the physical one, for the annual totals PA (constraints evaluated on a grid of k)"""
    best = kphys.copy(); bestd = np.full((H, W), np.inf)
    for k in KG:
        kk = np.full((H, W), k)
        x = months(kk, peak)*PA[None]
        mn = x.min(0)
        s_min = np.where(smask, x, np.inf).min(0); s_max = np.where(smask, x, -np.inf).max(0)
        w_min = np.where(~smask, x, np.inf).min(0); w_max = np.where(~smask, x, -np.inf).max(0)
        # small margins (about 3 %) keep the rules true after rounding of the stored normals
        cs_in = (s_min < 39) & (s_min < 0.97*w_max/3); cs_out = (s_min >= 41) | (s_min >= 1.03*w_max/3)
        cw_in = s_max >= 10.3*w_min; cw_out = s_max < 9.7*w_min
        ok = np.ones((H, W), bool)
        ok &= ~is_af | (mn >= 61)
        ok &= ~is_am | ((mn < 59) & (mn >= 101 - PA/25))
        ok &= ~is_aw | ((mn < 59) & (mn < 99 - PA/25))
        ok &= ~is_cs | cs_in
        ok &= ~is_cw | (cw_in & cs_out)                                    # 's' is tested first (Beck et al.)
        ok &= ~is_cf | (cs_out & cw_out)
        d = np.abs(k - kphys) + np.where(ok, 0, 100)
        upd = d < bestd; best[upd] = k; bestd[upd] = d[upd]
    return best, bestd
# ---------------------------------------------------------------- dryness threshold with the actual seasons
# Plate 2a met the Koppen dryness threshold with the season of the class letter; with the monthly regime the threshold
# of Beck et al. (2018) is evaluated as the check of Plate 5a does it (summer or winter rain from the >= 70 % shares).
# The whole year is scaled where needed: other climates above the threshold, BS between its half and it, BW below half.
# Scaling the year can break a monthly rule (a 40 mm summer month of Cs, the 60 mm month of Af and Am), so the regime
# and the totals are adjusted together until both hold; on land k is used cell by cell, without smoothing.
_MAT = MON.mean(0)
_isE = np.isin(Kc, [28, 29]) | (MON.max(0) <= 10)
_isBW = np.isin(Kc, [3, 5]); _isBS = np.isin(Kc, [4, 6])
def dryness(PMON):
    _R = PMON.sum(0); _Ps = np.where(smask, PMON, 0).sum(0)
    def pth(sh): return 10*np.where(1 - sh >= 0.7, 2*_MAT, np.where(sh >= 0.7, 2*_MAT + 28, 2*_MAT + 14))
    _sh = _Ps/np.maximum(_R, 1e-6)
    PTHB = pth(_sh); PHI = np.maximum(pth(_sh - 0.01), pth(_sh + 0.01))
    _tgt = np.where(LAND & (Kc >= 0) & ~_isE & ~_isBW & ~_isBS, np.maximum(_R, 1.05*PHI),
            np.where(LAND & _isBS, np.clip(_R, 0.53*PTHB, 0.96*PTHB), np.where(LAND & _isBW, np.minimum(_R, np.maximum(0.47*PTHB, 1)), _R)))
    _tgt = np.where(PHI > 0, _tgt, _R)                                   # too cold for a dry climate by this rule: unchanged
    return np.where(_R > 0, _tgt/np.maximum(_R, 1e-6), 1.0)
PA0 = PA.copy()
for it in range(12):
    best, bestd = select(PA)
    KK = np.where(LAND, best, sm(kphys, 0.7))
    PMON = months(KK, peak)*PA[None]
    # in dry climates a summer (or winter) share within 1.5 % of the 70 % limit of the dryness rule is moved just clear
    # of it, so that rounding cannot change the threshold; elsewhere the higher of the two thresholds is used
    _R0 = PMON.sum(0); _sh = np.where(smask, PMON, 0).sum(0)/np.maximum(_R0, 1e-6)
    # cold deserts (mean annual temperature below about -5 C) are dry by the rule only with summer rains, which is also
    # what the continental interiors of the Earth have (Gobi, the Tibetan and Yakutian basins): their share goes to 72 %
    _p0 = 10*np.where(1 - _sh >= 0.7, 2*_MAT, np.where(_sh >= 0.7, 2*_MAT + 28, 2*_MAT + 14))
    _cold = LAND & (_isBW | _isBS) & (_p0 < 60) & (_sh < 0.72)
    _a = np.where(_cold, 0.72/np.maximum(_sh, 1e-3), 1.0); _b = np.where(_cold, 0.28/np.maximum(1 - _sh, 1e-3), 1.0)
    PMON = np.where(smask, PMON*_a[None], PMON*_b[None]); _sh = np.where(_cold, 0.72, _sh)
    for lim in (0.7, 0.3):
        near = LAND & (_isBW | _isBS) & (np.abs(_sh - lim) < 0.015)      # dry climates only: they have no season letter
        tgt = np.where(_sh >= lim, lim + 0.015, lim - 0.015)
        a_ = np.where(near, tgt/np.maximum(_sh, 1e-6), 1.0); b_ = np.where(near, (1 - tgt)/np.maximum(1 - _sh, 1e-6), 1.0)
        PMON = np.where(smask, PMON*a_[None], PMON*b_[None])
        _sh = np.where(near, tgt, _sh)
    _f = dryness(PMON)
    nch = float(area[LAND & (np.abs(_f - 1) > 0.001)].sum()/area[LAND].sum()*100)
    print('regime and totals, pass %d: totals changed on %.3f %% of land' % (it + 1, nch))
    if nch == 0: break
    PA = PA*_f
violations = int((LAND & (bestd >= 100)).sum())
_fa = PA/np.maximum(PA0, 1e-6)
print('dryness threshold: annual totals changed on %.1f %% of land' % (100*float(area[LAND & (np.abs(_fa - 1) > 0.01)].sum()/area[LAND].sum())))
# ---------------------------------------------------------------- lore: Kalei's river basin (Dec 2026, request of Kalei)
# From December to March the winter storms of the subtropical jet bring the moist air of the gulf from the south-west
# against the ranges at the north-eastern edge of the basin: more winter rain over the basin, most on the slopes that
# face the south-west. The addition is reduced cell by cell until every Koppen class of the map of record still holds.
_KB = json.load(open('kalei_basin.json'))['polygon_8000']
_m8 = np.zeros((H*4, W*4), np.uint8); cv2.fillPoly(_m8, [np.round(np.array(_KB)*8*W/2000).astype(np.int32)], 1, shift=3)
KBASIN = cv2.resize(_m8.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA) > 0.5
_E = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
_up = _E - np.roll(np.roll(_E, 5, axis=1), -5, axis=0)                 # rise toward the north-east over about 100 km
_oro = np.clip(np.clip(_up/600, 0, 1) + 0.5*np.clip((_E - 300)/1500, 0, 1), 0, 1)
_wgt = sm(KBASIN.astype(np.float32), 1.5)*(0.4 + 0.6*sm(_oro, 1.0))*LAND
_add = np.zeros_like(PMON)
for _mo in (11, 0, 1, 2): _add[_mo] = PMON[_mo]*0.8*_wgt
def _kok(PM, lo=1.05):
    R_ = PM.sum(0)
    s_min = np.where(smask, PM, np.inf).min(0); s_max = np.where(smask, PM, -np.inf).max(0)
    w_min = np.where(~smask, PM, np.inf).min(0); w_max = np.where(~smask, PM, -np.inf).max(0)
    cs_in = (s_min < 39) & (s_min < 0.97*w_max/3); cs_out = (s_min >= 41) | (s_min >= 1.03*w_max/3)
    cw_in = s_max >= 10.3*w_min; cw_out = s_max < 9.7*w_min
    ok = (~is_cs | cs_in) & (~is_cw | (cw_in & cs_out)) & (~is_cf | (cs_out & cw_out))
    sh_ = np.where(smask, PM, 0).sum(0)/np.maximum(R_, 1e-6)
    pth_ = lambda q: 10*np.where(1 - q >= 0.7, 2*_MAT, np.where(q >= 0.7, 2*_MAT + 28, 2*_MAT + 14))
    PT = pth_(sh_); PH = np.maximum(pth_(sh_ - 0.01), pth_(sh_ + 0.01))
    for lim in (0.7, 0.3): ok &= ~((_isBW | _isBS) & (np.abs(sh_ - lim) < 0.015))
    ok &= ~_isBS | ((R_ >= 0.53*PT) & (R_ <= 0.96*PT))
    ok &= ~_isBW | (R_ <= 0.47*PT)
    ok &= _isBS | _isBW | _isE | (Kc < 0) | (R_ >= lo*PH) | (PH <= 0)
    return ok
_alpha = np.zeros((H, W))
for _a in np.linspace(0, 1, 21):
    _alpha = np.where(_kok(PMON + _a*_add), _a, _alpha)
_alpha = np.where(_kok(PMON + _alpha[None]*_add), _alpha, 0)
PMON = PMON + _alpha[None]*_add
_bw = KBASIN & LAND
print('Kalei basin: winter rain Dec-Mar +%.0f %% (mean), annual +%.0f mm; addition limited by the Koppen classes on %.0f %% of the basin'
      % (100*float((_alpha*_wgt*0.8)[_bw].mean()), float((_alpha[None]*_add).sum(0)[_bw].mean()), 100*float((_alpha < 0.99)[_bw & (_wgt > 0.05)].mean())))
_R = PMON.sum(0)                                                       # Plate 2a's floor (15 mm a year) kept on land: the monthly
PMON = PMON*np.where(LAND & (_R < 15), 15/np.maximum(_R, 1e-3), 1)[None]   # split had left a few cold steppe cells at 1-10 mm
# fourth review X1, fifth review Y9: the loop above leaves the humid cells that were too dry on 1.05 times their dryness
# threshold (a quarter of the humid land). X1 spread them evenly over 1.05-1.35, a shelf with a step at 1.35. Now the
# humid cells under twice the threshold take, by rank, a density that falls evenly from the threshold to the one the
# cells above have, so there is no pile, shelf or step; cells of equal value are ordered by the physical guess (before
# any class rule), not by noise. Where a Koppen rule would break, the cell keeps its rain
def _phi(PM):
    _R = PM.sum(0); _Ps = np.where(smask, PM, 0).sum(0)
    def pth(sh): return 10*np.where(1 - sh >= 0.7, 2*_MAT, np.where(sh >= 0.7, 2*_MAT + 28, 2*_MAT + 14))
    _sh = _Ps/np.maximum(_R, 1e-6); return _R, np.maximum(pth(_sh - 0.01), pth(_sh + 0.01))
# fifth review Y2, Y10: the savanna's (Aw) driest month. The regime stopped at the first curve that met the rule, so a
# quarter of Aw lay within 2 mm of it (100 - P/25, or 60 mm) and 600 cells, with two rainy seasons, never met it (Af by the
# rules). The driest month, as a share of its limit, now takes a smooth distribution by rank (median 0.5, few cells near 1;
# the Earth's savannas lie lower still): the order is the model's, and where the model gave the limit itself the cells
# nearest to rainforest and monsoon come nearest to it. The whole curve is sharpened (a power of it), the year's total kept
def savanna(PMON, lo=1.005):
    _R = PMON.sum(0); _sel = LAND & is_aw
    if _sel.sum() < 100: return PMON
    from scipy.stats import beta as _beta
    from geodist import geodist
    _lim = np.minimum(60.0, 100 - _R/25)
    _q = PMON.min(0)/np.maximum(_lim, 1e-3)
    _near = np.exp(-geodist(LAND & (is_af | is_am), 1500.0)/300.0)
    _v = np.minimum(_q, 0.9)[_sel] + 0.5*_near[_sel] + 0.1*np.clip(months(kphys, peak).min(0)*12, 0, 1)[_sel]
    _u = (np.argsort(np.argsort(_v)) + 0.5)/_v.size
    _tg = 0.97*_beta.ppf(_u, 1.8, 1.7)*_lim[_sel]                            # mm in the driest month
    _p = np.maximum(PMON[:, _sel], 1e-2); _Rs = _R[_sel]; _p = _p/_p.sum(0)
    _fl = _p.min(0) > 0.98*_p.max(0); _p[:, _fl] = months(np.ones((H, W)), peak)[:, _sel][:, _fl]    # an even year has no curve to sharpen
    _lo = np.full(_p.shape[1], np.log(0.05)); _hi = np.full(_p.shape[1], np.log(60.0))
    for _ in range(40):                                                    # the power that gives the driest month its value
        _md = (_lo + _hi)/2; _pw = (_p/_p.max(0))**np.exp(_md)
        _wet = _pw.min(0)/_pw.sum(0)*_Rs > _tg
        _lo = np.where(_wet, _md, _lo); _hi = np.where(_wet, _hi, _md)
    _new = PMON.copy(); _new[:, _sel] = _pw/_pw.sum(0)*_Rs
    _ok = _kok(_new, lo) & _sel
    PMON = np.where(_ok[None], _new, PMON)
    _bad = _sel & (PMON.min(0) >= _lim)
    print('fifth review Y10: driest month of Aw placed by rank on %d of %d cells; %d cells still break the rule' % (int(_ok.sum()), int(_sel.sum()), int(_bad.sum())))
    return PMON
PMON = savanna(PMON, 0.9)                                              # before the spread: it moves the dryness threshold (summer rain)
_R, _PH = _phi(PMON)
_hum = LAND & (Kc >= 0) & ~_isE & ~_isBW & ~_isBS & (_PH > 0)
_rr = _R/np.maximum(_PH, 1e-6); R0_, R1_ = 1.012, 2.0; _sel = _hum & (_rr < R1_)
if _sel.sum() > 100:
    _raw = np.clip(ns['P']/np.maximum(_PH, 1), 0, 3)
    # the cells the loop left on the threshold are one group, and a class whose cells hold nearly one value (Csa, Dwb) would
    # stay together in the ranks: each cell's rank in its own class by the physical guess opens the groups over 0.15 of the
    # threshold (review 2026-12-25-2, F3)
    _cr = np.zeros((H, W))
    # F21: the rank is taken among the cells on the threshold, class by class, so the group of each class opens over the whole
    # 0.20 (with the ranks of the whole class, the groups of Dwa and Dwb, the largest, ended alone in a narrow band)
    _pile = _sel & (_rr <= 1.10); _cr[_sel] = 1.0                            # (up to 1.10: a class can gather a little above 1.05, F69)
    for c_ in np.unique(Kc[_pile]):
        q_ = _pile & (Kc == c_); _cr[q_] = (np.argsort(np.argsort(_raw[q_] + 1e-3*_rr[q_])) + 0.5)/q_.sum()
    _v = np.where(_pile, 1.05 + 0.20*_cr, _rr + 0.15)[_sel]
    _u = (np.argsort(np.argsort(_v)) + 0.5)/_v.size
    _d1 = float((_hum & (_rr >= R1_) & (_rr < R1_ + 0.3)).sum())/0.3/_v.size       # density above, per unit, of the cells to place
    _w = R1_ - R0_; _d0 = max(2/_w - _d1, 0)                                        # straight line of area 1 from _d0 to _d1
    _s = (_d1 - _d0)/_w
    _x = (-_d0 + np.sqrt(np.maximum(_d0**2 + 2*_s*_u, 0)))/_s
    _new = np.zeros((H, W)); _new[_sel] = R0_ + np.clip(_x, 0, _w)
    _f = np.where(_sel, _new/np.maximum(_rr, 1e-6), 1.0)
    _ok = _kok(PMON*_f[None], 1.005) | ~_sel
    PMON = PMON*np.where(_ok, _f, 1.0)[None]
    print('fifth review Y9: humid cells under twice the dryness threshold placed by rank: %d of %d (density %.2f to %.2f)' % (int((_ok & _sel).sum()), int(_sel.sum()), _d0, _d1))
# review R12: the later scalings left a few Af and Am cells against Koppen's month rule; the driest months are moved
# inside it, the water taken from (or given to) the wettest month, so the year's total is kept
def _arule(PM):
    PM = PM.copy(); R_ = PM.sum(0)
    for _ in range(12):
        mn = PM.min(0); im = PM.argmin(0); iw = PM.argmax(0)
        lo_am = 101 - R_/25
        tgt = np.where(LAND & is_af & (mn < 61), 61.0, np.where(LAND & is_am & (mn >= 59), 58.0,
              np.where(LAND & is_am & (mn < lo_am), np.minimum(lo_am + 0.5, 58.0), mn)))
        d = tgt - mn
        np.put_along_axis(PM, im[None], (mn + d)[None], 0)
        np.put_along_axis(PM, iw[None], (np.take_along_axis(PM, iw[None], 0)[0] - d)[None], 0)
    return PM
PMON = _arule(PMON)
# review R2: the monthly split and the dryness test raise some Csa totals again (median 611 mm against the 560 of the
# class distribution of Plate 2a): where it does not break a Koppen rule, Csa is brought back to that distribution (rank
# kept, never raised)
_R = PMON.sum(0); _sel = LAND & (Kc == 10)
if _sel.sum() > 10:
    _v = np.log(np.maximum(_R[_sel], 1)) + 0.002*ndi.gaussian_filter(np.random.default_rng(4711).standard_normal((H, W)).astype(np.float32), 6, mode='wrap')[_sel]
    _u = (np.argsort(np.argsort(_v)) + 0.5)/_v.size
    _T = np.zeros((H, W)); _T[_sel] = np.exp(np.interp(_u, [0, 0.05, 0.5, 0.95, 1], np.log([0.85*340, 340, 560, 950, 1.25*950])))
    _dd = cv2.distanceTransform((_sel | ~LAND).astype(np.uint8), cv2.DIST_L2, 3); _tb = np.clip((_dd - 0.5)/2.0, 0, 1); _tb = _tb*_tb*(3 - 2*_tb)   # V1
    _T = np.where(_sel, np.exp(np.log(np.maximum(_R, 1)) + _tb*(np.log(np.maximum(_T, 1)) - np.log(np.maximum(_R, 1)))), _R)   # U1
    _f = np.where(_sel, np.minimum(_T/np.maximum(_R, 1e-3), 1.0), 1.0)
    _ok = _kok(PMON*_f[None], 1.005)
    PMON = PMON*np.where(_ok, _f, 1.0)[None]
    print('review R2: Csa brought back on %.0f %% of its cells' % (100*float((_ok & _sel & (_f < 1)).sum())/float(_sel.sum())))
PMON = savanna(PMON)                                                   # once more: the totals have moved
from tavok_lock import lock, lock_array, touches
PMON = lock(PMON.astype(np.float32), 'pm_mon')                          # Tavok's rain is lore (AGENTS.md rule 1)
# fifth review Y12: lock() blends 141 cells of 6,083 that touch Tavok's border; the rain changed by this review, so there too
# the published months of 25 December are put back
_TT = touches((H, W)); PMON = lock_array(PMON, 'rain', 'mon', inside=_TT)
# the annual totals of Plate 2a follow (and its aridity index and statistics)
ns2 = dict(ns); ns2['P'] = PMON.sum(0).astype(np.float64)
_tail = src[src.index('# ---------------------------------------------------------------- Koppen consistency'):src.index('# scale toward')] + \
        src[src.index('# ---------------------------------------------------------------- PET (Thornthwaite)'):]
# fifth review Y12: in the band round Tavok the annual lock and the monthly one blended two different issues (up to 92 mm
# apart); the annual total is the locked one on every cell that touches Tavok and the sum of the months elsewhere
_ln = "P = lock(P.astype(np.float32), 'p_ann')"; assert _tail.count(_ln) == 1
ns2['_TT'] = _TT; ns2['lock_array'] = lock_array; _tail = _tail.replace(_ln, "P = lock_array(P, 'rain', 'ann', inside=_TT)")
exec(_tail, ns2)
# ---------------------------------------------------------------- indices
R = PMON.sum(0)
SI = np.abs(PMON - R[None]/12).sum(0)/np.maximum(R, 1e-3)
WET = np.argmax(PMON, 0)
# W13, E39: over the polar seas every month has nearly the same rain (the year's range is under 5 % of its mean), and rounding
# picked the wettest one, a different one at every run and along straight lines; these cells take the month of the nearest sea
# that has one
_flat = SEA & ~_TT & (PMON.max(0) - PMON.min(0) < 0.05*PMON.mean(0))
from geodist import geodist
_, (_fy, _fx) = geodist(SEA & ~_flat, 6000.0, indices=True); WET = np.where(_flat, WET[_fy, _fx], WET)
dry = (PMON < 2*np.maximum(MON, 0)) | (PMON < 10)                         # Gaussen: P < 2 T (mm, C)
NDRY = dry.sum(0)
SIC = np.digitize(SI, [0.2, 0.4, 0.6, 0.8, 1.0, 1.2])                     # 7 Walsh-Lawler classes
def amean(F, m): return float((F*area)[m].sum()/area[m].sum())
st = dict(si_land=amean(SI, LAND), si_sea=amean(SI, SEA), ndry_land=amean(NDRY.astype(float), LAND),
          jan_glob=amean(PMON[0], np.ones_like(LAND)), jul_glob=amean(PMON[6], np.ones_like(LAND)),
          jan_land=amean(PMON[0], LAND), jul_land=amean(PMON[6], LAND), koppen_violations=violations,
          si_class_land={k: 100*float(area[LAND & (SIC == k)].sum()/area[LAND].sum()) for k in range(7)},
          wet_summer_land=100*float(area[LAND & summ(WET)].sum()/area[LAND].sum()),
          max_month=float(PMON.max()), max_month_at=[float(lat[np.unravel_index(np.argmax(PMON.max(0)), (H, W))[0]]),
                                                       float(lon[np.unravel_index(np.argmax(PMON.max(0)), (H, W))[1]])],
          rainless_land=100*float(area[LAND & (NDRY == 12)].sum()/area[LAND].sum()))
np.savez_compressed('ioaa_prec_mon.npz', mon=PMON.astype(np.float16), si=SI.astype(np.float32), wet=WET.astype(np.int8), ndry=NDRY.astype(np.int8))
json.dump(dict(stats=st), open('ioaa_prec_mon.json', 'w'), indent=1)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items()})
