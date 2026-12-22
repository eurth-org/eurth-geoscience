"""IOAA Climate Atlas of Eurth, Plate 2c: groundwater recharge, 1991-2020 normals.

Monthly soil-water balance (Thornthwaite and Mather 1955) with snow, three years of spin-up:
  input = rain (P with T >= 0) + snowmelt (degree-day 4 mm/C/day); snow accumulates when T < 0
  PET by Thornthwaite (1948) from the monthly temperatures of Plate 1; soil store 150 mm (100 mm on rocks with
  practically no groundwater); when input < PET the store is drawn down exponentially
  surplus (water beyond the full store) = runoff + recharge
Recharge = slow surplus (the storm runoff left out) x share of the aquifer class of IGS SIM 2026-16 (IAH/UNESCO: porous 0.55/0.45/0.35, karst
0.75/0.50, fissured 0.20, practically none 0.08) x slope factor x frozen-ground factor (mean annual T < -2 C).
Monthly precipitation from Plate 2b. Renewal time of each aquifer system = stored groundwater (SIM 2026-16) /
recharge; renewable groundwater by nation.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2, os
from scipy import ndimage as ndi
from scipy.stats import norm

def opn(f): return f if os.path.exists(f) else '../' + f
T = np.load('ioaa_t.npz'); MON = T['mon'].astype(np.float64); _, H, W = MON.shape
PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float64)
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); cw = np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
K = kmap(W, H)
ICE = LAND & ((K == 29) | (LAT < -62))
CLS = cv2.resize(np.load(opn('hydro_cls.npy')).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST)
SYS = cv2.resize(np.load(opn('hydro_sys.npy')).astype(np.int32), (W, H), interpolation=cv2.INTER_NEAREST)
HJ = json.load(open(opn('hydro.json')))
ELV = np.where(LAND, cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA), 0).astype(np.float64)
area = (np.pi*6371/H)*(2*np.pi*6371/W)*cw                                    # km2
# ---------------------------------------------------------------- PET (Thornthwaite)
days = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]); doy = np.cumsum(days) - days/2
Tm = np.maximum(MON, 0)
I = ((Tm/5.0)**1.514).sum(0); a = 6.75e-7*I**3 - 7.71e-5*I**2 + 1.792e-2*I + 0.49239
phi = np.radians(LAT); PET = np.zeros_like(MON)
for m in range(12):
    dec = 0.409*np.sin(2*np.pi*doy[m]/365 - 1.39)
    N = 24/np.pi*np.arccos(np.clip(-np.tan(phi)*np.tan(dec), -1, 1))
    pe = np.where(Tm[m] > 0, 16*(10*Tm[m]/np.maximum(I, 1e-3))**a, 0)
    pe = np.where(MON[m] > 26.5, -415.85 + 32.24*MON[m] - 0.43*MON[m]**2, pe)
    PET[m] = pe*(N/12)*(days[m]/30)
# ---------------------------------------------------------------- soil-water balance with snow
SMAX = np.where(CLS == 7, 100.0, 150.0)
L0 = LAND & ~((K == 29) | (LAT < -62))
def balance(cfast):
    """monthly balance; cfast = share of the rain above 30 mm/month that runs off at once (storm runoff, which a
    monthly bucket misses)."""
    S = SMAX.copy(); SWE = np.zeros((H, W)); AET = np.zeros_like(MON); SUR = np.zeros_like(MON); FAST = np.zeros_like(MON)
    for year in range(4):
        for m in range(12):
            Tt = MON[m]; P = PM[m]
            # review G7: snow and melt by the day-to-day spread of the month (3 C), as on Plate 8a, so that a month
            # just below 0 C still has thaw days and a month just above it still snow days
            z = Tt/3.0
            snow = P*norm.cdf((1.0 - Tt)/3.0); rain = P - snow
            SWE += snow
            melt = np.minimum(SWE, 4.0*days[m]*(3.0*norm.pdf(z) + Tt*norm.cdf(z))); SWE -= melt
            fast = cfast*np.maximum(rain - 30, 0)
            Win = rain + melt - fast; pet = PET[m]
            wet = Win >= pet
            S_new = np.where(wet, S + (Win - pet), S*np.exp(-(pet - Win)/SMAX))
            slow = np.where(wet, np.maximum(S_new - SMAX, 0), 0.0)
            S_new = np.minimum(S_new, SMAX)
            aet = np.where(wet, pet, Win + (S - S_new))
            if year == 3: AET[m] = aet; SUR[m] = slow + fast; FAST[m] = fast
            S = S_new
    return AET, SUR, SWE, FAST
# the share of the land precipitation that leaves as runoff and recharge is set to the Earth's (about 0.37:
# 42 000 of 115 000 km3 a year; Trenberth et al. 2007)
def ratio(c):
    _, SUR_, _, _ = balance(c); return float((SUR_.sum(0)*area)[L0].sum()/(PM.sum(0)*area)[L0].sum())
lo_, hi_ = 0.0, 0.6
for _ in range(7):
    mid = (lo_ + hi_)/2
    if ratio(mid) < 0.37: lo_ = mid
    else: hi_ = mid
CFAST = (lo_ + hi_)/2
AET, SUR, SWE, FAST = balance(CFAST)
print('storm-runoff share', round(CFAST, 3))
SWE_glacier = SWE > 2000                                                    # perennial snow: not part of the balance
P_ann = PM.sum(0); AET_a = AET.sum(0); SUR_a = SUR.sum(0)
# ---------------------------------------------------------------- recharge
share = np.array([0, 0.55, 0.45, 0.35, 0.75, 0.50, 0.20, 0.08])[np.clip(CLS, 0, 7)]
hs = ndi.gaussian_filter(ELV, 1)
slope = np.hypot(np.gradient(hs, axis=1)/(2*np.pi*6371e3/W*cw), np.gradient(hs, axis=0)/(np.pi*6371e3/H))
f_slope = np.clip(1 - slope/0.06, 0.35, 1)
TANN = MON.mean(0)
f_frost = np.where(TANN < -2, np.clip(0.2 + 0.8*(TANN + 6)/4, 0.05, 1), 1.0)
# review G7: storm runoff was counted as recharge in full. Now the slow surplus (water through the full soil store)
# recharges by the aquifer share, and of the storm water only the part that soaks in through cracks and macropores
# (KF, the same everywhere) does; KF is set so that recharge is about 11 % of the land precipitation (Doll and Fiedler, 2008)
FAST_a = FAST.sum(0); SLOW_a = SUR_a - FAST_a
def _rec(kf): return np.where(LAND & ~ICE, (SLOW_a + kf*FAST_a)*share*f_slope*f_frost, 0.0)
_L = LAND & ~ICE
lo_, hi_ = 0.0, 1.0
for _ in range(20):
    KF = (lo_ + hi_)/2
    if float((_rec(KF)*area)[_L].sum()) < 0.11*float((P_ann*area)[_L].sum()): lo_ = KF
    else: hi_ = KF
KF = (lo_ + hi_)/2
REC = _rec(KF)
print('storm water that soaks in', round(KF, 3))
RUN = np.where(LAND & ~ICE, SUR_a - REC, 0.0)
REC = np.where(LAND, REC, np.nan); RUN = np.where(LAND, RUN, np.nan)
L = LAND & ~ICE
km3 = lambda F, m: float((np.nan_to_num(F)*area)[m].sum()*1e-6)            # mm x km2 -> km3
st = dict(P_km3=km3(P_ann, L), AET_km3=km3(AET_a, L), RUN_km3=km3(RUN, L), REC_km3=km3(REC, L),
          rec_mm=float((np.nan_to_num(REC)*area)[L].sum()/area[L].sum()), rec_share_P=100*km3(REC, L)/km3(P_ann, L),
          rec_share_sur=100*km3(REC, L)/max(km3(SUR_a, L), 1e-6), area_lt5=100*float(area[L & (REC < 5)].sum()/area[L].sum()),
          area_gt100=100*float(area[L & (REC > 100)].sum()/area[L].sum()))
# ---------------------------------------------------------------- aquifer systems and nations
SYSV = {s['id']: s for s in HJ['SYS']}
systems = []
for sid, s in SYSV.items():
    m = (SYS == sid) & L
    if not m.any(): continue
    r = km3(REC, m)
    systems.append(dict(id=sid, name=s['name'], area=s['area'], vol_km3=s['vol'], rec_km3=r, rec_mm=float(np.nanmean(REC[m])),
                        renewal_yr=(s['vol']/r) if r > 0 else None, nations=s['nations'], cx=s['cx'], cy=s['cy']))
systems.sort(key=lambda d: -d['rec_km3'])
NAT = cv2.resize(np.load(opn('nations.npy')).astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NAMES = json.load(open(opn('nations_oil.json')))['names']
nat = []
for k, n in enumerate(NAMES, 1):
    m = (NAT == k) & L
    if m.any(): nat.append(dict(nation=n, rec_km3=km3(REC, m), rec_mm=float(np.nanmean(REC[m])), run_km3=km3(RUN, m)))
nat.sort(key=lambda d: -d['rec_km3'])
st['systems_rec_km3'] = float(sum(s_['rec_km3'] for s_ in systems))
np.savez_compressed('ioaa_recharge.npz', rec=REC.astype(np.float32), run=RUN.astype(np.float32), aet=AET_a.astype(np.float32),
                    pet=PET.sum(0).astype(np.float32), sur=SUR_a.astype(np.float32))
zl = lambda F: [float(np.nanmean(F[r][L[r]])) if L[r].sum() > 20 else None for r in range(0, H, 5)]
json.dump(dict(stats=st, systems=systems, nations=nat, zonal=dict(lat=lat[::5].tolist(), P=zl(P_ann), AET=zl(AET_a), RUN=zl(RUN), REC=zl(REC))),
          open('ioaa_recharge.json', 'w'), indent=1)
print({k: round(v, 1) for k, v in st.items()})
for s_ in systems[:10]: print(f"  {s_['name']:32s} {s_['rec_km3']:7.1f} km3/yr  renewal {s_['renewal_yr'] or 0:9.0f} yr")
for d in nat[:8]: print(f"  {d['nation']:22s} {d['rec_km3']:7.1f} km3/yr")
