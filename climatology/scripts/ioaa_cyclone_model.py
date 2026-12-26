"""IOAA Climate Atlas of Eurth, Plate 10a: tropical cyclone basins and tracks.

1. Genesis potential index (Emanuel and Nolan, 2004), month by month on the 1000 x 2000 grid:
   GPI = |1e5 eta|^1.5 (RH/50)^3 (Vpot/70)^3 (1 + 0.1 Vshear)^-2,
   eta the absolute vorticity of the low-level flow (Plate 3b), RH the mid-level humidity from the monthly rain
   (Plate 2), Vpot the potential intensity from the sea surface (DeMaria and Kaplan, 1994: 28.2 + 55.8 exp(0.1813
   (SST - 30)) m/s, Plate 4a), Vshear the 850-200 hPa shear (Plates 3b-3c); genesis needs a sea of 26.5 C or more
   (fading from 25.5 C) and at least 5 degrees from the equator. Calibrated to 85 tropical storms a year (the Earth
   about 85, 1991-2020).
2. A synthetic record of 100 years (about 8,500 storms), in the manner of Emanuel and others (2006): storms start where
   and when the GPI is high, move with the deep-layer flow (0.55 x surface wind + 0.30 x 250 hPa wind; only 0.15 of the
   meridional surface wind, which converges into the trough near the ground) plus the beta drift (2.5 m/s poleward and
   1 m/s westward), intensify toward a share of the potential intensity drawn for each storm, which falls with the age of the storm
   (cold wake and dry air: after 6 days, e-folding 4 days) (beta distribution, mean 0.64, as the
   lifetime maxima of Emanuel, 2000), e-folding 2 days (3 days when weakening), reduced by shear,
   decay over land (Kaplan and DeMaria, 1995: e-folding about 10 hours toward 15 m/s) and over cool water; they end
   below 13 m/s or as extratropical cyclones over a sea colder than 18 C poleward of 30 degrees.
3. Basins: the oceans where storms form, by hemisphere, with the local names of the storms by analogy with the Earth:
   the most active northern basin has typhoons, the other northern basins hurricanes, the southern basins cyclones.
4. Saffir-Simpson scale by the 1-minute sustained wind: tropical storm 63-118 km/h, category 1 119-153, 2 154-177,
   3 178-208, 4 209-251, 5 252 km/h or more.
"""
from ioaa_cyclone_sim import *
import os
from geodist import geodist_exact
# ------------------------------------------------------------ synthetic tracks
YEARS = 100
TRK, vmax, mo, N, rng = simulate(YEARS, 10)
# track density: storm days within 200 km per year (6-hourly fixes, 4 per day)
fx = TRK[:, 0][TRK[:, 3] > 0]; fyy = TRK[:, 1][TRK[:, 3] > 0]; fv = TRK[:, 2][TRK[:, 3] > 0]
cnt = np.zeros((H, W)); np.add.at(cnt, (np.clip(fyy.astype(int), 0, H - 1), fyy.astype(int)*0 + fx.astype(int) % W), 1)
hur = np.zeros((H, W)); m_ = fv >= 33; np.add.at(hur, (np.clip(fyy[m_].astype(int), 0, H - 1), fx[m_].astype(int) % W), 1)
def within(Cn, R=200):
    out = ndi.gaussian_filter(Cn, (R/kmy/2, 0))
    for j in range(H):
        wd = int(np.clip(R/kmx[j, 0], 1, W//2))
        cs = np.cumsum(np.concatenate([out[j, -wd:], out[j], out[j, :wd]])); out[j] = cs[2*wd:2*wd + W] - cs[:W]
    return out*(2*R/kmy)/4/YEARS                         # the Gaussian keeps the sum of a row band: times the rows in 2R
TDEN = within(cnt); HDEN = within(hur)
# maximum category reached by storms passing each cell (100-year record)
CATB = [18, 33, 43, 50, 58, 70]
cat_fix = np.digitize(fv, CATB)
MAXC = np.zeros((H, W), np.int8)
np.maximum.at(MAXC, (np.clip(fyy.astype(int), 0, H - 1), fx.astype(int) % W), cat_fix.astype(np.int8))
MAXC = ndi.maximum_filter(MAXC, size=(5, 5), mode=('nearest', 'wrap'))
# ------------------------------------------------------------ basins
GA = GEN.sum(0); GS = sm(GA, 6)
seed = GS > 0.04*GS.max()
seed = ndi.binary_dilation(seed, iterations=8) & SEA
seed[H//2 - 1:H//2 + 1] = False                                # basins do not cross the equator
lab, n = ndi.label(seed)
# merge pieces across the date line (wrap)
for j in range(H):
    a, b = lab[j, 0], lab[j, -1]
    if a and b and a != b: lab[lab == b] = a
# review 2026-12-25-2, F2: a basin split in two when the sea temperature moved a little, and names and numbers changed. The
# basins, with their names and numbers, are a record (cyclone_basins_2026.npz, the issue of 25 December 2026): the outline
# follows the model, and each cell belongs to the nearest recorded basin of its hemisphere within 1,000 km. IGS_NEW_RECORD=1
# finds the basins again
BREC = None if (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')) else np.load('cyclone_basins_2026.npz')
if BREC is not None:
    lab = np.zeros((H, W), int); best_ = np.full((H, W), 1000.0)
    for i in range(1, int(BREC['basin'].max()) + 1):
        d_ = geodist_exact(BREC['basin'] == i, 1000.0); hem_ = (np.arange(H) < H//2)[:, None] == (BREC['hemispheres'][i - 1] == 'north')
        t_ = seed & hem_ & (d_ < best_); lab[t_] = i; best_[t_] = d_[t_]
    out_ = float((GA*area)[(lab == 0) & (GA > 0)].sum()); print('storms a year outside the recorded basins: %.2f' % out_)
FEAT = json.load(open('map_features_2026.json')); OCE = [(q['x']/4, q['y']/4, q['name']) for q in FEAT['oceans']]
SEAS = [(q['x']/2, q['y']/2, q['name']) for q in json.load(open('../map_labels.json'))['seas'] if 'Unnamed' not in q['name'] and 'Sanctuary' not in q['name']]
MON = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
gy0 = np.clip(TRK[0, 1].astype(int), 0, H - 1); gx0 = TRK[0, 0].astype(int) % W
B = []; BAS = np.zeros((H, W), np.int16)
for i in np.unique(lab[lab > 0]):
    mm = lab == i; ng = float((GA*area)[mm].sum())
    if ng < 2.0 and BREC is None: continue
    ys, xs = np.nonzero(mm & (GA > 0)); wts = (GA*area)[ys, xs]
    cy = float((ys*wts).sum()/wts.sum()); ang = np.angle(((np.exp(2j*np.pi*xs/W))*wts).sum()); cx = float((ang/(2*np.pi)*W) % W)
    hem = 'north' if cy < H/2 else 'south'
    def dist(q): return np.hypot((q[0] - cx + W/2) % W - W/2, q[1] - cy)
    oc = min([q for q in OCE if (q[1] < H/2) == (hem == 'north') and 'rgic' not in q[2]], key=dist)[2]; sea = min(SEAS, key=dist)[2]
    mon_n = [float((GEN[m]*area)[mm].sum()) for m in range(12)]
    sel = mm[gy0, gx0]
    cats = np.digitize(vmax[sel], CATB)
    B.append(dict(lab=int(i), hemisphere=hem, ocean=oc, sea=sea, storms=ng, months=mon_n, peak=MON[int(np.argmax(mon_n))],
                  share_hur=100*float((vmax[sel] >= 33).mean()) if sel.any() else 0, share_major=100*float((vmax[sel] >= 50).mean()) if sel.any() else 0,
                  vmax=float(vmax[sel].max()*3.6) if sel.any() else 0, x=cx, y=cy, lat=float(lat[int(cy)]), lon=float(lon[int(cx) % W])))
B.sort(key=(lambda b: -b['storms']) if BREC is None else (lambda b: b['lab']))
nh = [b for b in B if b['hemisphere'] == 'north']
for b in B:
    b['term'] = 'cyclone' if b['hemisphere'] == 'south' else ('typhoon' if b is nh[0] else 'hurricane')
names = {}
for b in B:
    base = b['ocean']
    if any(o['ocean'] == base for o in B if o is not b and o['hemisphere'] == b['hemisphere']):
        base = f"{b['sea']}"
    b['name'] = f"{base} basin"
if BREC is not None:
    if len(B) != len(BREC['names']): raise SystemExit('a recorded cyclone basin has no storms: IGS_NEW_RECORD=1 finds the basins again')
    for b in B: b['name'], b['term'] = str(BREC['names'][b['lab'] - 1]), str(BREC['terms'][b['lab'] - 1])
for j, b in enumerate(B, 1):
    BAS[lab == b['lab']] = j; b['id'] = j
# season: months with at least a tenth of the peak
for b in B:
    mx_ = max(b['months']); b['season'] = [MON[m] for m in range(12) if b['months'][m] >= 0.1*mx_]
cats_all = np.digitize(vmax, CATB)
share = {c: 100*float((cats_all == k).mean()) for k, c in enumerate(['depression', 'TS', 'C1', 'C2', 'C3', 'C4', 'C5'])}
st = dict(storms_year=N/YEARS, hurricanes_year=float((vmax >= 33).sum()/YEARS), major_year=float((vmax >= 50).sum()/YEARS),
          cat_share=share, vmax_kmh=float(vmax.max()*3.6), basins=B,
          earth=dict(src='IBTrACS, 1991-2020 (Knapp and others, 2010)', storms=85, hurricanes=47, major=21))
# sample tracks for the map: 10 years
import ioaa_cyclone_sim as _cs
samp = np.nonzero(_cs.hunif(_cs.LAST_IDS, 999, 9) < 10/YEARS)[0]   # third review W9: the storms drawn, fixed by storm
np.savez_compressed('ioaa_cyclone.npz', gen=(GA*1e6*10).astype(np.float32), tden=TDEN.astype(np.float32), hden=HDEN.astype(np.float32),
                    maxc=MAXC, basin=BAS, vpot=VPOT.max(0).astype(np.float32), shr=np.stack([SHR[7], SHR[1]]).astype(np.float16),
                    sst_warm=np.nanmax(np.nan_to_num(SST, nan=-2), 0).astype(np.float32),
                    tr_x=TRK[:, 0][:, samp], tr_y=TRK[:, 1][:, samp], tr_v=TRK[:, 2][:, samp], tr_a=TRK[:, 3][:, samp])
json.dump(dict(stats=st), open('ioaa_cyclone.json', 'w'), indent=1, ensure_ascii=False)
print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in st.items() if k not in ('basins', 'earth')})
for b in B: print(b['name'], b['term'], b['hemisphere'], round(b['storms'], 1), b['peak'], b['season'], round(b['share_hur']), round(b['share_major']), round(b['vmax']), round(b['lat']), round(b['lon']))
