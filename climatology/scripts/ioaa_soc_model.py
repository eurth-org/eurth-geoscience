"""IOAA Climate Atlas of Eurth, Plate 12: State of the Climate in 2026 (in the manner of the NOAA/AMS "State of the
Climate" reports). The year is a model year, built from the climate of the atlas and three ingredients:
- Global temperature 1850-2026: a two-box energy-balance model (Held and others, 2010; feedback 1.25 W/m2/K, upper layer
  8 W yr/m2/K, deep ocean 100 W yr/m2/K, exchange 0.7 W/m2/K) driven by an industrial history like the Earth's
  (CO2 from 280 to 433 ppm, other greenhouse gases x 1.35, sulphate aerosols (-0.75 W/m2) growing to 1980 and falling after 2005,
  seven great volcanic eruptions at least ten years apart, the 11-year cycle of the San) plus the
  Oriental Oscillation below (0.08 C per unit, three months later).
- The Oriental Oscillation, the Eurth "El Nino": a Bjerknes feedback needs a wide equatorial ocean with trade winds and a
  warm pool in the west. The widest equatorial ocean of Eurth is the Oriental Ocean, about 93 degrees from 112 E to 156 W
  (the Pacific about 140), so the oscillation is weaker than ENSO: index (SST anomaly of the box 0-5 degrees of the
  equator, 170 E-160 W) with a standard deviation of 0.6 C and a period of about four years (damped oscillator, peak in
  December). A warm phase (index +0.5 or more for five overlapping seasons) is an Oriental warm event.
- Weather of the year: the warming pattern (land x 1.45, sea x 0.75, the northern high latitudes x 3) times the 2026
  global anomaly, the teleconnections of the oscillation, and random weather (smooth fields drawn with the seed 2026).
Tropical cyclones of 2026: one year of the synthetic model of Plates 10a-10b (seed 2026), named from the lists of
Plate 10b. Reference period 1991-2020.
"""
import numpy as np, json, cv2, os
from scipy import ndimage as ndi
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); LON = np.ones((H, 1))*lon[None, :]
area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
rng = np.random.default_rng(2026)
# ---------------------------------------------------------------- Oriental Oscillation, monthly 1850-2026
NMON = (2026 - 1850 + 1)*12
r_, om = 0.97, 2*np.pi/48
a1, a2 = 2*r_*np.cos(om), -r_**2
x = np.zeros(NMON); e = rng.normal(0, 1, NMON)
for t in range(2, NMON):
    mo = t % 12
    x[t] = a1*x[t-1] + a2*x[t-2] + e[t]*(0.8 + 0.4*np.cos(2*np.pi*(mo - 9)/12))
x = x/x[-50*12:].std()*0.6
OI = x
years = np.arange(1850, 2027)
oi_y = OI.reshape(-1, 12).mean(1)
# ---------------------------------------------------------------- forcing and two-box model (annual)
t = years.astype(float)
C = 278 + 135*np.exp((t - 2020)/42)
F_ghg = 5.35*np.log(C/278)*1.35
sig = lambda z: 1/(1 + np.exp(-z))
F_aer = -0.75*sig((t - 1955)/15)*(1 - 0.35*sig((t - 2005)/8))
F_vol = np.zeros_like(t)
n_er = 7; yrs_ = []
while len(yrs_) < n_er:                                     # eruptions at least 10 years apart
    y_ = int(rng.integers(1855, 2018))
    if all(abs(y_ - z) >= 10 for z in yrs_): yrs_.append(y_)
for ye in sorted(yrs_):
    amp = -rng.uniform(1.2, 3.5); i0 = int(ye - 1850)
    for k in range(4): 
        if i0 + k < len(t): F_vol[i0 + k] += amp*np.exp(-k/0.9)
erupt = [int(y) for y in years[(F_vol < -1.4) & (np.r_[0, F_vol[:-1]] > -1.4)]]
F_sol = 0.1*np.sin(2*np.pi*(t - 1858)/11)
F = F_ghg + F_aer + F_vol + F_sol
lam, gam, C1, C2 = 1.25, 0.7, 8.0, 100.0
T1 = np.zeros_like(t); T2 = np.zeros_like(t)
for i in range(1, len(t)):
    T1[i] = T1[i-1] + (F[i] - lam*T1[i-1] - gam*(T1[i-1] - T2[i-1]))/C1
    T2[i] = T2[i-1] + gam*(T1[i-1] - T2[i-1])/C2
oi_lag = np.r_[oi_y[0], (OI.reshape(-1, 12)[:-1, 9:].mean(1) + OI.reshape(-1, 12)[1:, :9].mean(1)*3)/4]
GT = T1 + 0.08*oi_lag + rng.normal(0, 0.06, len(t))
pre = GT[(years >= 1850) & (years <= 1900)].mean(); GT_pre = GT - pre
ref = GT[(years >= 1991) & (years <= 2020)].mean(); GT_ref = GT - ref
g26 = float(GT_ref[-1]); g26_pre = float(GT_pre[-1])
rank = int((GT_ref > g26).sum()) + 1
warmest = [int(y) for y in years[np.argsort(-GT_ref)][:10]]
# ---------------------------------------------------------------- spatial fields
def smooth_noise(sigma):
    f = ndi.gaussian_filter(rng.normal(0, 1, (H, W)), sigma, mode=('nearest', 'wrap'))
    return f/f.std()
pat = np.where(LAND, 1.45, 0.75)*(1 + 2*np.clip((LAT - 55)/30, 0, 1))
pat = pat/float((pat*area).sum()/area.sum())
# Oriental Oscillation SST pattern: the eastern part of the basin, 112 E to 156 W (204 E)
L360 = np.where(LON < 0, LON + 360, LON)
enso = np.exp(-(LAT/8)**2)*np.exp(-((L360 - 185)/22)**2) - 0.35*np.exp(-(LAT/12)**2)*np.exp(-((L360 - 125)/14)**2)
enso = enso*np.where(LAND, 0.4, 1.0)
oi26 = float(OI[-12:].mean()); oi26_ond = float(OI[-3:].mean())
TANOM = (g26*pat + 1.1*enso*oi26 + np.where(LAND, 0.7, 0.3)*(1 + np.clip((np.abs(LAT) - 30)/40, 0, 1))*smooth_noise(25)).astype(np.float32)
TANOM = ndi.gaussian_filter(TANOM, 2, mode=('nearest', 'wrap'))
# precipitation, % of normal
P0 = np.load('ioaa_prec.npz')['ann']
penso = 0.55*np.exp(-(LAT/9)**2)*np.exp(-((L360 - 185)/26)**2) - 0.30*np.exp(-(LAT/14)**2)*np.exp(-((L360 - 128)/18)**2)
noise = smooth_noise(20)*(0.18 + 0.12*np.clip((600 - np.nan_to_num(P0, nan=600))/300, 0, 1))   # review L5: no step on the 300 mm isohyet
PCT = (100*np.exp(penso*oi26 + noise - 0.04*np.clip(TANOM - g26, 0, None))).astype(np.float32)
PCT = np.clip(ndi.gaussian_filter(PCT, 2, mode=('nearest', 'wrap')), 25, 300)        # review C: wraps at the date line
SSTA = np.where(~LAND, g26*0.75 + 1.1*enso*oi26_ond + 0.25*smooth_noise(25), np.nan).astype(np.float32)
# ---------------------------------------------------------------- notable events
NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
NATN = json.load(open('../nations_oil.json'))['names']
nat = []
for i, nm in enumerate(NATN, 1):
    mm = LAND & (NAT == i); A = float(area[mm].sum())
    if A < 5e4: continue
    nat.append(dict(name=nm, t=float((TANOM*area)[mm].sum()/A), p=float((PCT*area)[mm].sum()/A), area=A))
hot = sorted(nat, key=lambda d: -d['t'])[:5]; cold = sorted(nat, key=lambda d: d['t'])[:3]
dry = sorted(nat, key=lambda d: d['p'])[:5]; wet = sorted(nat, key=lambda d: -d['p'])[:5]
MONS = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
def season_hot(d):
    la = np.median(LAT[LAND & (NAT == NATN.index(d['name']) + 1)])
    return rng.choice(['June', 'July', 'August']) if la > 0 else rng.choice(['December', 'January', 'February'])
def season_cold(d):                                                      # review L5: the cold spell in the nation's own winter
    la = np.median(LAT[LAND & (NAT == NATN.index(d['name']) + 1)])
    return rng.choice(['January', 'February']) if la > 0 else rng.choice(['July', 'August'])
events = []
for d in hot[:3]: events.append(dict(kind='Heatwave', where=d['name'], when=str(season_hot(d)), text=f"warmest year on record in places; {d['t']:+.1f} °C for the year"))
for d in dry[:3]: events.append(dict(kind='Drought', where=d['name'], when='the whole year', text=f"{d['p']:.0f} % of the normal rain"))
for d in wet[:2]: events.append(dict(kind='Floods', where=d['name'], when=str(rng.choice(MONS)), text=f"{d['p']:.0f} % of the normal rain in the year"))
for d in cold[:1]: events.append(dict(kind='Cold spell', where=d['name'], when=str(season_cold(d)), text=f"one of the few cool places: {d['t']:+.1f} °C"))
# ---------------------------------------------------------------- tropical cyclones of 2026
from ioaa_cyclone_sim import simulate
TRK, vmax, mo, N, _ = simulate(1, 2026)
CYB = np.load('ioaa_cyclone.npz')['basin']; RJ = json.load(open('ioaa_cyclone_risk.json'))['stats']['basins']
X = TRK[:, 0]; Y = TRK[:, 1]; V = TRK[:, 2]; A_ = TRK[:, 3] > 0
gy0 = np.clip(Y[0].astype(int), 0, H - 1); gx0 = X[0].astype(int) % W
bas = CYB[gy0, gx0]
kt = V/0.5144; ace = 1e-4*np.where(A_ & (kt >= 35), kt**2, 0).sum(0)
iyA = np.clip(Y.astype(int), 0, H - 1); ixA = X.astype(int) % W
storms = []; per = {}
order = np.lexsort((np.arange(N), mo))
for b in RJ: per[b['id']] = 0
for s in order:
    if vmax[s] < 18 or bas[s] == 0: continue
    b = next(bb for bb in RJ if bb['id'] == bas[s])
    k = per[b['id']]; per[b['id']] += 1
    GREEK = ['Alpha', 'Beta', 'Gamma', 'Delta', 'Epsilon', 'Zeta', 'Eta', 'Theta', 'Iota', 'Kappa', 'Lambda', 'Mu', 'Nu', 'Xi', 'Omicron', 'Pi', 'Rho', 'Sigma']
    nm = b['names'][k] if k < len(b['names']) else GREEK[(k - len(b['names'])) % len(GREEK)]       # list used up: Greek letters, as the NHC did
    onl = LAND[iyA[:, s], ixA[:, s]] & A_[:, s]
    lf = np.nonzero(onl[1:] & ~onl[:-1])[0]
    land = None
    if len(lf):
        j = lf[0] + 1; nn = NAT[max(iyA[j, s]-3, 0):iyA[j, s]+4, max(ixA[j, s]-3, 0):ixA[j, s]+4].ravel(); nn = nn[nn > 0]
        land = NATN[int(np.bincount(nn).argmax()) - 1] if len(nn) else 'unclaimed coast'
    cat = int(np.digitize(vmax[s], [33, 43, 50, 58, 70]))
    storms.append(dict(name=nm, basin=b['name'], term=b['term'], month=MONS[int(mo[s])], vmax_kmh=float(vmax[s]*3.6), cat=cat, ace=float(ace[s]), landfall=land))
# review E20: the storms the published sheet names keep their names (same basin type and month, peak wind within 3 %); a
# storm that held one of these names takes the other's
for r in ([] if (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')) else json.load(open('ioaa_names_2026.json'))['cyclones_2026']):
    c = [d for d in storms if d['term'] == r['term'] and d['month'] == r['month'] and abs(d['vmax_kmh']/r['vmax_kmh'] - 1) < 0.03]
    if not c: print('cyclones of 2026: no storm like the recorded', r['name']); continue
    d = min(c, key=lambda d: abs(d['vmax_kmh'] - r['vmax_kmh']))
    if d['name'] == r['name']: continue
    print('cyclones of 2026:', d['name'], '->', r['name'])
    for o in storms:
        if o['basin'] == d['basin'] and o['name'] == r['name']: o['name'] = d['name']
    d['name'] = r['name']
cy = {}
for b in RJ:
    ss = [d for d in storms if d['basin'] == b['name']]
    cy[b['name']] = dict(term=b['term'], storms=len(ss), hurricanes=sum(d['cat'] >= 1 for d in ss), major=sum(d['cat'] >= 3 for d in ss), ace=sum(d['ace'] for d in ss),
                         normal_storms=b.get('storms_year', None), normal_ace=b['ace'], strongest=max(ss, key=lambda d: d['vmax_kmh']) if ss else None)
st = dict(g26=g26, g26_pre=g26_pre, rank=rank, warmest=warmest, oi26=oi26, oi26_ond=oi26_ond,
          phase='warm event' if oi26_ond >= 0.5 else ('cold event' if oi26_ond <= -0.5 else 'neutral'),
          land=float((TANOM*area)[LAND].sum()/area[LAND].sum()), ocean=float((TANOM*area)[~LAND].sum()/area[~LAND].sum()),
          erupt=erupt, co2=float(C[-1]), events=events, hot=hot, dry=dry, wet=wet, cyclones=cy,
          storms=sorted(storms, key=lambda d: -d['vmax_kmh'])[:10], n_storms=len(storms),
          earth=dict(src='NOAA NCEI Global Climate Report; WMO State of the Global Climate 2024', y2024_pre=1.55, y2024_ref=0.6))
np.savez_compressed('ioaa_soc.npz', tanom=TANOM, pct=PCT, ssta=SSTA, years=years, gt_ref=GT_ref.astype(np.float32), gt_pre=GT_pre.astype(np.float32),
                    oi=OI.astype(np.float32), fvol=F_vol.astype(np.float32))
json.dump(dict(stats=st), open('ioaa_soc.json', 'w'), indent=1, ensure_ascii=False, default=float)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items() if k in ('g26', 'g26_pre', 'rank', 'warmest', 'oi26', 'oi26_ond', 'phase', 'land', 'ocean', 'erupt', 'co2', 'n_storms')})
print('hot', [(d['name'], round(d['t'], 1)) for d in hot]); print('dry', [(d['name'], round(d['p'])) for d in dry]); print('wet', [(d['name'], round(d['p'])) for d in wet])
for k, v in cy.items(): print(k, v['storms'], v['hurricanes'], v['major'], round(v['ace']), v['strongest'] and (v['strongest']['name'], round(v['strongest']['vmax_kmh']), v['strongest']['landfall']))
print('series 1900, 1950, 2000, 2026 (pre)', [round(float(GT_pre[list(years).index(y)]), 2) for y in (1900, 1950, 2000, 2026)])
