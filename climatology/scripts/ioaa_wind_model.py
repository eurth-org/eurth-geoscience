"""IOAA Climate Atlas of Eurth, Plate 3b: surface winds in January and July.

Wind at 10 m from the sea-level pressure of Plate 3a (ioaa_slp.npz) with the steady linear boundary-layer balance
    i f V = G - r V   ->   V = A G / (r + i f)
(V = u + iv, G = pressure-gradient force per unit mass, f = Coriolis parameter, r = surface friction). The balance gives
geostrophic flow turned across the isobars toward low pressure (about 20 degrees over the sea, 35 over land) and
pressure-gradient flow at the equator. Friction rises near the equator (deep mixing of the trade-wind layer) and over
land; A scales the mean speed over the oceans to the Earth's 7 m/s.
Katabatic winds: downslope flow on the southern ice sheet, turned 40 degrees to the left by the Coriolis force,
strongest in the polar winter. Monsoons: seasonal reversal of the wind (Ramage 1971: at least 120 degrees between
January and July, both at least 3.0 m/s, within 38 degrees of the equator over land and 30 at sea). Local winds of the foehn, bora and sirocco
types are located from the relief, the winds and the temperatures, and named after the nearest place of the map.
"""
from ioaa_kmap import kmap
import numpy as np, json, cv2, os, re
from scipy import ndimage as ndi

D = np.load('ioaa_slp.npz'); PJ, PU = D['jan'].astype(np.float64), D['jul'].astype(np.float64)
H, W = PJ.shape
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W))
ELV = cv2.resize(np.load('ioaa_elev.npy').astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
LAND = cv2.resize((np.load('lv_new.npy') >= 1).astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0
ELV = np.where(LAND, ELV, 0)
K = kmap(W, H)
TMON = np.load('ioaa_t.npz')['mon'].astype(np.float32)
TJ, TU = TMON[0], TMON[6]
Re = 6.371e6; RHO = 1.22; OM = 7.292e-5
dy = np.pi*Re/H; dx = 2*np.pi*Re/W*np.cos(np.radians(LAT))
fcor = 2*OM*np.sin(np.radians(LAT))
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))

def gradient(P):
    Ps = sm(P*100.0, 3)                                                   # Pa
    gx = (np.roll(Ps, -1, 1) - np.roll(Ps, 1, 1))/(2*dx)
    gy = np.zeros_like(Ps); gy[1:-1] = (Ps[:-2] - Ps[2:])/(2*dy)          # row 0 is north
    return gx, gy

landf = sm(LAND.astype(float), 4)
R0 = (3.5e-5*(1 - landf) + 7.0e-5*landf)*(1 + 0.6*np.exp(-(LAT/11.0)**2))
def balance(P):
    gx, gy = gradient(P)
    G = -(gx + 1j*gy)/RHO
    V = G/(R0 + 1j*fcor)
    return V

VJ0, VU0 = balance(PJ), balance(PU)
ocean = ~LAND & (np.abs(LAT) < 70)
cw = np.cos(np.radians(LAT))
# calibration by latitude to the Earth's mean surface zonal wind over the oceans (m/s, annual; trades and westerlies),
# as for the temperature: the diagnostic pressure field is smoother than the real one, most of all in the trade-wind belts
OBS_WL = np.array([80, 70, 60, 50, 40, 30, 20, 10, 0, -10, -20, -30, -40, -50, -60, -70, -80])
OBS_WU = np.array([-1, -1.5, 1, 4.5, 4, 0.5, -4.5, -5, -3, -5.5, -5.5, -0.5, 5.5, 8.5, 5, -2, -3])
def zon(F, m): return np.array([F[r][m[r]].mean() if m[r].any() else np.nan for r in range(H)])
uA = zon(((VJ0 + VU0)/2).real, ~LAND)
mod = np.interp(OBS_WL[::-1], lat[::-1], ndi.gaussian_filter1d(np.nan_to_num(uA), 10)[::-1])[::-1]
rat = np.where((np.abs(mod) > 0.8) & (np.sign(mod) == np.sign(OBS_WU)) & (np.abs(OBS_WU) >= 1), OBS_WU/np.where(mod == 0, 1, mod), np.nan)
ok_ = np.isfinite(rat); rat = np.clip(np.interp(OBS_WL[::-1], OBS_WL[ok_][::-1], rat[ok_][::-1])[::-1], 0.8, 2.0)
A_lat = ndi.gaussian_filter1d(np.interp(lat[::-1], OBS_WL[::-1], rat[::-1])[::-1], 25)
A = A_lat[:, None]
print('wind calibration factor by latitude', dict(zip(OBS_WL.tolist(), np.round(rat, 2).tolist())))
VJ, VU = A*VJ0, A*VU0
def soft(V, c=11.0): a = np.abs(V); return V*np.where(a > 0, c*np.tanh(a/c)/np.maximum(a, 1e-9), 1)
VJ, VU = soft(VJ), soft(VU)          # no mean wind above about 11 m/s outside the katabatic flows
# roughness of land beyond the friction of the balance: speeds over land and high ground
rough = np.where(LAND, 0.6 + 0.1*np.clip(ELV/3000, 0, 1), 1.0)          # high, exposed ground is windier (review J, smaller items)
VJ, VU = VJ*rough, VU*rough
# ---------------------------------------------------------------- katabatic winds on the southern ice sheet
ICE = LAND & (LAT < -50) & ((K == 29) | (LAT < -62))
hs = sm(ELV, 20)                                                          # broad slopes (the map's bands are terraces)
hx = (np.roll(hs, -1, 1) - np.roll(hs, 1, 1))/(2*dx); hy = np.zeros_like(hs); hy[1:-1] = (hs[:-2] - hs[2:])/(2*dy)
slope = np.hypot(hx, hy)
down = -(hx + 1j*hy)/np.maximum(slope, 1e-9)
down = down*np.exp(1j*np.radians(40))                                    # turned to the left (southern hemisphere)
kat = np.clip(slope/0.002, 0, 1.6)*sm(ICE.astype(float), 3)
VKJ, VKU = 2.5*kat*down, 6.0*kat*down                                     # January polar summer, July polar winter
wi = sm(ICE.astype(float), 2)
VJ = VJ*(1 - 0.5*wi) + VKJ; VU = VU*(1 - 0.5*wi) + VKU
# review E19 (AGENTS.md rule 1): Tavok's values are those of the published issue of 24 December 2026 (tavok_lock.py)
from tavok_lock import lock_array
VJ = lock_array(VJ.real, 'wind', 'uj') + 1j*lock_array(VJ.imag, 'wind', 'vj'); VU = lock_array(VU.real, 'wind', 'uu') + 1j*lock_array(VU.imag, 'wind', 'vu')
# mean wind speed: the climatological (vector) wind plus the passing weather systems, sqrt(|V|^2 + s^2); s is the
# transient wind of the Earth, about 2.5 m/s in the tropics and 6 m/s in the storm tracks, 45 % less over land;
# its amplitude is set so that the mean speed over the oceans is the Earth's 7 m/s
sig0 = 2.5 + 4.0*np.exp(-((np.abs(LAT) - 50)/14)**2)
sig0 = sig0*np.where(LAND, 0.55, 1.0)
# review J11: the passing weather systems are about a fifth stronger in each hemisphere's winter than in its summer
_hw = 0.2*np.clip(LAT/30.0, -1, 1)
sigJ, sigU = sig0*(1 + _hw), sig0*(1 - _hw)
def spd(V, a, sg=None): return np.sqrt(np.abs(V)**2 + (a*(sig0 if sg is None else sg))**2)
from scipy.optimize import brentq
aS = brentq(lambda a: float(((spd(VJ, a, sigJ) + spd(VU, a, sigU))/2*cw)[ocean].sum()/cw[ocean].sum()) - 7.0, 0.05, 3.0)
SJ, SU = lock_array(spd(VJ, aS, sigJ), 'wind', 'sj'), lock_array(spd(VU, aS, sigU), 'wind', 'su')
# ---------------------------------------------------------------- monsoons
ang = np.degrees(np.abs(np.angle(VU/np.where(np.abs(VJ) > 0, VJ, 1))))
aJ, aU = np.abs(VJ), np.abs(VU)
MONS = (ang >= 120) & (aJ >= 3.0) & (aU >= 3.0) & (np.abs(LAT) <= 38) & (landf > 0.05) | \
       (ang >= 120) & (aJ >= 3.0) & (aU >= 3.0) & (np.abs(LAT) <= 30)
MONS = ndi.binary_opening(ndi.binary_closing(MONS, iterations=4), iterations=3)
MONS = sm(MONS.astype(float), 3) > 0.5
# ---------------------------------------------------------------- local winds
labels = json.load(open('map_labels.json' if os.path.exists('map_labels.json') else '../map_labels.json'))
def clean(n):
    n = re.sub(r'\(.*?\)', '', n).replace('*', '').strip(); n = re.sub(r'\s+', ' ', n)
    return n.title() if n.isupper() else n
PLACES = [(clean(d['name']), d['x']*W/4000, d['y']*H/2000) for d in labels['places']] + \
         [(clean(d['name']), d['x']*W/4000, d['y']*H/2000) for d in labels['nations'] if 'RESERVED' not in d['name']]
def sea_name(n):
    n = clean(n)
    for w in (' Sea', ' Bay', ' Bight', ' Lake', ' Strait', ' Passage', ' Deep'):
        if n.endswith(w): n = n[:-len(w)]
    n = re.sub(r"^(Gulf of|Lake|Baie d'|Bahia del) ?", '', n).replace('- ', '').strip()
    return n.split()[-1] if len(n.split()) > 2 else n
SEAS = [(sea_name(d['name']), d['x']*W/4000, d['y']*H/2000) for d in labels['seas'] if 'Unnamed' not in d['name'] and 'Sanctuary' not in d['name']]
def dist_km(x1, y1, x2, y2):
    la1, la2 = np.radians(90 - (y1 + 0.5)*180/H), np.radians(90 - (y2 + 0.5)*180/H)
    dl = np.radians((x2 - x1)*360/W); dl = (dl + np.pi) % (2*np.pi) - np.pi
    return 6371*np.arccos(np.clip(np.sin(la1)*np.sin(la2) + np.cos(la1)*np.cos(la2)*np.cos(dl), -1, 1))
used_names = set()
def place_name(i, j):
    for n, x, y in sorted(PLACES, key=lambda t: dist_km(j, i, t[1], t[2])):
        if n not in used_names and dist_km(j, i, x, y) < 1200:
            used_names.add(n); return n
    for n, x, y in sorted(SEAS, key=lambda t: dist_km(j, i, t[1], t[2])):
        if n not in used_names:
            used_names.add(n); return n
    return None
def upwind(F, V, i, j, km):
    """value of F at `km` upwind of (i, j)."""
    s = np.abs(V[i, j])
    if s < 1e-6: return F[i, j]
    e = V[i, j]/s
    px = km*1000/dx[i, 0]; py = km*1000/dy
    jj = int(round(j - e.real*px)) % W; ii = int(np.clip(round(i + e.imag*py), 0, H - 1))
    return F[ii, jj]
def pick(score, n, sep=1500):
    out = []; S = np.where(np.isfinite(score), score, 0)
    for k in np.argsort(S.ravel())[::-1][:20000]:
        i, j = divmod(int(k), W)
        if S[i, j] <= 0: break
        if all(dist_km(j, i, b, a) > sep for a, b, _ in out): out.append((i, j, float(S[i, j])))
        if len(out) == n: break
    return out
dsea = ndi.distance_transform_edt(LAND)*20.0          # km (0.18 degree grid)
LOCAL = []
for mon, V, T, winter_n in (('January', VJ, TJ, True), ('July', VU, TU, False)):
    S = np.abs(V)
    winter = (LAT > 0) == winter_n
    # foehn: dry warm downslope wind on the lee of high ranges, in the winter half-year
    sc = np.full((H, W), np.nan)
    ii, jj = np.nonzero(LAND & ~ICE & winter & (ELV < 1500) & (ELV > 100) & (S > 3) & (np.abs(LAT) > 25) & (np.abs(LAT) < 65))
    for i, j in zip(ii[::7], jj[::7]):
        drop = upwind(ELV, V, i, j, 80) - ELV[i, j]
        if drop > 1500: sc[i, j] = drop*S[i, j]
    for i, j, v in pick(sc, 2):
        LOCAL.append(dict(type='foehn', month=mon, i=int(i), j=int(j), speed=float(S[i, j]),
                          note='warm, dry downslope wind in the lee of the range, winter and spring'))
    # bora / mistral: cold air from a winter high falling through the mountains to a warmer sea
    sc = np.full((H, W), np.nan)
    ii, jj = np.nonzero(LAND & ~ICE & winter & (dsea < 40) & (S > 4) & (np.abs(LAT) > 28) & (np.abs(LAT) < 62))
    for i, j in zip(ii[::5], jj[::5]):
        cold = T[i, j] - upwind(T, V, i, j, 300); hi = upwind(ELV, V, i, j, 120)
        downsea = upwind(LAND.astype(float), -V, i, j, 60) < 0.5
        if cold > 6 and hi > 700 and downsea: sc[i, j] = cold*S[i, j]
    for i, j, v in pick(sc, 2):
        LOCAL.append(dict(type='bora', month=mon, i=int(i), j=int(j), speed=float(S[i, j]),
                          note='cold, gusty fall wind through the mountains to the coast, winter'))
    # sirocco: hot, dusty wind blowing from a desert to the sea, late spring and summer
    sc = np.full((H, W), np.nan)
    ii, jj = np.nonzero(~winter & (dsea < 60) & LAND & (S > 3) & (np.abs(LAT) > 18) & (np.abs(LAT) < 45))
    for i, j in zip(ii[::5], jj[::5]):
        hot = upwind(T, V, i, j, 400) - T[i, j]; des = upwind(((K == 3) | (K == 5)).astype(float), V, i, j, 400)
        downsea = upwind(LAND.astype(float), -V, i, j, 80) < 0.5
        if des > 0.5 and hot > 3 and downsea: sc[i, j] = hot*S[i, j]
    for i, j, v in pick(sc, 2):
        LOCAL.append(dict(type='sirocco', month=mon, i=int(i), j=int(j), speed=float(S[i, j]),
                          note='hot, dusty wind from the desert, late spring and summer'))
# katabatic: the two strongest coastal outflows of the southern ice sheet (July)
sc = np.where(ICE & (dsea < 120), np.abs(VKU), np.nan)
for i, j, v in pick(sc, 2, sep=3000):
    LOCAL.append(dict(type='katabatic', month='July', i=int(i), j=int(j), speed=float(SU[i, j]),
                      note='cold downslope wind off the ice sheet, strongest in the polar night'))
# de-duplicate across months and name
final = []
for c in sorted(LOCAL, key=lambda c: -c['speed']):
    if any(dist_km(c['j'], c['i'], d['j'], d['i']) < 800 and d['type'] == c['type'] for d in final): continue
    final.append(c)
# review E20: the winds of the published issue keep their names and places; speed and direction are the model's
REC = None if (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')) else json.load(open('ioaa_names_2026.json'))
NOTE = {'foehn': 'warm, dry downslope wind in the lee of the range, winter and spring',
        'bora': 'cold, gusty fall wind through the mountains to the coast, winter',
        'katabatic': 'cold downslope wind off the ice sheet, strongest in the polar night'}
if REC:
    final = []
    for r in REC['local_winds']:
        V_, S_ = (VJ, SJ) if r['month'] == 'January' else (VU, SU)
        final.append(dict(type=r['type'], month=r['month'], i=r['i'], j=r['j'], note=NOTE[r['type']], name=r['name'],
                          speed=float(S_[r['i'], r['j']] if r['type'] == 'katabatic' else abs(V_[r['i'], r['j']]))))
    final.sort(key=lambda c: -c['speed'])
TYPE = {'foehn': 'Foehn', 'bora': 'Bora', 'sirocco': 'Sirocco', 'katabatic': 'Katabatic'}
for c in final:
    c['lat'] = float(lat[c['i']]); c['lon'] = float(lon[c['j']])
    if 'name' in c: pass
    elif c['type'] == 'katabatic':
        n = None
        for nn, x, y in sorted(SEAS, key=lambda t: dist_km(c['j'], c['i'], t[1], t[2])):
            if nn not in used_names: n = nn; used_names.add(nn); break
        c['name'] = f"Antargis Katabatic ({n} coast)" if n else 'Antargis Katabatic'
    else:
        n = place_name(c['i'], c['j']); c['name'] = f"{n} {TYPE[c['type']]}" if n else f"{TYPE[c['type']]}"
    u, v = (VJ if c['month'] == 'January' else VU)[c['i'], c['j']].real, (VJ if c['month'] == 'January' else VU)[c['i'], c['j']].imag
    c['from_deg'] = float((np.degrees(np.arctan2(-u, -v)) + 360) % 360)
# ---------------------------------------------------------------- statistics
def zon(F, m): return np.array([F[r][m[r]].mean() if m[r].any() else np.nan for r in range(H)])
oc = ~LAND
uJ, uU = zon(VJ.real, oc), zon(VU.real, oc)
ua = (uJ + uU)/2
def lat_of(sel, f): k = np.nanargmin(np.where(sel, f, np.nan)); return float(lat[k]), float(ua[k])
tn = lat_of((lat > 0) & (lat < 30), ua); ts = lat_of((lat < 0) & (lat > -30), ua)
wn = lat_of((lat > 30) & (lat < 70), -ua); ws = lat_of((lat < -30) & (lat > -70), -ua)
def mean(F, m): return float((F*cw)[m].sum()/(cw[m].sum()))
SA = (SJ + SU)/2
st = dict(transient_scale=aS, ocean=mean(SA, ~LAND), land=mean(SA, LAND & ~ICE), ice=mean(SA, ICE),
          trades_n=(tn[0], -tn[1]), trades_s=(ts[0], -ts[1]), west_n=(wn[0], -wn[1]), west_s=(ws[0], -ws[1]),
          max_ocean=float(SA[~LAND].max()), max_ocean_at=[float(lat[np.unravel_index(np.argmax(np.where(~LAND, SA, 0)), SA.shape)[0]]),
                                                         float(lon[np.unravel_index(np.argmax(np.where(~LAND, SA, 0)), SA.shape)[1]])],
          max_kat=float(np.abs(VKU).max()), monsoon_land_pct=100*mean(MONS.astype(float), LAND),
          monsoon_area_mkm2=float((MONS*cw).sum()*(np.pi*6371/H)*(2*np.pi*6371/W)/1e6))
np.savez_compressed('ioaa_wind.npz', uj=VJ.real.astype(np.float32), vj=VJ.imag.astype(np.float32), uu=VU.real.astype(np.float32),
                    vu=VU.imag.astype(np.float32), sj=SJ.astype(np.float32), su=SU.astype(np.float32), monsoon=MONS, ice=ICE)
json.dump(dict(stats=st, local=final, zonal_lat=lat[::5].tolist(), zonal_u_jan=np.nan_to_num(uJ[::5]).tolist(),
               zonal_u_jul=np.nan_to_num(uU[::5]).tolist()), open('ioaa_wind.json', 'w'), indent=1)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items()})
for c in final:
    print(f"{c['name']:28s} {c['type']:9s} {c['month']:8s} {c['lat']:6.1f} {c['lon']:7.1f} {c['speed']:5.1f} m/s from {c['from_deg']:5.0f}")
