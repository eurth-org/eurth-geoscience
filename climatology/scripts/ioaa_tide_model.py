"""IOAA Climate Atlas of Eurth, Plate 15: tides (in the manner of the NOAA Ocean Service tide products).

The Mun is identical to the Moon and the San to the Sun, so the tidal forcing is the Earth's. The four main constituents
are solved one at a time with the linear shallow-water equations on a 0.5-degree global grid (ioaa_tide_core.c; C grid,
forward-backward time steps of 30 s, 10 days, harmonic analysis of the last two days), forced by the equilibrium tide
with the Love numbers (1 + k - h = 0.69), with self-attraction and loading (0.9 g grad eta), bottom friction 0.0025 m/s
(linear) and a weak damping of 1/(4 days) for the loss to internal tides (Egbert and Ray, 2000); the open ocean beyond
76 degrees is closed. Depths: the ocean of Plate 4c (from the age of the sea floor) and the continental shelf of the IGS
map, falling from the coast to 140 m at its edge (Plate 11).
- M2 co-tidal chart: amplitude, co-tidal lines (phase every 30 degrees) and amphidromic points (where the amplitude
  vanishes and all the co-tidal lines meet).
- Tidal range at the coast: mean range 2 M2; spring range 2 (M2 + S2).
- Tide type by the form factor F = (K1 + O1)/(M2 + S2) (Courtier, 1938): under 0.25 semidiurnal, 0.25-1.5 mixed mainly
  semidiurnal, 1.5-3 mixed mainly diurnal, over 3 diurnal.
- Tidal currents: speed of the M2 + S2 current at spring tide; tidal stream sites where it is 1 m/s or more on the shelf.
"""
import numpy as np, json, cv2, ctypes, os, subprocess, time
from scipy import ndimage as ndi
HERE = os.path.dirname(os.path.realpath(__file__))
SO = '/tmp/ioaa_tide_core.so'
subprocess.run(['gcc', '-O3', '-march=native', '-fopenmp', '-shared', '-fPIC', os.path.join(HERE, 'ioaa_tide_core.c'), '-o', SO, '-lm'], check=True)
lib = ctypes.CDLL(SO); fp = np.ctypeslib.ndpointer(np.float32, flags='C_CONTIGUOUS'); bp = np.ctypeslib.ndpointer(np.uint8, flags='C_CONTIGUOUS')
lib.solve.argtypes = [ctypes.c_int, ctypes.c_int, fp, fp, bp, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int,
                      ctypes.c_double, ctypes.c_double, fp, fp, fp]
NY, NX = 360, 720
latc = (90 - (np.arange(NY) + 0.5)*180/NY).astype(np.float32)[::-1].copy()          # south to north
L8 = np.load('lv_new.npy') >= 1
# depth: deep ocean (Plate 4c) and shelf
DEP = np.load('ioaa_deep.npz')['depth'].astype(np.float32)                         # 1000 x 2000
SH8 = np.load('shelf.npy') & ~L8
d1 = ndi.distance_transform_edt(~L8); d2 = ndi.distance_transform_edt(L8 | SH8)
SHD = np.where(SH8, 10 + 130*d1/np.maximum(d1 + d2, 1), np.nan).astype(np.float32)
del d1, d2
sea8 = (~L8).astype(np.float32)
seaf = cv2.resize(sea8, (NX, NY), interpolation=cv2.INTER_AREA)
shf = cv2.resize(np.nan_to_num(SHD, nan=0)*SH8, (NX, NY), interpolation=cv2.INTER_AREA)/np.maximum(cv2.resize(SH8.astype(np.float32), (NX, NY), interpolation=cv2.INTER_AREA), 1e-6)
shfrac = cv2.resize(SH8.astype(np.float32), (NX, NY), interpolation=cv2.INTER_AREA)/np.maximum(seaf, 1e-6)
deep = cv2.resize(DEP, (NX, NY), interpolation=cv2.INTER_AREA)/np.maximum(cv2.resize((DEP > 0).astype(np.float32), (NX, NY), interpolation=cv2.INTER_AREA), 1e-6)
Hg = np.where(shfrac > 0.5, shf, np.maximum(deep, 50))
Hg = np.flipud(Hg).astype(np.float32).copy()                                       # south to north
WET = np.flipud(seaf >= 0.5).copy()
WET &= (np.abs(latc) <= 76)[:, None]                                              # 82 degrees (review A11) made a polar diurnal mode grow over the 10 days (second check S5): kept at 76
# keep the world ocean only (no isolated cells)
lab, n = ndi.label(WET); sz = np.bincount(lab.ravel()); sz[0] = 0; WET = (lab == sz.argmax()) | np.isin(lab, np.nonzero(sz > 200)[0])
Hg = np.where(WET, np.clip(Hg, 10, 7000), 0).astype(np.float32)
WETu = WET.astype(np.uint8).copy()
CONS = {'M2': (0.2427*0.69, 2*np.pi/(12.4206*3600), 2), 'S2': (0.1129*0.69, 2*np.pi/(12.0*3600), 2),
        'K1': (0.1415*0.69, 2*np.pi/(23.9345*3600), 1), 'O1': (0.1005*0.69, 2*np.pi/(25.8193*3600), 1)}
DAYS = 10
# time step by the CFL condition of the shallow-water waves on the narrowest wet cells (review A11: the polar seas)
_dx = 6371e3*np.radians(360/NX)*np.cos(np.radians(latc))[:, None]*np.ones((1, NX))
_c = np.sqrt(9.81*np.maximum(Hg, 10))
DT = float(min(30.0, 0.6*np.min(np.where(WET, _dx/_c, 1e9))/np.sqrt(2)))   # 30 s at 76 degrees
print('tide time step', round(DT, 1), 's')
OUT = {}
for name, (amp, om, sp) in CONS.items():
    per = 2*np.pi/om; nan_ = int(round(np.floor(2*86400/per)*per/DT))
    a = np.zeros(NY*NX, np.float32); ph = np.zeros_like(a); um = np.zeros_like(a)
    t0 = time.time()
    lib.solve(NY, NX, latc, Hg.ravel().copy(), WETu.ravel(), amp, om, sp, DT, int(DAYS*86400/DT), nan_, 2.5e-3, 1/(4*86400.), a, ph, um)
    OUT[name] = (a.reshape(NY, NX), ph.reshape(NY, NX), um.reshape(NY, NX))
    print(name, 'done %.0f s' % (time.time() - t0), 'max amp', float(a.max()), 'median open ocean', float(np.median(a[(Hg.ravel() > 3000)])))
np.savez_compressed('ioaa_tide_raw.npz', **{f'{k}_{q}': OUT[k][i] for k in OUT for i, q in enumerate(('amp', 'pha', 'u'))}, H=Hg, wet=WET, latc=latc)
# ---------------------------------------------------------------- analysis (north up)
fl = lambda A: np.flipud(A)
A = {k: fl(OUT[k][0]) for k in OUT}; P = {k: fl(OUT[k][1]) for k in OUT}; U = {k: fl(OUT[k][2]) for k in OUT}
WN = fl(WET); HN = fl(Hg)
lat = 90 - (np.arange(NY) + 0.5)*180/NY; lon = -180 + (np.arange(NX) + 0.5)*360/NX
F = np.where(WN, (A['K1'] + A['O1'])/np.maximum(A['M2'] + A['S2'], 1e-4), np.nan)
TYPE = np.digitize(np.nan_to_num(F, nan=0), [0.25, 1.5, 3.0]).astype(np.int8)       # 0 semidiurnal ... 3 diurnal
MEAN = 2*A['M2']; SPRING = 2*(A['M2'] + A['S2'])
# great diurnal range for diurnal places: 2 (K1 + O1)
GDR = 2*(A['K1'] + A['O1'])
RANGE = np.where(TYPE >= 2, GDR, MEAN)
CUR = U['M2'] + U['S2']
# amphidromic points: phase winds by 360 degrees round a cell corner
ph = np.radians(P['M2'])
def wrap(d): return (d + np.pi) % (2*np.pi) - np.pi
c = np.zeros((NY - 1, NX)); okc = np.zeros((NY - 1, NX), bool)
p00 = ph[:-1]; p01 = np.roll(ph[:-1], -1, 1); p11 = np.roll(ph[1:], -1, 1); p10 = ph[1:]
c = wrap(p01 - p00) + wrap(p11 - p01) + wrap(p10 - p11) + wrap(p00 - p10)
okc = WN[:-1] & np.roll(WN[:-1], -1, 1) & np.roll(WN[1:], -1, 1) & WN[1:]
deepok = ndi.binary_erosion(WN & (HN > 1000), iterations=3)[:-1] & ndi.binary_erosion(WN & (HN > 1000), iterations=3)[1:]
amph = np.argwhere(okc & deepok & (np.abs(c) > np.pi) & (A['M2'][:-1] < 0.10))
AMPH = []
for j, i in amph:                                                   # one point per 6 degrees
    la_, lo_ = float(lat[j] - 0.25), float(lon[i] + 0.25)
    if any(abs(a_['lat'] - la_) < 6 and abs(((a_['lon'] - lo_ + 180) % 360) - 180) < 6 for a_ in AMPH): continue
    AMPH.append(dict(lat=la_, lon=lo_, sense='anticlockwise' if c[j, i] > 0 else 'clockwise'))
# coastal cells: wet cells next to land
COAST = WN & ndi.binary_dilation(~WN & (np.abs(lat) <= 76)[:, None], iterations=1)
# places
PL = json.load(open('../map_places_2026.json'))['places']
NATN = json.load(open('../nations_oil.json'))['names']
NAT = np.load('../nations.npy')
dco, (cy_, cx_) = ndi.distance_transform_edt(~COAST, return_indices=True)
pl = []
for p in PL:
    x4, y4 = p['x'], p['y']
    gj = int(y4/2000*NY); gi = int(x4/4000*NX) % NX
    if not (0 <= gj < NY) or dco[gj, gi] > 2: continue
    j, i = cy_[gj, gi], cx_[gj, gi]
    yy, xx = int(y4), int(x4); nb = NAT[max(yy-3, 0):yy+4, max(xx-3, 0):xx+4].ravel(); nb = nb[nb > 0]
    nn = int(np.bincount(nb).argmax()) if len(nb) else 0
    pl.append(dict(name=p['name'], nation=NATN[nn - 1] if nn > 0 else '', mean=float(MEAN[j, i]), spring=float(SPRING[j, i]), gdr=float(GDR[j, i]),
                   type=int(TYPE[j, i]), lat=float(lat[j]), lon=float(lon[i])))
SEAS = [(q['x']/2, q['y']/2, q['name']) for q in json.load(open('../map_labels.json'))['seas'] if 'Unnamed' not in q['name'] and 'Sanctuary' not in q['name']]
def sea_name(j, i):
    x4, y4 = (lon[i] + 180)/360*4000, (90 - lat[j])/180*2000
    return min(SEAS, key=lambda q: np.hypot(((q[0] - x4 + 2000) % 4000 - 2000), q[1] - y4))[2]
# largest coastal ranges (local maxima)
cs = np.where(COAST, SPRING, 0); mx = (cs == ndi.maximum_filter(cs, 15)) & (cs > 3)
big = sorted([dict(where=sea_name(j, i), spring=float(SPRING[j, i]), mean=float(MEAN[j, i]), lat=float(lat[j]), lon=float(lon[i])) for j, i in np.argwhere(mx)], key=lambda d: -d['spring'])
seen = set(); bigu = []
for d in big:
    if d['where'] in seen: continue
    seen.add(d['where']); bigu.append(d)
# tidal stream power sites
shelfN = WN & (HN < 200)
cm = np.where(shelfN, CUR, 0); mx2 = (cm == ndi.maximum_filter(cm, 9)) & (cm >= 1.0)
streams = sorted([dict(where=sea_name(j, i), speed=float(CUR[j, i]), power=float(0.5*1025*CUR[j, i]**3/1000*0.42), lat=float(lat[j]), lon=float(lon[i])) for j, i in np.argwhere(mx2)], key=lambda d: -d['speed'])
seen = set(); streamu = []
for d in streams:
    if d['where'] in seen: continue
    seen.add(d['where']); streamu.append(d)
area = (np.pi*6371/NY)*(2*np.pi*6371/NX)*np.cos(np.radians(lat))[:, None]*np.ones((1, NX))
ca = float(COAST.sum())
st = dict(m2_open_median=float(np.median(A['M2'][WN & (HN > 3000)])), m2_max=float(A['M2'][WN].max()), spring_max=float(SPRING[COAST].max()),
          n_amph=len(AMPH), amph=AMPH, type_coast={n_: 100*float((COAST & (TYPE == k)).sum())/ca for k, n_ in enumerate(['semidiurnal', 'mixed semidiurnal', 'mixed diurnal', 'diurnal'])},
          mean_coast=float(np.median(MEAN[COAST])), largest=bigu[:8], streams=streamu[:8], places=sorted(pl, key=lambda d: -d['spring'])[:14],
          earth=dict(src='NOAA Tides and Currents; Egbert and Ray (2000)', fundy=16.3, m2_open=0.3, amph_m2=12))
np.savez_compressed('ioaa_tide.npz', m2a=A['M2'], m2p=P['M2'], s2a=A['S2'], k1a=A['K1'], o1a=A['O1'], F=np.nan_to_num(F, nan=-1).astype(np.float32), type=TYPE,
                    mean=MEAN, spring=SPRING, range=RANGE, cur=CUR, wet=WN, coast=COAST, H=HN)
json.dump(dict(stats=st), open('ioaa_tide.json', 'w'), indent=1, ensure_ascii=False)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in st.items() if not isinstance(v, (list, dict))}, st['type_coast'])
print('largest', [(d['where'], round(d['spring'], 1)) for d in bigu[:8]]); print('streams', [(d['where'], round(d['speed'], 1)) for d in streamu[:8]])
print('places', [(d['name'], d['nation'], round(d['spring'], 1), d['type']) for d in st['places']])
