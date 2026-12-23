"""Tropical cyclone genesis and synthetic tracks for Plates 10a-10b (physics described in ioaa_cyclone_model.py)."""
import numpy as np, json, cv2
from scipy import ndimage as ndi
from geodist import geodist                      # km on the sphere (review D)
H, W = 1000, 2000
lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
LAT = lat[:, None]*np.ones((1, W)); area = (np.pi*6371/H)*(2*np.pi*6371/W)*np.cos(np.radians(LAT))
kmy = 180/H*111.2; kmx = np.maximum(kmy*np.cos(np.radians(LAT)), 1.0)
L8 = np.load('lv_new.npy') >= 1
LAND = cv2.resize(L8.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST) > 0; SEA = ~LAND
SST = np.load('ioaa_sst.npz')['mon'].astype(np.float32)
PM = np.load('ioaa_prec_mon.npz')['mon'].astype(np.float32)
WS = np.load('ioaa_wind.npz'); UP = np.load('ioaa_upper.npz')
sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
def monthly(j, u):
    a = 0.5*(j + u); d = 0.5*(j - u)
    return [(a + d*np.cos(2*np.pi*m/12)).astype(np.float32) for m in range(12)]
USF = monthly(WS['uj'], WS['uu']); VSF = monthly(WS['vj'], WS['vu'])
UUP = monthly(UP['uj'], UP['uu']); VUP = monthly(UP['vj'], UP['vu'])
f = 2*7.292e-5*np.sin(np.radians(LAT))
GPI = np.zeros((12, H, W), np.float32); VPOT = np.zeros((12, H, W), np.float32); SHR = np.zeros((12, H, W), np.float32)
for m in range(12):
    sst = np.nan_to_num(SST[m], nan=-2)
    u = sm(USF[m], 4); v = sm(VSF[m], 4)
    dvdx = np.gradient(v, axis=1)/(kmx*1e3); dudy = -np.gradient(u, axis=0)/(kmy*1e3)
    eta = np.abs(f + (dvdx - dudy))
    rh = np.clip(30 + 50*np.tanh(sm(PM[m], 3)/150), 25, 85)
    vpot = np.where(sst > 10, 28.2 + 55.8*np.exp(0.1813*(sst - 30)), 0)
    shear = np.hypot(UUP[m] - USF[m], VUP[m] - VSF[m])
    g = np.minimum(1e5*eta, 6)**1.5*(rh/50)**3*(vpot/70)**3*(1 + 0.1*shear)**-2
    g *= np.clip(sst - 25.5, 0, 1)*np.clip((np.abs(LAT) - 3)/9, 0, 1)**1.5*SEA          # review A23: the Coriolis term grows gradually away from the equator
    GPI[m] = sm(g, 2)*SEA; VPOT[m] = vpot*np.clip((sst - 16.0)/10.5, 0, 1)*SEA                   # review J6: the potential intensity collapses over seas cooler than about 26 C; SHR[m] = shear
k = 85/float((GPI.sum(0)*area).sum())
GEN_AUR = 3.0                                                 # extra storms a year in Aurora's gulf (lore)
GEN = GPI*k                                                   # storms per km2 per month
# Aurora (Dec 2026, lore request): the gulf east and south of Aurora is a shallow warm pool in summer and autumn, like the
# Gulf of Mexico: more storms form there (June to October) and the sea can feed them to category 4. Added after the
# calibration, so the rest of the planet keeps its storms.
_NATN = json.load(open('../nations_oil.json'))['names']
_NAT = cv2.resize(np.load('../nations.npy').astype(np.int16), (W, H), interpolation=cv2.INTER_NEAREST)
_AUR = LAND & (_NAT == _NATN.index('Aurora') + 1)
_d = geodist(~(~_AUR), 4000.0)
GULF = sm((SEA & (_d < 700) & (LAT > 15) & (LAT < 33)).astype(np.float32), 3)*SEA
GGEN = sm((SEA & (_d < 450) & (LAT > 24) & (LAT < 32)).astype(np.float32), 3)*SEA   # where the extra storms form: off Aurora's coast
for m in range(5, 10):
    w = GULF*(1.0 if 6 <= m <= 8 else 0.6)
    VPOT[m] = np.maximum(VPOT[m], 88.0*w)
    GEN[m] += GGEN*(1.0 if 6 <= m <= 8 else 0.6)*GEN_AUR/float((GGEN*area).sum())/4.2
def simulate(YEARS, seed):
    """Synthetic record of YEARS years (seed of the random generator); returns the fixes (steps x [x, y, V, alive] x storms),
    the lifetime maximum wind, the genesis month of each storm and the generator (for later draws)."""
    rng = np.random.default_rng(seed)
    N = int(rng.poisson(float((GEN.sum(0)*area).sum())*YEARS))      # 85 a year, plus the lore storms
    flat = GEN.reshape(-1)*area.reshape(1, -1).repeat(12, 0).reshape(-1)
    idx = rng.choice(flat.size, N, p=flat/flat.sum())
    mo = idx//(H*W); rem = idx % (H*W); py = (rem//W + rng.random(N) - 0.5).astype(np.float64); px = (rem % W + rng.random(N) - 0.5).astype(np.float64)
    NU = np.zeros(N); NV = np.zeros(N)
    EFF = rng.beta(3.6, 2.0, N)                                   # share of the potential intensity a storm can reach
    V = np.full(N, 17.5); alive = np.ones(N, bool); vmax = V.copy(); dt = 6*3600
    SSTs = [np.nan_to_num(s, nan=-2) for s in SST]
    TRK = []                                                     # list of (step, x, y, V, alive)
    fy = np.sign(lat)
    hem0 = np.sign(lat[np.clip(py.astype(int), 0, H - 1)]); hem0[hem0 == 0] = 1   # hemisphere of genesis: storms do not cross the equator
    for s in range(160):                                         # up to 40 days
        iy = np.clip(py.astype(int), 0, H - 1); ix = px.astype(int) % W
        mm = (mo + (s*6)//(24*30)) % 12
        us = np.array([USF[m_][y_, x_] for m_, y_, x_ in zip(mm, iy, ix)]) if False else None
        u_sf = np.choose(mm, [USF[m_][iy, ix] for m_ in range(12)]); v_sf = np.choose(mm, [VSF[m_][iy, ix] for m_ in range(12)])
        u_up = np.choose(mm, [UUP[m_][iy, ix] for m_ in range(12)]); v_up = np.choose(mm, [VUP[m_][iy, ix] for m_ in range(12)])
        sst = np.choose(mm, [SSTs[m_][iy, ix] for m_ in range(12)]); vp = np.choose(mm, [VPOT[m_][iy, ix] for m_ in range(12)])
        sh = np.hypot(u_up - u_sf, v_up - v_sf)
        g_ = GULF[iy, ix]*((mm >= 5) & (mm <= 9))                     # Aurora's gulf: an upper ridge in summer, weak shear and slow steering
        sh = sh*(1 - 0.75*g_)
        hem = hem0
        NU = 0.9*NU + rng.normal(0, 0.6, N); NV = 0.9*NV + rng.normal(0, 0.6, N)          # red noise of the steering
        us_ = 0.55*u_sf + 0.30*u_up - 1.0 + NU; vs_ = 0.15*v_sf + 0.30*v_up + 2.5*hem + NV
        us_ = (1 - g_)*us_ + g_*(-4.5 + 0.5*NU); vs_ = (1 - g_)*vs_ + g_*(1.8*hem + 0.5*NV)   # easterlies under the summer ridge: west-northwest
        land = LAND[iy, ix]
        target = np.where(land, 8.0,                                       # review J7: decay over land (Kaplan and DeMaria, 1995)
                           np.maximum(vp*EFF*np.clip(1 - sh/60, 0.35, 1)*np.exp(-np.maximum(s*dt/86400 - 6.0, 0)/4.0), 0))   # cold wake and dry air after 6 days: e-folding 4 days
        rate = np.where(land, dt/(16*3600), np.where(target > V, dt/((2.0 - 1.4*g_)*86400), dt/(3.0*86400)))   # rapid intensification over the gulf
        V = np.where(alive, V + (target - V)*np.minimum(rate, 1) + rng.normal(0, 0.7, N)*alive, V)
        vmax = np.maximum(vmax, np.where(alive, V, 0))
        TRK.append(np.stack([px.copy(), py.copy(), V.copy(), alive.copy()]).astype(np.float32))
        dead = (V < 13) & (s > 2) | ((np.abs(lat[iy]) > 30) & (sst < 18) & ~land) | (np.abs(lat[iy]) > 60) | (lat[iy]*hem0 < 4.0)   # no Coriolis force near the equator: the vortex dies
        alive &= ~dead
        if not alive.any(): break
        px = (px + us_*dt/1e3/kmx[iy, 0]) % W; py = np.clip(py - vs_*dt/1e3/kmy, 0, H - 1)
    TRK = np.stack(TRK)                                          # steps x 4 x N
    return TRK, vmax, mo, N, rng
