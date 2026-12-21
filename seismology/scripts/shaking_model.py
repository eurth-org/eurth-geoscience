# SIM 2026-17a - Expected shaking: a probabilistic seismic hazard model of Eurth.
# Sources come from the plate model of SIM 2026-1 as in SIM 2026-4 (same boundary samples,
# same maximum magnitudes), but their earthquake rates are set by moment balance
# (Kostrov, 1974; Bird and Kagan, 2004): moment rate = rigidity x coupling x seismogenic
# area x slip rate, spent as a truncated Gutenberg-Richter distribution (b = 1) from M 5.0
# to the zone's maximum. Hazard is integrated on a 0.5 degree grid by shaking_core.c.
import numpy as np, json, subprocess, os, time
from shaking_gmpe import median_ln, sigma, IMS
from scipy.special import ndtr
from scipy import ndimage as ndi
t0 = time.time()
# ---------- sources from the plate model (the first half of seismic_model.py) ----------
src = open('seismic_model.py').read().split("EV=np.array(EV)")[0]
def rep(s, a, b):
    assert a in s, a; return s.replace(a, b, 1)
src = rep(src, "LANDICE=(landm|ice)", """LANDICE=(landm|ice)
SP=[]
def _ds(seg,k,c_):
    a=seg[max(k-1,0)]; b=seg[min(k+1,len(seg)-1)]; n=max(min(k+1,len(seg)-1)-max(k-1,0),1)
    dx=(b[0]-a[0]+W/2)%W-W/2; dy=b[1]-a[1]
    return float(np.hypot(dx*10.0075*c_,dy*10.0075)/n)""")
src = rep(src, "                SRC['mega'].append((seg[k,0],seg[k,1],vn[k]))",
          "                SRC['mega'].append((seg[k,0],seg[k,1],vn[k]))\n                SP.append(('mega',seg[k,0],seg[k,1],vn[k],mmax,_ds(seg,k,cl[k]),nn[k,0]*over/(10.0075*cl[k]),nn[k,1]*over/10.0075))")
src = rep(src, "                SRC['coll'].append((seg[k,0],seg[k,1],vn[k]))",
          "                SRC['coll'].append((seg[k,0],seg[k,1],vn[k]))\n                SP.append(('coll',seg[k,0],seg[k,1],vn[k],mmax,_ds(seg,k,cl[k]),nn[k,0]/(10.0075*cl[k]),nn[k,1]/10.0075))")
src = rep(src, "                SRC['trans'].append((seg[k,0],seg[k,1],v[k]))",
          "                SRC['trans'].append((seg[k,0],seg[k,1],v[k]))\n                SP.append(('trans' if land[k] else 'otrans',seg[k,0],seg[k,1],v[k],mmax,_ds(seg,k,cl[k]),0,0))")
src = rep(src, "                SRC[key].append((seg[k,0],seg[k,1],vn[k]))",
          "                SRC[key].append((seg[k,0],seg[k,1],vn[k]))\n                SP.append((key,seg[k,0],seg[k,1],vn[k],7.2 if land[k] else 6.6,_ds(seg,k,cl[k]),0,0))")
src = rep(src, "        SRC['rift'].append((x,y,1.0))", "        SRC['rift'].append((x,y,1.0)); SP.append(('irift',x,y,0.3,6.9,30.0,0,0))")
exec(src)
print('boundary samples', len(SP), f'{time.time()-t0:.0f} s')
# ---------- moment balance ----------
MU = 3.0e10
MB = 5.0 + 0.2*(np.arange(23) + 0.5)                     # magnitude bin centres, 5.1 ... 9.5
M0 = 10**(1.5*MB + 9.05)
def tgr(mmax, b=1.0):
    """share of the events of each bin, for N(M >= 5) = 1"""
    lo = MB - 0.1; hi = np.minimum(MB + 0.1, mmax)
    f = np.where(hi > lo, 10**(-b*(lo - 5.0)) - 10**(-b*(hi - 5.0)), 0.0)
    return f/(1 - 10**(-b*(mmax - 5.0)))
def by_moment(mdot, mmax):
    f = tgr(mmax); return f*mdot/float((f*M0).sum())
COUP = dict(mega=(0.5, None), coll=(0.5, 40), trans=(0.7, 15), otrans=(0.15, 10), rift=(0.4, 12), ridge=(0.05, 6), irift=(0.4, 12))
S = []                                                    # lat, lon, class, rates[23]
def put(x, y, cls, r):
    S.append((90 - (y % H)/H*180, (x % W)/W*360 - 180, cls, r))
for kind, x, y, v, mmax, ds, ux, uy in SP:
    c, wkm = COUP[kind]
    if kind == 'mega':
        wkm = min(100 + 10*v, 200)
        mdot = MU*c*wkm*1e3*ds*1e3*v*0.01
        for off in (20, 70, 120):                            # down-dip on the interface
            put(x + ux*off, y + uy*off, 1, by_moment(mdot/3, mmax))
        for off, cls in ((150, 2), (250, 3), (350, 4)):      # in-slab, 3% of the interface moment
            put(x + ux*off, y + uy*off, cls, by_moment(0.01*mdot, min(mmax, 8.0 if cls < 4 else 7.8)))
    elif kind == 'coll':
        mdot = MU*c*wkm*1e3*ds*1e3*max(v, 0.3)*0.01
        for off in (-100, -50, 0, 50, 100, 150):              # a broad deforming belt
            put(x + ux*off, y + uy*off, 0, by_moment(mdot/6, mmax))
    else:
        mdot = MU*c*wkm*1e3*ds*1e3*max(v, 0.05)*0.01
        put(x, y, 0, by_moment(mdot, mmax))
for vv in D['V']:                                            # volcanic swarms
    put(vv['x'], vv['y'], 0, 0.002*tgr(6.5))
lat_ = np.array([s[0] for s in S], np.float32); order = np.argsort(lat_, kind='stable')
SRCA = np.array([[s[0], s[1], s[2], *s[3]] for s in S], np.float32)[order]
rate = SRCA[:, 3:]
print('sources', len(SRCA), 'rate M>=5 %.0f  M>=6 %.1f  M>=7 %.2f  M>=8 %.3f  M>=9 %.4f a year' %
      tuple(rate[:, MB - 0.1 >= m - 1e-6].sum() for m in (5, 6, 7, 8, 9)))
# ---------- exceedance table ----------
LEV = np.geomspace(0.005, 4.0, 25)
RB = np.arange(121)*5.0
HCL = [(10, 'crustal'), (25, 'interface'), (50, 'slab'), (120, 'slab'), (230, 'slab')]
TAB = np.zeros((5, 3, 23, 121, 25), np.float32)
for ci, (h, kind) in enumerate(HCL):
    L = 10**((-2.477 + 0.585*MB) if kind == 'interface' else (-2.44 + 0.59*MB))   # rupture length, km
    for ii, im in enumerate(IMS):
        sg = sigma(im, kind)
        for mi, m in enumerate(MB):
            R = np.sqrt(np.maximum(RB - L[mi]/4, 0)**2 + h**2)
            mu = median_ln(im, kind, m, R)
            z = (np.log(LEV)[None, :] - mu[:, None])/sg
            p = (ndtr(3) - ndtr(z))/(ndtr(3) - ndtr(-3))   # epsilon truncated at 3 sigma
            TAB[ci, ii, mi] = np.clip(p, 0, 1)
# ---------- sites: the 0.5 degree grid and the capitals ----------
CAP = json.load(open('capitals_2026.json'))['capitals']
glat, glon = np.meshgrid(89.75 - 0.5*np.arange(360), -179.75 + 0.5*np.arange(720), indexing='ij')
sites = np.concatenate([np.stack([glat.ravel(), glon.ravel()], 1),
                        np.array([[90 - c['y']/H*180, c['x']/W*360 - 180] for c in CAP])]).astype(np.float32)
SRCA.tofile('shk_sources.bin'); TAB.tofile('shk_table.bin'); sites.tofile('shk_sites.bin')
if not os.path.exists('shaking_core') or os.path.getmtime('shaking_core') < os.path.getmtime('shaking_core.c'):
    subprocess.run(['gcc', '-O3', '-march=native', '-fopenmp', 'shaking_core.c', '-o', 'shaking_core', '-lm'], check=True)
t1 = time.time()
subprocess.run(['./shaking_core', 'shk_sources.bin', 'shk_table.bin', 'shk_sites.bin', 'shk_out.bin'], check=True)
print(f'hazard integral {time.time()-t1:.0f} s')
OUT = np.fromfile('shk_out.bin', np.float32).reshape(-1, 3, 25)
# intraplate background as an areal source of uniform density around each site (no gridding
# artefacts): M >= 5 at 2e-7 a year per km^2 on land (M max 7.0), 2e-8 at sea (M max 6.5),
# the land share smoothed over about 100 km
w = 2*np.pi*np.maximum(RB, 1.25)*5.0; w[0] = np.pi*2.5**2
K = {mx: np.einsum('m,imrl,r->il', tgr(mx), TAB[0], w) for mx in (7.0, 6.5)}
LI = ndi.zoom(LANDICE.astype(np.float32), (360/H, 720/W), order=1)
LI = ndi.gaussian_filter(LI, 1.8, mode=('nearest', 'wrap'))
li = np.concatenate([LI.ravel(), [LI[min(int((90 - (90 - c['y']/H*180))/0.5), 359), int((c['x']/W*360)/0.5) % 720] for c in CAP]])
OUT += (2e-7*li)[:, None, None]*K[7.0][None] + (2e-8*(1 - li))[:, None, None]*K[6.5][None]
for f in ('shk_sources.bin', 'shk_table.bin', 'shk_sites.bin', 'shk_out.bin'): os.remove(f)
def at_rate(curve, lam):
    """ground motion with annual exceedance rate lam (log-log interpolation of the curve)"""
    c = np.maximum(curve, 1e-12); lc = np.log(c); ll = np.log(lam); lv = np.log(LEV)
    out = np.full(c.shape[0], LEV[0]*0.5)
    for k in range(24):
        hit = (lc[:, k] >= ll) & (lc[:, k + 1] < ll)
        t = (lc[hit, k] - ll)/(lc[hit, k] - lc[hit, k + 1])
        out[hit] = np.exp(lv[k] + t*(lv[k + 1] - lv[k]))
    out[lc[:, -1] >= ll] = LEV[-1]
    return out
L10, L2 = -np.log(0.9)/50, -np.log(0.98)/50                 # 10 % and 2 % in 50 years
RES = {'pga475': at_rate(OUT[:, 0], L10), 'pga2475': at_rate(OUT[:, 0], L2),
       'sa02_2475': at_rate(OUT[:, 1], L2), 'sa10_2475': at_rate(OUT[:, 2], L2)}
ng = 360*720
GRID = {k: v[:ng].reshape(360, 720).astype(np.float32) for k, v in RES.items()}
np.savez_compressed('shaking.npz', **GRID)
CAPV = [dict(c, **{k: round(float(v[ng + i]), 3) for k, v in RES.items()}) for i, c in enumerate(CAP)]
# ---------- nations: share of land with very strong expected shaking ----------
NAT = np.load('nations.npy'); NATN = json.load(open('nations_oil.json'))['names']
up = lambda A: np.exp(ndi.zoom(np.log(A), (H/360, W/720), order=1, mode='grid-wrap'))[:H, :W]
P2 = up(GRID['pga2475']); NATg = NAT if NAT.shape == (H, W) else ndi.zoom(NAT, (H/NAT.shape[0], W/NAT.shape[1]), order=0)
area = np.cos(np.radians(90 - (np.arange(H) + 0.5)/H*180))[:, None]*np.ones((1, W))
NT = []
for i, nm in enumerate(NATN, 1):
    m = (NATg == i) & LANDICE
    if m.sum() < 30: continue
    a = area[m]; v = P2[m]
    NT.append(dict(name=nm, share04=float((a*(v >= 0.4)).sum()/a.sum()), mean=float((a*v).sum()/a.sum()), peak=float(v.max())))
json.dump(dict(capitals=CAPV, nations=NT, levels=LEV.tolist()), open('shaking.json', 'w'), ensure_ascii=False, indent=0)
for k, v in GRID.items(): print(k, 'p50 %.3f p90 %.3f p99 %.3f max %.2f g' % (np.percentile(v, 50), np.percentile(v, 90), np.percentile(v, 99), v.max()))
print(sorted([(round(c['pga2475'], 2), c['capital'], c['nation']) for c in CAPV])[-12:])
print(f'done {time.time()-t0:.0f} s')
