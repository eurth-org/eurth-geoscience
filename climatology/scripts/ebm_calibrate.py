"""Calibration of the energy-balance model (ebm.py): writes ebm_fit.json.

The first calibration file (December 2026) was never kept in the repository, so a fresh build could not run Plate 1.
This script reconstructs it, from what it gave and was published, so that a rebuild keeps the climate of the Atlas.

Method: five parameters (outgoing radiation intercept A, latitude term of the albedo a2, heat diffusion D, heat capacity
of land C_land, albedo of snow a_snow) are fitted by least squares to three sets of figures. Eurth's figures are always
observed Earth + (model Eurth - model Earth), as in ebm_eurth.py.
1. OLD: Eurth's means as first computed with the lost file (global 15.27, land 10.8, ocean 16.3, hemispheres 16.3 and
   14.3 C: ioaa_t_model.py, README "Model revision"). They were computed before review H6 added the ice under the old
   legend box, so they are compared with the model on that geography (the Koppen map of 19 December, without H6).
2. NOW: what the published Plate 1a (Map-Archive, 24 December) shows of today's geography, which weighs most: the
   global mean 15.14 C (printed 15.1; with its pre-industrial 14.3 and 2025 15.7, all rounded, it lies between 15.13
   and 15.15 C if the sensitivity ratio is 1; H6 lowers the mean by 0.15 C in this model, so sets 1 and 2 agree); land
   minus ocean, and the annual range over land, both set so that ioaa_t_model.py gives back the published plate (its
   table, land 10.3 and ocean 16.4 C, and its two fills, compared cell by cell).
3. The Earth's observed 1991-2020 normals (ebm_eurth.py's OBS) from the model on the Earth, with a small weight: the
   lost fit was made on them, but how well it met them is not known.
A weak pull towards ebm.P holds what these figures leave free. Deterministic: the same inputs give the same file.
Limits (review D20): the fit gives back the published normals, not a climate sensitivity. The albedo of snow comes out
at 0.22, below that of the ground at high latitudes, so the snow feedback of this model has the wrong sign; do not use
it to say how Eurth would answer to another forcing.
The file is kept in climatology/data; EBM_REFIT=1 makes it again.
"""
import numpy as np, json, sys, os
if __name__ == '__main__' and os.path.exists('ebm_fit.json') and not os.environ.get('EBM_REFIT'): raise SystemExit(0)
sys.path.insert(0, '.')
from multiprocessing import Pool
from scipy.optimize import least_squares
from ebm import run, gmean, P, LAT, NX
from ebm_inputs import earth, eurth

OBS = dict(glob=14.38, land=9.4, ocean=16.4, nh=15.0, sh=13.8, jan=12.4, jul=16.2)   # as in ebm_eurth.py
OLD = dict(glob=15.27, land=10.8, ocean=16.3, nh=16.3, sh=14.3)
NOW = dict(glob=15.14, land_ocean=-5.8, land_range=11.1)
W_OLD, W_OBS = 0.2, 0.05
W_NOW = dict(glob=20.0, land_ocean=3.0, land_range=2.0)
MON = np.cumsum([0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
NAMES = ('A', 'a2', 'D', 'C_land', 'a_snow')
X0 = np.array([P['A'], P['a2'], P['D'], np.log(P['C_land']), P['a_snow']])
SCALE = np.array([10.0, 0.05, 0.2, 1.0, 0.1])              # a step of one unit of each, for the prior's weight
START = np.array([208.05, 0.057, 0.430, 14.96, 0.29])           # near the end of a first fit from X0: saves half an hour
PRIOR = 0.03                                               # weight of the pull towards the starting values, per unit step
LO = np.array([150.0, 0.0, 0.05, np.log(1e6), 0.2]); HI = np.array([260.0, 0.5, 2.0, np.log(2e8), 0.8])
NHm = (LAT[:, None] > 0)*np.ones((1, NX))
GEO = None


def params(x):
    return dict(P, A=float(x[0]), a2=float(x[1]), D=float(x[2]), C_land=float(np.exp(x[3])), a_snow=float(x[4]))


def one(job):
    """Means of one run: job = (geography, parameter vector, years)."""
    global GEO
    if GEO is None: GEO = dict(earth=earth(), old=eurth('.', 'cls3_19122026.npy', False), now=eurth('.'))
    g, x, years = job; geo = GEO[g]; L = geo[0]
    out = run(*geo, params(x), years=years, co2=375.0); Ta = out.mean(0)
    M = np.stack([out[MON[m]:MON[m + 1]].mean(0) for m in range(12)])
    return dict(land_range=gmean(M.max(0) - M.min(0), L), glob=gmean(Ta), land=gmean(Ta, L), ocean=gmean(Ta, 1 - L), nh=gmean(Ta, NHm), sh=gmean(Ta, 1 - NHm),
                jan=gmean(out[:31].mean(0)), jul=gmean(out[181:212].mean(0)))


def eurth_now(E, N):
    v = {k: OBS[k] + N[k] - E[k] for k in OLD}
    return dict(v, land_ocean=v['land'] - v['ocean'], land_range=N['land_range'])


def errors(E, U, N):
    n = eurth_now(E, N)
    return ([W_OLD*(OBS[k] + U[k] - E[k] - OLD[k]) for k in OLD] + [W_NOW[k]*(n[k] - NOW[k]) for k in NOW]
            + [W_OBS*(E[k] - OBS[k]) for k in OBS])


if __name__ == '__main__':
    pool = Pool(min(6, os.cpu_count() or 1))
    runs = lambda xs, years: [r for r in np.array(pool.map(one, [(g, x, years) for x in xs for g in ('earth', 'old', 'now')], chunksize=1)).reshape(-1, 3)]
    vec = lambda x, r: np.array(errors(*r) + list(PRIOR*(x - X0)/SCALE))
    def resid(x):
        r = vec(x, runs([x], 15)[0]); print('cost %.5f' % (0.5*(r**2).sum()), np.round(x, 4), flush=True); return r
    def jac(x):
        h = 0.02*SCALE; h = np.where(x + h > HI, -h, h)
        xs = [x] + [x + h*(np.arange(5) == i) for i in range(5)]
        R = [vec(a, r) for a, r in zip(xs, runs(xs, 15))]
        return np.stack([(R[i + 1] - R[0])/h[i] for i in range(5)], 1)
    sol = least_squares(resid, START, jac=jac, bounds=(LO, HI), x_scale=SCALE, xtol=1e-3, ftol=1e-3, max_nfev=30)
    E, U, N = runs([sol.x], 15)[0]
    fit = {k: v for k, v in params(sol.x).items() if k in NAMES}
    fit['earth_model'] = {k: round(v, 3) for k, v in E.items()}
    fit['earth_observed'] = OBS
    fit['eurth_first_geography'] = {k: round(OBS[k] + U[k] - E[k], 3) for k in OLD}
    fit['eurth_first_published'] = OLD
    fit['eurth_now'] = {k: round(v, 3) for k, v in eurth_now(E, N).items()}
    fit['eurth_now_published'] = NOW
    fit['rms_error_earth'] = float(np.sqrt(np.mean([(E[k] - OBS[k])**2 for k in OBS])))
    fit['rms_error_eurth'] = float(np.sqrt(np.mean([(OBS[k] + U[k] - E[k] - OLD[k])**2 for k in OLD])))
    fit['at_bounds'] = [n for n, v, lo, hi in zip(NAMES, sol.x, LO, HI) if min(v - lo, hi - v) < 1e-3*(hi - lo)]
    fit['note'] = ('ebm_calibrate.py: reconstructed on 25 December 2026 from the published means of Eurth, the first file '
                   'having been lost')
    json.dump(fit, open('ebm_fit.json', 'w'), indent=1); print(json.dumps(fit, indent=1))
