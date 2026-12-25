"""Calibration of the energy-balance model (ebm.py) on the real Earth: writes ebm_fit.json.

The first calibration file (ebm_fit.json, made in December 2026) was never kept in the repository, so a fresh build
could not run Plate 1. This script makes it again, in the pipeline of Plate 1a, so that every build can.

Method: five parameters of the model are fitted (outgoing radiation intercept A, the latitude term of the albedo a2,
the heat diffusion D, the heat capacity of land C_land, the albedo of snow a_snow) by least squares, against two sets
of figures:
1. Eurth's 1991-2020 means that the lost calibration gave and the published plates are built on (ebm_eurth.py's
   result, the targets of ioaa_t_model.py): global 15.27, land 10.8, ocean 16.3, northern hemisphere 16.3, southern
   14.3 C (ioaa_t_model.py, README "Model revision"). These weigh most, so that the rebuild keeps the climate that
   was published: the new file reconstructs the lost one rather than making a new climate.
2. The Earth's observed 1991-2020 normals (ebm_eurth.py's OBS), from the model run on the Earth's geography, with a
   smaller weight: a fit to Eurth alone could leave the Earth model, whose difference ebm_eurth.py uses, unphysical.
A weak pull towards the model's own starting values (ebm.P) keeps the parameters these figures do not fix well where
the model started. The fit is deterministic: the same inputs give the same file.
"""
import numpy as np, json, sys
import os as _os
if _os.path.exists('ebm_fit.json') and not _os.environ.get('EBM_REFIT'): raise SystemExit(0)   # kept in climatology/data; EBM_REFIT=1 makes it again
sys.path.insert(0, '.')
from scipy.optimize import least_squares
from ebm import run, gmean, P, LAT, NX
from ebm_inputs import earth, eurth

OBS = dict(glob=14.38, land=9.4, ocean=16.4, nh=15.0, sh=13.8, jan=12.4, jul=16.2)   # as in ebm_eurth.py
PUB = dict(glob=15.27, land=10.8, ocean=16.3, nh=16.3, sh=14.3)                     # Eurth, as published (see above)
W_PUB, W_OBS = 1.0, 0.3
NAMES = ('A', 'a2', 'D', 'C_land', 'a_snow')
X0 = np.array([P['A'], P['a2'], P['D'], np.log(P['C_land']), P['a_snow']])
SCALE = np.array([10.0, 0.05, 0.2, 1.0, 0.1])              # a step of one unit of each, for the prior's weight
PRIOR = 0.1                                                # weight of the pull towards the starting values, per unit step
LO = np.array([150.0, 0.0, 0.05, np.log(2e6), 0.3]); HI = np.array([260.0, 0.5, 2.0, np.log(2e8), 0.8])
YEARS = 10                                                 # spin-up; the ocean's time constant is about 3 years

geo = earth(); L = geo[0]
geoU = eurth('.'); LU = geoU[0]
NHm = (LAT[:, None] > 0)*np.ones((1, NX))


def params(x):
    return dict(P, A=float(x[0]), a2=float(x[1]), D=float(x[2]), C_land=float(np.exp(x[3])), a_snow=float(x[4]))


def diag(out, L=L):
    Ta = out.mean(0)
    return dict(glob=gmean(Ta), land=gmean(Ta, L), ocean=gmean(Ta, 1 - L), nh=gmean(Ta, NHm), sh=gmean(Ta, 1 - NHm),
                jan=gmean(out[:31].mean(0)), jul=gmean(out[181:212].mean(0)))


def resid(x):
    E = diag(run(*geo, params(x), years=YEARS, co2=375.0))
    U = diag(run(*geoU, params(x), years=YEARS, co2=375.0), LU)
    r = [W_PUB*(OBS[k] + U[k] - E[k] - PUB[k]) for k in PUB] + [W_OBS*(E[k] - OBS[k]) for k in OBS]
    return np.array(r + list(PRIOR*(x - X0)/SCALE))


sol = least_squares(resid, X0, bounds=(LO, HI), x_scale=SCALE, diff_step=1e-3, xtol=1e-6, ftol=1e-6, max_nfev=40)
fit = {k: v for k, v in params(sol.x).items() if k in NAMES}
d = diag(run(*geo, params(sol.x), years=15, co2=375.0)); u = diag(run(*geoU, params(sol.x), years=15, co2=375.0), LU)
fit['earth_model'] = {k: round(v, 3) for k, v in d.items()}
fit['earth_observed'] = OBS
fit['eurth_reconstructed'] = {k: round(OBS[k] + u[k] - d[k], 3) for k in PUB}
fit['eurth_published'] = PUB
fit['rms_error_earth'] = float(np.sqrt(np.mean([(d[k] - OBS[k])**2 for k in OBS])))
fit['rms_error_eurth'] = float(np.sqrt(np.mean([(OBS[k] + u[k] - d[k] - PUB[k])**2 for k in PUB])))
fit['at_bounds'] = [n for n, v, lo, hi in zip(NAMES, sol.x, LO, HI) if min(v - lo, hi - v) < 1e-6*(hi - lo)]
fit['note'] = ('ebm_calibrate.py: least squares on the published Eurth means and the Earth\'s 1991-2020 normals, weak prior on ebm.P; '
               'remade on 24 December 2026, the first file having been lost')
json.dump(fit, open('ebm_fit.json', 'w'), indent=1)
print(json.dumps(fit, indent=1))
