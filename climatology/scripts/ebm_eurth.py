"""Eurth planetary temperatures from Eurth's own geography.

Method: the energy-balance model (ebm.py, calibrated on the real Earth: ebm_fit.json) runs on Earth's and
Eurth's geography with identical physics. Eurth value = observed Earth value + (model Eurth - model Earth).
Same-model differences cancel most of the model's systematic error.
Outputs ebm_results.json and ebm_zonal.npz in the working folder. The results carry a checksum of what they were made
from (the fit, the Koppen map, the elevation bands) and are made again only when it changes, or with EBM_REFIT=1.
"""
import numpy as np, json, sys
sys.path.insert(0, '.')
from ebm import run, gmean, P, LAT, NX
from ebm_inputs import earth, eurth

fit = json.load(open('ebm_fit.json'))
import os, zlib                                               # review D18: skip only when nothing the results rest on has changed
MADE_FROM = '%08x' % zlib.crc32(json.dumps([fit[k] for k in ('A', 'a2', 'D', 'C_land', 'a_snow')]).encode(),
                                zlib.crc32(np.load('cls3.npy').tobytes(), zlib.crc32(np.load('lv_new.npy').tobytes())))
if os.path.exists('ebm_results.json') and not os.environ.get('EBM_REFIT'):
    if json.load(open('ebm_results.json')).get('made_from') == MADE_FROM: raise SystemExit(0)
Q = dict(P, A=fit['A'], a2=fit['a2'], D=fit['D'], C_land=fit['C_land'], a_snow=fit['a_snow'])
# Observed Earth, 1991-2020 normals (C): global, land, ocean (surface air), NH, SH, January, July
OBS = dict(glob=14.38, land=9.4, ocean=16.4, nh=15.0, sh=13.8, jan=12.4, jul=16.2)
CO2 = dict(pre=280.0, norm=375.0, now=429.0)   # 1850-1900, 1991-2020 mean, 2026

NHm = (LAT[:, None] > 0)*np.ones((1, NX))
def diag(out, L):
    Ta = out.mean(0)
    return dict(glob=gmean(Ta), land=gmean(Ta, L), ocean=gmean(Ta, 1-L), nh=gmean(Ta, NHm), sh=gmean(Ta, 1-NHm),
                jan=gmean(out[:31].mean(0)), jul=gmean(out[181:212].mean(0))), Ta

res, zon = {}, {}
for name, geo in (('earth', earth()), ('eurth', eurth('.'))):
    for k, c in CO2.items():
        out = run(*geo, Q, years=15, co2=c)
        d, Ta = diag(out, geo[0])
        res[f'{name}_{k}'] = d; zon[f'{name}_{k}'] = Ta.mean(1)
        print(name, k, {a: round(b, 2) for a, b in d.items()}, flush=True)

E, U = res['earth_norm'], res['eurth_norm']
eurth_norm = {k: OBS[k] + U[k] - E[k] for k in OBS}
sens = (res['eurth_now']['glob'] - res['eurth_pre']['glob'])/(res['earth_now']['glob'] - res['earth_pre']['glob'])
res['eurth_1991_2020'] = eurth_norm; res['made_from'] = MADE_FROM
res['sensitivity_ratio'] = sens
# Earth observed: 1850-1900 is 0.88 C below 1991-2020, 2025 is 0.59 C above (Copernicus/C3S)
res['eurth_preindustrial'] = eurth_norm['glob'] - 0.88*sens
res['eurth_2025'] = eurth_norm['glob'] + 0.59*sens
json.dump(res, open('ebm_results.json', 'w'), indent=1)
np.savez('ebm_zonal.npz', lat=LAT, **zon)
print(json.dumps({k: res[k] for k in ('eurth_1991_2020', 'sensitivity_ratio', 'eurth_preindustrial', 'eurth_2025')}, indent=1))
