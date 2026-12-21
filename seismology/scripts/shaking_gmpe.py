# Ground-motion models of SIM 2026-17a (Expected shaking).
# One functional form for every source type, fitted to reference medians on firm rock
# (Vs30 = 760 m/s, the B/C site boundary of the building codes):
#   ln Y[g] = c0 + c1 (M-6) + c2 (M-6)^2 + (c3 + c4 (M-6)) ln sqrt(R^2 + 6^2) + c5 R
# R is the rupture distance in km. The reference medians are those of the shallow-crust
# models of the IGS NGA programme (Bozzorgnia and others, 2014); subduction interface and
# in-slab sources follow the BC Hydro form (Abrahamson and others, 2016) as offsets.
import numpy as np
IMS = ('pga', 'sa02', 'sa10')
# (M, R, median g) for the three intensity measures, shallow crust
ANCHOR = {
 'pga':  [(5,10,.09),(5,50,.015),(6,10,.18),(6,50,.04),(6,100,.018),(7,10,.30),(7,30,.14),(7,100,.04),(7,200,.015),(8,10,.40),(8,100,.06),(8,300,.012)],
 'sa02': [(5,10,.18),(5,50,.03),(6,10,.40),(6,50,.08),(6,100,.035),(7,10,.65),(7,30,.30),(7,100,.08),(7,200,.025),(8,10,.85),(8,100,.13),(8,300,.02)],
 'sa10': [(5,10,.02),(5,50,.004),(6,10,.08),(6,50,.02),(6,100,.009),(7,10,.22),(7,30,.11),(7,100,.04),(7,200,.018),(8,10,.35),(8,100,.08),(8,300,.025)]}
def _design(M, R):
    m, R = np.broadcast_arrays(np.asarray(M, float) - 6, np.asarray(R, float)); lr = np.log(np.sqrt(R**2 + 36))
    return np.stack([np.ones_like(m), m, m*m, lr, m*lr, R], -1)
COEF = {}
for im, a in ANCHOR.items():
    a = np.array(a); COEF[im] = np.linalg.lstsq(_design(a[:, 0], a[:, 1]), np.log(a[:, 2]), rcond=None)[0]
SIGMA = {'crustal': {'pga': .65, 'sa02': .68, 'sa10': .70}, 'sub': {'pga': .74, 'sa02': .76, 'sa10': .76}}
# offsets for subduction sources: (ln shift, factor on the anelastic term)
OFFS = {'crustal': {im: (0.0, 1.0) for im in IMS},
        'interface': {'pga': (0.10, .5), 'sa02': (0.10, .5), 'sa10': (0.15, .5)},
        'slab': {'pga': (0.35, 1.3), 'sa02': (0.35, 1.3), 'sa10': (0.10, 1.3)}}
def median_ln(im, kind, M, R):
    c = COEF[im].copy(); sh, an = OFFS[kind][im]; c[5] *= an
    M = np.minimum(M, 8.6)              # magnitude saturation of the form
    return _design(M, R) @ c + sh
def sigma(im, kind): return SIGMA['crustal' if kind == 'crustal' else 'sub'][im]
if __name__ == '__main__':
    for im, a in ANCHOR.items():
        err = [np.exp(median_ln(im, 'crustal', m, r)) / g for m, r, g in a]
        print(im, np.round(COEF[im], 4), 'fit ratio', np.round(min(err), 2), np.round(max(err), 2))
    for M, R in ((9, 30), (9, 100), (9, 300), (8, 60)):
        print('interface', M, R, [round(float(np.exp(median_ln(im, 'interface', M, R))), 3) for im in IMS])
