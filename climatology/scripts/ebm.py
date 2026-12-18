"""Seasonal two-dimensional energy-balance model (EBM) for Eurth and, for calibration, the Earth.

    C dT/dt = Q(lat,day) (1 - albedo) - (A + B T) + D * Laplacian(T)

Grid 2 deg x 2 deg, time step 1 day, implicit in diffusion and outgoing radiation.
The same physics runs on the real Earth geography (calibration) and on Eurth's.
Insolation: San = Sun, obliquity 23.44 deg, eccentricity 0.0167, perihelion 3 January.
"""
import numpy as np, json
import scipy.sparse as sp, scipy.sparse.linalg as spl

NY, NX = 90, 180
LAT = 90 - (np.arange(NY) + 0.5) * 180 / NY
LON = (np.arange(NX) + 0.5) * 360 / NX - 180
PHI = np.radians(LAT)
S0, OBL, ECC, LPERI = 1361.0, 23.44, 0.0167, 102.9     # LPERI: longitude of perihelion (deg)
SEC_DAY, NDAY = 86400.0, 365
GAMMA = 6.5                                             # K per km lapse rate

def insolation(day):
    """Daily-mean top-of-atmosphere insolation (W/m2) for each latitude; day 0 = 1 January."""
    # true longitude of Eurth (vernal equinox ~ day 79)
    M = 2*np.pi*(day - 2.0)/365.2425                     # mean anomaly, perihelion ~ 3 Jan
    E = M + ECC*np.sin(M)*(1+ECC*np.cos(M))
    nu = 2*np.arctan2(np.sqrt(1+ECC)*np.sin(E/2), np.sqrt(1-ECC)*np.cos(E/2))
    lam = nu + np.radians(LPERI) - np.pi                 # ecliptic longitude measured from vernal equinox
    dec = np.arcsin(np.sin(np.radians(OBL))*np.sin(lam))
    rfac = ((1+ECC*np.cos(nu))/(1-ECC**2))**2
    h0 = np.arccos(np.clip(-np.tan(PHI)*np.tan(dec), -1, 1))
    return S0/np.pi*rfac*(h0*np.sin(PHI)*np.sin(dec) + np.cos(PHI)*np.cos(dec)*np.sin(h0))

def laplacian():
    """Laplacian on the unit sphere (periodic in longitude), sparse NY*NX."""
    dphi = np.radians(180/NY); dlam = np.radians(360/NX)
    idx = lambda j, i: j*NX + (i % NX)
    rows, cols, vals = [], [], []
    for j in range(NY):
        c = np.cos(PHI[j])
        cn = np.cos(PHI[j] + dphi/2) if j > 0 else 0.0
        cs = np.cos(PHI[j] - dphi/2) if j < NY-1 else 0.0
        for i in range(NX):
            k = idx(j, i); diag = 0.0
            for di in (-1, 1):
                w = 1/(c*c*dlam*dlam); rows.append(k); cols.append(idx(j, i+di)); vals.append(w); diag -= w
            if j > 0:
                w = cn/(c*dphi*dphi); rows.append(k); cols.append(idx(j-1, i)); vals.append(w); diag -= w
            if j < NY-1:
                w = cs/(c*dphi*dphi); rows.append(k); cols.append(idx(j+1, i)); vals.append(w); diag -= w
            rows.append(k); cols.append(k); vals.append(diag)
    return sp.csr_matrix((vals, (rows, cols)), shape=(NY*NX, NY*NX))

P = dict(A=210.0, B=2.0, D=0.55, C_ocean=2.1e8, C_land=1.6e7, a0=0.285, a2=0.18, a_land=0.03,
         a_desert=0.05, a_snow=0.55, a_icesheet=0.68, T_snow=-8.0, co2=360.0)

def run(land, ice, elev, desert, P, years=25, co2=None, hemi=0.0):
    """land, ice, desert: fractions 0-1 on the 90x180 grid; elev in km. Returns daily surface T (NDAY, NY, NX)."""
    co2 = P['co2'] if co2 is None else co2
    F = 5.35*np.log(co2/360.0)                           # radiative forcing relative to the calibration CO2
    C = (land*P['C_land'] + (1-land)*P['C_ocean']).ravel()
    dt = SEC_DAY
    L = laplacian()
    M = sp.diags(C/dt + P['B']) - P['D']*L
    solve = spl.factorized(M.tocsc())
    x = np.sin(PHI)[:, None]*np.ones((1, NX))
    a_base = P['a0'] + P['a2']*(3*x**2 - 1)/2 + P['a_land']*land + P['a_desert']*desert
    T = np.full(NY*NX, 10.0); out = np.zeros((NDAY, NY, NX))
    for y in range(years):
        for d in range(NDAY):
            Q = insolation(d)[:, None]*np.ones((1, NX))
            Ts = T.reshape(NY, NX) - GAMMA*elev
            snow = np.clip((P['T_snow'] - Ts)/6.0, 0, 1)*np.maximum(land, (Ts < -2).astype(float))
            alb = np.where(ice > 0.5, P['a_icesheet'], a_base*(1 - snow) + P['a_snow']*snow)
            alb = np.clip(alb, 0.05, 0.8)
            src = (Q*(1 - alb) + hemi*np.sign(LAT)[:, None]).ravel() - P['A'] + F
            T = solve(C/dt*T + src)
            if y == years - 1:
                out[d] = T.reshape(NY, NX) - GAMMA*elev
    return out

W = np.cos(PHI)[:, None]*np.ones((1, NX))
def gmean(a, m=None):
    w = W if m is None else W*m
    return float((a*w).sum()/w.sum())
