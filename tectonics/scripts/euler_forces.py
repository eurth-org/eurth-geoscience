"""Plate motions from the forces on the plates (review of 22 December 2026, M1, M7).

Until now each plate's Euler pole was fitted so that the whole plate moved due north, south, east or west, by the colour
family of the source map (euler.py, DIRV_EN): 7 of the 13 poles lay within 17 degrees of a geographic pole and the
hotspot tracks ran at azimuths of 89-91 and 268-269 degrees. Here the boundaries are kept as they are (their types, the
volcanoes and earthquakes along them, cls_e.pkl), and each plate's rotation comes from the torque of the forces that
those boundaries put on it, in the manner of Forsyth and Uyeda (1975):
  - slab pull on the plate that goes down at a subduction zone, toward the trench (weight 16);
  - ridge push away from a spreading ridge (2.5), weak at a rift between continents (0.5);
  - collision resistance on both plates at a continental collision, away from it (3);
the plate turning about the axis of that torque against a uniform basal drag (omega = M^-1 T, with M the plate's
moment of the drag). The speed of each plate stays the one of the force model of euler.py (calibrated on the Earth:
Pacific about 8, Eurasia about 1.5 cm a year). Rifts inside continents open slowly on the Earth (under 1 to about 6 mm a
year, Afar 15-20): the two plates of a continental rift are coupled (least squares on the poles) so that such rifts
open at a few millimetres a year.

Writes euler.pkl (V, forces, continental fraction, area, OM: the new poles), cls_e.pkl (the same boundaries with their
new normal and tangential rates), ridges.json (spreading ridges and rifts by plate pair) and updates the hotspot
tracks, speeds and azimuths of volc.json (the volcanoes themselves are not touched). Prints the poles and checks.
"""
import numpy as np, pickle, json
F = np.load('F.npy'); H, W = F.shape
out, J, NAMES, FAM, VEL = pickle.load(open('cls_e.pkl', 'rb'))
V0, FRC, CF, AREA, OM0 = pickle.load(open('euler.pkl', 'rb'))
# the speeds of the force model of euler.py (Earth-calibrated), kept apart so that a rerun starts from them, not from
# the speeds of the coupled solution written into euler.pkl
V0 = {int(k): v for k, v in json.load(open('euler_force_speeds.json')).items()}
R_KM = 6371.0; KM = 40030/W
K = sorted(NAMES); ix = {k: i for i, k in enumerate(K)}


def lonlat(x, y): return np.radians(np.asarray(x)/W*360 - 180), np.radians(90 - np.asarray(y)/H*180)
def xyz(lam, phi): return np.stack([np.cos(phi)*np.cos(lam), np.cos(phi)*np.sin(lam), np.sin(phi)], -1)
def enu(lam, phi):
    e = np.stack([-np.sin(lam), np.cos(lam), 0*lam], -1)
    n = np.stack([-np.sin(phi)*np.cos(lam), -np.sin(phi)*np.sin(lam), np.cos(phi)], -1)
    return e, n
def vel_at(om, x, y):
    lam, phi = lonlat(x, y); r = xyz(lam, phi); e, n = enu(lam, phi)
    v = np.cross(om, r)*R_KM/10                                            # cm/yr
    return (v*e).sum(-1), (v*n).sum(-1)


# boundary samples: position, true tangent and normal (E, S components; the normal points toward plate b), length
B = []
for s in out:
    p = s['p']; tm = s['t']; nm = s['n']
    coslat = np.cos(np.radians(90 - p[:, 1]/H*180)).clip(0.05)
    tt = np.stack([tm[:, 0]*coslat, tm[:, 1]], 1); seglen = np.linalg.norm(tt, axis=1)*3*KM
    tt /= np.linalg.norm(tt, axis=1, keepdims=True) + 1e-9
    sg = np.sign(np.sum(nm*np.stack([-tm[:, 1], tm[:, 0]], 1))) or 1
    nt = np.stack([-tt[:, 1], tt[:, 0]], 1)*sg
    lam, phi = lonlat(p[:, 0], p[:, 1]); r = xyz(lam, phi); e, n = enu(lam, phi)
    n3 = nt[:, :1]*e - nt[:, 1:]*n                                          # the normal as a 3-D vector (S -> -north)
    B.append(dict(s=s, r=r, e=e, n=n, nt=nt, tt=tt, n3=n3, len=seglen))

# torque on each plate
T = {k: np.zeros(3) for k in K}
for b in B:
    s = b['s']; a, c = s['a'], s['b']
    for i, cl in enumerate(s['cls']):
        L = b['len'][i]; r = b['r'][i]; n3 = b['n3'][i]; ca, cb = s['ca'][i], s['cb'][i]
        if cl == 'C':
            if ca > 0.42 and cb > 0.42:                                      # collision: resists both
                T[a] += 3*L*np.cross(r, -n3); T[c] += 3*L*np.cross(r, n3)
            else:                                                            # slab pull on the plate going down
                if cb >= ca: T[a] += 16*L*np.cross(r, n3)                    # a goes down: pulled toward b
                else: T[c] += 16*L*np.cross(r, -n3)
        elif cl == 'D':
            w = 0.5 if (ca > 0.42 and cb > 0.42) else 2.5                    # ridge push (weak at continental rifts)
            T[a] += w*L*np.cross(r, -n3); T[c] += w*L*np.cross(r, n3)

# drag moment of each plate and its rotation
yy, xx = np.mgrid[4:H:8, 4:W:8]; PL = F[yy, xx]
SAMP = {}
for k in K:
    m = PL == k; lam, phi = lonlat(xx[m] + 0.5, yy[m] + 0.5)
    SAMP[k] = (xyz(lam, phi), np.cos(phi))
OM1 = {}
for k in K:
    r, w = SAMP[k]
    M = (w[:, None, None]*(np.eye(3)[None] - r[:, :, None]*r[:, None, :])).sum(0)
    om = np.linalg.solve(M, T[k]) if np.linalg.norm(T[k]) > 0 else OM0[k]
    OM1[k] = om


def mean_speed(om, k):
    r, w = SAMP[k]; v = np.linalg.norm(np.cross(om, r), axis=1)*R_KM/10
    return float((v*w).sum()/w.sum())


for k in K:                                                                  # the Earth-calibrated speed of euler.py
    OM1[k] = OM1[k]*V0[k]/max(mean_speed(OM1[k], k), 1e-9)

# coupling across continental rifts: least squares on all poles at once
LAM = float(__import__('os').environ.get('EULER_RIFT_LAMBDA', 10.0))
rows, rhs = [], []
for k in K:                                                                  # stay near the force solution
    s_ = np.sqrt(AREA[k]/1e6)/np.linalg.norm(OM1[k])
    for d in range(3):
        row = np.zeros(3*len(K)); row[3*ix[k] + d] = s_; rows.append(row); rhs.append(s_*OM1[k][d])
for b in B:
    s = b['s']; a, c = s['a'], s['b']
    for i in range(0, len(s['cls']), 4):
        if s['cls'][i] == 'D' and s['ca'][i] > 0.42 and s['cb'][i] > 0.42:
            r = b['r'][i]; n3 = b['n3'][i]; wgt = np.sqrt(LAM*b['len'][i]*4/1000)*R_KM/10
            g = np.cross(r, n3)                                              # n3 . (om x r) = om . (r x n3)
            row = np.zeros(3*len(K)); row[3*ix[c]:3*ix[c] + 3] = wgt*g; row[3*ix[a]:3*ix[a] + 3] = -wgt*g
            rows.append(row); rhs.append(wgt*0.3/(R_KM/10))                   # aim: 3 mm a year of opening
sol = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)[0]
OM = {k: sol[3*ix[k]:3*ix[k] + 3] for k in K}
V = {k: mean_speed(OM[k], k) for k in K}

# new boundary rates
o2 = []; checks = {'D': [0, 0], 'C': [0, 0]}; rift = []; ridge = {}
for b in B:
    s = dict(b['s']); a, c = s['a'], s['b']; x, y = s['p'][:, 0], s['p'][:, 1]
    ea, na = vel_at(OM[a], x, y); eb, nb = vel_at(OM[c], x, y)
    rv = np.stack([eb - ea, -(nb - na)], 1)
    vn = (b['nt']*rv).sum(1); vt = (b['tt']*rv).sum(1)
    for i, cl in enumerate(s['cls']):
        if cl == 'D': checks['D'][0] += 1; checks['D'][1] += vn[i] > 0
        if cl == 'C': checks['C'][0] += 1; checks['C'][1] += vn[i] < 0
        if cl == 'D' and s['ca'][i] > 0.42 and s['cb'][i] > 0.42: rift.append(vn[i])
        if cl == 'D':
            key = tuple(sorted((NAMES[a], NAMES[c]))); d_ = ridge.setdefault(key, [0.0, 0.0])
            d_[0] += b['len'][i]; d_[1] += b['len'][i]*abs(vn[i])
    s['vn'], s['vt'] = vn, vt; o2.append(s)
pickle.dump((o2, J, NAMES, FAM, VEL), open('cls_e.pkl', 'wb'))
pickle.dump((V, FRC, CF, AREA, OM), open('euler.pkl', 'wb'))
RL = sorted([dict(name=f"{a} / {b}", L=float(L), rate=float(s_/L)) for (a, b), (L, s_) in ridge.items() if L > 0], key=lambda z: -z['L'])
json.dump(RL, open('ridges.json', 'w'), indent=1)

print('rift coupling lambda', LAM)
print('continental rifts: median opening %.2f mm/yr (p10 %.2f, p90 %.2f), %d samples' % (10*np.median(rift), 10*np.percentile(rift, 10), 10*np.percentile(rift, 90), len(rift)))
print('boundaries whose motion agrees with their type: divergent %.0f %%, convergent %.0f %%' % (100*checks['D'][1]/max(checks['D'][0], 1), 100*checks['C'][1]/max(checks['C'][0], 1)))
for k in sorted(K, key=lambda k: -V[k]):
    om = OM[k]; w = np.linalg.norm(om); lat = np.degrees(np.arcsin(om[2]/w)); lon = np.degrees(np.arctan2(om[1], om[0]))
    om0 = OM0[k]; w0 = np.linalg.norm(om0)
    print(f"{NAMES[k]:12s} pole {lat:6.1f} {lon:7.1f} (was {np.degrees(np.arcsin(om0[2]/w0)):6.1f} {np.degrees(np.arctan2(om0[1], om0[0])):7.1f})  "
          f"omega {np.degrees(w):.3f} deg/Myr  mean speed {V[k]:.2f} (was {V0[k]:.2f}) cm/yr")

# hotspot tracks of volc.json (the same rules as volc_data.py)
D = json.load(open('volc.json'))
def rot(v, ax, ang):
    k_ = ax/np.linalg.norm(ax); return v*np.cos(ang) + np.cross(k_, v)*np.sin(ang) + k_*np.dot(k_, v)*(1 - np.cos(ang))
def ll(v): v = v/np.linalg.norm(v); return np.degrees(np.arctan2(v[1], v[0])), np.degrees(np.arcsin(v[2]))
def topx(lon, lat): return (lon + 180)/360*W, (90 - lat)/180*H
inv = {v_: k_ for k_, v_ in NAMES.items()}
for h in D['HOT']:
    k = inv[h['plate']]; om = OM[k]; w = np.linalg.norm(om)
    r0 = xyz(*lonlat(h['x'], h['y'])); old = h['track']
    tmax = old[-1][0] if h.get('lip') else (10.5 if h['code'] == 'HS8' else (25.5 if h['code'] == 'HS9' else 60.5))
    track = []
    for age in np.arange(0, tmax + 0.25, 0.5):
        lo, la = ll(rot(r0, om, w*age)); px, py = topx(lo, la)
        if F[int(np.clip(py, 0, H - 1)), int(px) % W] != k and (age > 1 or not h.get('lip')): break
        track.append((float(age), float(px), float(py)))
    ve, vn_ = vel_at(om, h['x'], h['y'])
    h['track'] = track; h['speed'] = float(np.hypot(ve, vn_)); h['azim'] = float((np.degrees(np.arctan2(ve, vn_)) + 360) % 360)
    print(f"{h['code']} {h['plate']:12s} speed {h['speed']:.1f} cm/yr azimuth {h['azim']:.0f}  track {len(track)} points")
json.dump(D, open('volc.json', 'w'))
