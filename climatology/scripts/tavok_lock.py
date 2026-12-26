"""Tavok's climate is lore and cannot change (AGENTS.md, rule 1).

tavok_lock.npz holds Tavok's temperature and rain normals as published before the review of 22 December 2026. After a
model change, lock() puts them back inside Tavok, blended over a narrow band outside its border so no edge shows.
"""
import numpy as np
from scipy import ndimage as ndi

_D = {}


def _data(base=''):
    if base not in _D: _D[base] = np.load(base + 'tavok_lock.npz')
    return _D[base]


def _weight(shape_full, base='', every=False):
    """Weight 1 inside Tavok, falling to 0 over about 60 km outside it, on the grid of the stored box.

    EVERY: on the 1000 x 2000 grid, full weight to every cell that touches Tavok (review E31). lock() keeps the older,
    thinner mask, because the published temperature and rain were made with it."""
    D = _data(base); m = D['mask4']
    d = ndi.distance_transform_edt(~m)
    w = np.clip(1 - d/6.0, 0, 1)
    if shape_full == (2000, 4000): return w
    if every:                                                           # greatest of the four 2000 x 4000 cells
        b4, b2 = D['box4'], D['box2']; W4 = np.zeros((2*int(b2[1] - b2[0]) + 2, 2*int(b2[3] - b2[2]) + 2))
        i, j = int(b4[0] - 2*b2[0]), int(b4[2] - 2*b2[2]); W4[i:i+w.shape[0], j:j+w.shape[1]] = w[:W4.shape[0]-i, :W4.shape[1]-j]
        return W4.reshape(W4.shape[0]//2, 2, W4.shape[1]//2, 2).max((1, 3))
    return w[::2, ::2]                                                  # 1000 x 2000 grid


def touches(shape):
    """The cells of a 2000 x 4000 or 1000 x 2000 grid that touch Tavok."""
    D = _data(); b = D['box4'] if tuple(shape) == (2000, 4000) else D['box2']
    w = _weight(tuple(shape), every=True) >= 0.999; T = np.zeros(shape, bool)
    s = T[int(b[0]):int(b[1]), int(b[2]):int(b[3])]; s[:] = w[:s.shape[0], :s.shape[1]]
    return T


def lock(field, key):
    """field: 2000 x 4000 or 1000 x 2000 (or n x those); key: the name in tavok_lock.npz (t_ann, t_mon, p_ann, pm_mon...)."""
    D = _data(); ref = D[key].astype(np.float32)
    shp = field.shape[-2:]
    b = D['box4'] if shp == (2000, 4000) else D['box2']
    w = _weight(shp)[:ref.shape[-2], :ref.shape[-1]]
    sl = (Ellipsis, slice(int(b[0]), int(b[1])), slice(int(b[2]), int(b[3])))
    cur = field[sl].astype(np.float32)
    out = field.copy()
    out[sl] = (cur*(1 - w) + ref*w).astype(field.dtype)
    return out


def lock_array(field, name, key, base='', inside=None, first=False):
    """Tavok's part of a derived field put back to its value of a published issue (fourth review X11, fifth review Y11).

    tavok_lock_derived.npz holds the values, as NAME:KEY on the box of the field's grid (1000 x 2000 or 2000 x 4000):
    fire weather (Plate 20) and severe storms (Plate 9b) of Map-Archive 3ed9902; land cover, lakes and wetlands, runoff,
    discharge and regime, hydropower and groundwater of 3cd4db2. Snow, tornadoes,
    pressure, winds and wind energy: the fields of the rebuild of 25 December 2026, set into the classes that the
    published fills of 24 December show on Tavok. Called on the field in memory, before any statistic is
    taken from it, so that a sheet's tables agree with its map (review D10).
    The Holocene summer anomaly (Plate 11, panel E): the issue of 26 December 2026.
    Floats are blended over the narrow band outside Tavok; integers, classes and masks are replaced inside it only.
    INSIDE: a mask of the grid; only its cells are put back. BASE: the folder of the lock files ('clim/' for IGS scripts).
    The rain (Plates 2a, 2b) at the cells that touch the border: the issue of 25 December 2026 (fifth review Y12).
    FIRST: the field has no published values kept yet; the call says so and changes nothing. Once they are stored, take
    FIRST out. Anything missing otherwise stops the build: no flag turns the lock off (review D12, AGENTS.md rule 1)."""
    import os
    f = base + 'tavok_lock_derived.npz'; rk = name + ':' + key
    if not os.path.exists(f): raise SystemExit("tavok_lock: %s is missing (Tavok's climate is locked, AGENTS.md rule 1)" % f)
    R = np.load(f); D = _data(base)
    if rk not in R.files:
        if first: print('tavok_lock: NOT LOCKED YET, no published values kept for', rk); return field
        raise SystemExit('tavok_lock: %s has no entry %s' % (f, rk))
    if first: raise SystemExit('tavok_lock: %s has values now; take first=True out of its call' % rk)
    shp = field.shape[-2:]
    if shp == (1000, 2000): b = D['box2']
    elif shp == (2000, 4000): b = D['box4']
    else: raise SystemExit('tavok_lock: %s is on a grid the lock does not know, %s' % (rk, shp))
    ref = R[rk]; sl = (Ellipsis, slice(int(b[0]), int(b[1])), slice(int(b[2]), int(b[3])))
    w = _weight(shp, base, every=True)[:ref.shape[-2], :ref.shape[-1]]
    cur = field[sl]
    if cur.shape != ref.shape: raise SystemExit('tavok_lock: %s does not fit its field, %s and %s' % (rk, ref.shape, cur.shape))
    if inside is not None: w = np.where(inside[sl[1:]], w, 0)
    if np.issubdtype(ref.dtype, np.floating):
        new = np.where(w > 0, cur.astype(np.float32)*(1 - w) + ref.astype(np.float32)*w, cur)
    else:
        new = np.where(w >= 0.999, ref, cur)
    out = field.copy(); out[sl] = new.astype(field.dtype)
    return out


def lock_file(path, name, done=()):
    """lock_array on every array of an npz the lock has values for (Plates 9b and 20), but those DONE in memory before."""
    import os
    F = dict(np.load(path)); f = 'tavok_lock_derived.npz'
    if not os.path.exists(f): raise SystemExit("tavok_lock: %s is missing (Tavok's climate is locked, AGENTS.md rule 1)" % f)
    keys = [k.split(':')[1] for k in np.load(f).files if k.startswith(name + ':') and k.split(':')[1] not in done]
    if not keys: raise SystemExit('tavok_lock: no entry for ' + name)
    for k in keys: F[k] = lock_array(F[k], name, k)
    np.savez_compressed(path, **F)
