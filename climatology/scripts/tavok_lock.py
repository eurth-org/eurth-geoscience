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


def _weight(shape_full, base=''):
    """Weight 1 inside Tavok, falling to 0 over about 60 km outside it, on the grid of the stored box."""
    D = _data(base); m = D['mask4']
    d = ndi.distance_transform_edt(~m)
    w = np.clip(1 - d/6.0, 0, 1)
    if shape_full == (2000, 4000): return w
    return w[::2, ::2]                                                  # 1000 x 2000 grid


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


def lock_file(path, name, keys=None, base=''):
    """Fourth review X11, fifth review Y11: the plates derived from the climate on Tavok are put back inside Tavok to
    their values of a published issue of 24 December 2026, kept in tavok_lock_derived.npz (key NAME:ARRAY, on the box of
    the array's grid: 1000 x 2000 or 2000 x 4000). X11 (fire weather and season, Plate 20; thunderstorms, hail,
    lightning and wind, Plate 9b): the issue of Map-Archive 3ed9902. Y11 (tornadoes, Plate 9a; snow, Plate 8a; land
    cover, lakes and wetlands, river runoff and discharge, hydropower, groundwater): the issue of Map-Archive 3cd4db2.
    Floats are blended over the narrow band, classes and counts are replaced inside Tavok. KEYS limits the arrays (each
    must be in the lock); BASE is the folder of the lock files ('clim/' for the IGS scripts). Rewrites the npz in place.
    A missing lock file stops the build unless IGS_NEW_RECORD=1."""
    import os
    if not os.path.exists(base + 'tavok_lock_derived.npz'):
        if os.environ.get('IGS_NEW_RECORD'): return
        raise SystemExit('tavok_lock: %stavok_lock_derived.npz is missing (Tavok\'s climate is locked, AGENTS.md rule 1)' % base)
    R = np.load(base + 'tavok_lock_derived.npz'); D = _data(base)
    F = dict(np.load(path))
    for k in (keys if keys is not None else list(F)):
        rk = name + ':' + k
        if rk not in R.files:
            if keys is None: continue
            raise SystemExit('tavok_lock: %s has no entry %s' % (base + 'tavok_lock_derived.npz', rk))
        shp = F[k].shape[-2:]
        if shp == (1000, 2000): b = D['box2']
        elif shp == (2000, 4000): b = D['box4']
        else: raise SystemExit('tavok_lock: %s:%s is on a grid the lock does not know, %s' % (path, k, shp))
        ref = R[rk]; sl = (Ellipsis, slice(int(b[0]), int(b[1])), slice(int(b[2]), int(b[3])))
        ww = _weight(shp, base)[:ref.shape[-2], :ref.shape[-1]]
        cur = F[k][sl]
        if cur.shape != ref.shape: raise SystemExit('tavok_lock: %s does not fit %s:%s' % (rk, path, k))
        if np.issubdtype(F[k].dtype, np.floating):
            new = (cur.astype(np.float32)*(1 - ww) + ref.astype(np.float32)*ww).astype(F[k].dtype)
        else:
            new = np.where(ww >= 0.999, ref, cur).astype(F[k].dtype)
        F[k] = F[k].copy(); F[k][sl] = new
    np.savez_compressed(path, **F)
