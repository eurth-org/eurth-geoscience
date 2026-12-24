"""Tavok's climate is lore and cannot change (AGENTS.md, rule 1).

tavok_lock.npz holds Tavok's temperature and rain normals as published before the review of 22 December 2026. After a
model change, lock() puts them back inside Tavok, blended over a narrow band outside its border so no edge shows.
"""
import numpy as np
from scipy import ndimage as ndi

_D = None


def _data():
    global _D
    if _D is None: _D = np.load('tavok_lock.npz')
    return _D


def _weight(shape_full):
    """Weight 1 inside Tavok, falling to 0 over about 60 km outside it, on the grid of the stored box."""
    D = _data(); m = D['mask4']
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


def lock_file(path, name):
    """Fourth review X11: the climate plates derived on Tavok (fire weather and season, Plate 20; thunderstorms, hail,
    lightning and wind, Plate 9b) are put back inside Tavok to their values of the issue of 24 December 2026, kept in
    tavok_lock_derived.npz (key NAME:ARRAY, on the 1000 x 2000 box); floats are blended over the narrow band, classes
    and counts are replaced inside Tavok. Rewrites the npz in place."""
    import os
    if not os.path.exists('tavok_lock_derived.npz'): return
    R = np.load('tavok_lock_derived.npz'); D = _data(); b = D['box2']
    F = dict(np.load(path)); w = _weight((1000, 2000))
    for k in F:
        rk = name + ':' + k
        if rk not in R.files or F[k].shape[-2:] != (1000, 2000): continue
        ref = R[rk]; sl = (Ellipsis, slice(int(b[0]), int(b[1])), slice(int(b[2]), int(b[3])))
        ww = w[:ref.shape[-2], :ref.shape[-1]]
        cur = F[k][sl]
        if np.issubdtype(F[k].dtype, np.floating):
            new = (cur.astype(np.float32)*(1 - ww) + ref.astype(np.float32)*ww).astype(F[k].dtype)
        else:
            new = np.where(ww >= 0.999, ref, cur).astype(F[k].dtype)
        F[k] = F[k].copy(); F[k][sl] = new
    np.savez_compressed(path, **F)
