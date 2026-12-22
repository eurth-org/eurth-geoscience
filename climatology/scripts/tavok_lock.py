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
