"""Distances in km on the sphere for equirectangular grids (review of 22 December 2026, section D).

A Euclidean distance in pixels times the pixel size is right north-south and too long east-west by 1/cos(latitude).
geodist() is the great-circle distance to the nearest cell of the mask (26 December 2026; review of 25 December, the steps
of the banded distance): a "370 km" belt is 370 km wide in every direction, across the date line and near the poles.
Beyond max_km it is capped at max_km. geodist_banded() is the older one, in bands of 40 rows with one column width each,
whose values stepped from band to band; it is kept only for the fields round Tavok, which stay as published (rule 1).
"""
import numpy as np
from scipy import ndimage as ndi


def geodist_banded(mask, max_km=1500.0, band=40, indices=False):
    """The older distance (km) from every cell to the nearest True cell of mask (H x W, equirectangular, global).
    With indices=True also returns (iy, ix) of that nearest cell."""
    H, W = mask.shape
    dy = 20015.0/H                                                    # km per row
    dx0 = 40030.0/W                                                   # km per column at the equator
    lat = 90 - (np.arange(H) + 0.5)*180.0/H
    marg_r = int(np.ceil(max_km/dy)) + 1
    out = np.full((H, W), max_km, np.float32)
    if indices:
        oy = np.zeros((H, W), np.int32); ox = np.zeros((H, W), np.int32)
    for r0 in range(0, H, band):
        r1 = min(H, r0 + band)
        cl = max(np.cos(np.radians(np.abs(lat[r0:r1]).mean())), 0.02)  # the band's mean column width
        marg_c = min(W, int(np.ceil(max_km/(dx0*cl))) + 1)
        a0 = max(0, r0 - marg_r); a1 = min(H, r1 + marg_r)
        sub = mask[a0:a1]
        sub = np.concatenate([sub[:, W - marg_c:], sub, sub[:, :marg_c]], axis=1) if marg_c < W else np.concatenate([sub, sub, sub], axis=1)
        pad = marg_c if marg_c < W else W
        if not sub.any(): continue
        res = ndi.distance_transform_edt(~sub, sampling=(dy, dx0*cl), return_indices=indices)
        if indices:
            d, (iy, ix) = res
            out[r0:r1] = np.minimum(d[r0 - a0:r1 - a0, pad:pad + W], max_km)
            oy[r0:r1] = iy[r0 - a0:r1 - a0, pad:pad + W] + a0
            ox[r0:r1] = (ix[r0 - a0:r1 - a0, pad:pad + W] - pad) % W
        else:
            out[r0:r1] = np.minimum(res[r0 - a0:r1 - a0, pad:pad + W], max_km)
    if indices: return out, (oy, ox)
    return out


def geodist(mask, max_km=1500.0, indices=False, where=None):
    """Great-circle distance (km) from every cell (or those of WHERE) to the nearest True cell of mask, capped at max_km.
    With indices=True also returns (iy, ix) of that nearest cell (the cell itself where there is none within max_km).

    The cells are points on the sphere and the nearest is found among the edge cells of the mask, so there are no bands
    (fifth review Y7: the ice edges along 75.6 N lay on a step of the banded distance)."""
    from scipy.spatial import cKDTree
    H, W = mask.shape
    mask = np.asarray(mask, bool)
    out = np.where(mask, 0, max_km).astype(np.float32)
    if indices: oy, ox = np.indices((H, W), dtype=np.int32)
    def done(): return (out, (oy, ox)) if indices else out
    if not mask.any(): return done()
    p = np.pad(mask, ((0, 0), (1, 1)), mode='wrap'); p = np.pad(p, ((1, 1), (0, 0)), mode='edge')
    edge = mask & ~(p[:-2, 1:-1] & p[2:, 1:-1] & p[1:-1, :-2] & p[1:-1, 2:])
    la = np.radians(90 - (np.arange(H) + 0.5)*180.0/H); lo = np.radians((np.arange(W) + 0.5)*360.0/W)
    def xyz(i, j): c = np.cos(la[i]); return np.stack([c*np.cos(lo[j]), c*np.sin(lo[j]), np.sin(la[i])], 1)
    q = ~mask if where is None else (where & ~mask)
    qi, qj = np.nonzero(q)
    if len(qi) == 0 or not edge.any(): return done()
    ei, ej = np.nonzero(edge); tree = cKDTree(xyz(ei, ej))
    lim = 2*np.sin(min(max_km/6371.0, np.pi)/2)*1.0001
    for k in range(0, len(qi), 1000000):                                    # in parts: the 2000 x 4000 grid has 8 million cells
        i, j = qi[k:k + 1000000], qj[k:k + 1000000]
        d, n = tree.query(xyz(i, j), distance_upper_bound=lim, workers=-1)
        out[i, j] = np.minimum(6371.0*2*np.arcsin(np.clip(np.where(np.isfinite(d), d, 2)/2, 0, 1)), max_km)
        if indices:
            f = np.isfinite(d); oy[i[f], j[f]] = ei[n[f]]; ox[i[f], j[f]] = ej[n[f]]
    return done()


geodist_exact = geodist                                                     # the name the sea and ice models used
