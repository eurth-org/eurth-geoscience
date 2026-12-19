"""The Koppen map of Eurth on a coarser grid: each cell takes the class that covers most of it (mode of the 8000 x 4000
map), so a cell is not decided by the one pixel that nearest-neighbour sampling would read."""
import numpy as np

_cache = {}


def kmap(W, H, path='cls3.npy'):
    if (W, H, path) in _cache: return _cache[(W, H, path)].copy()
    F = np.load(path).astype(np.int16); FH, FW = F.shape
    fy, fx = FH//H, FW//W
    B = F[:H*fy, :W*fx].reshape(H, fy, W, fx).transpose(0, 2, 1, 3).reshape(H, W, fy*fx)
    n = int(F.max()) + 1
    cnt = np.stack([(B == c).sum(-1) for c in range(n)])                        # classes
    best = cnt.argmax(0).astype(np.int16); bc = cnt.max(0)
    sea = (B < 0).sum(-1)
    out = np.where(bc >= sea, best, -1).astype(np.int16)                         # more water than any class: none
    _cache[(W, H, path)] = out
    return out.copy()
