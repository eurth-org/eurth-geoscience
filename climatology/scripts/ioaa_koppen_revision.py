"""Revision of the Koppen map of Eurth (cls2.npy, 14 December 2026 -> cls3.npy) for the IOAA atlas.

1. Specks: patches of a class smaller than 64 pixels (about 1,600 km2) inside another class are given the class that
   surrounds them (most of their border). Patches surrounded by sea (small islands) are kept.
2. Conflicts: where the Plate 5a check finds that the map asks for more than relief and latitude allow (connected areas of
   at least 16 cells of the 20 km grid), the area takes the class of the IOAA normals. A patch of the old class lying
   mostly (>= 30 %) in the area changes as a whole and keeps its own outline; otherwise the part inside a smoothed
   (Gaussian, ~20 km) outline of the area changes. Between new classes the boundary is a smoothed majority vote.
   Smaller conflicts are left to the model (Plate 1 corrects them without limit). The models read the map on their
   grids by the class covering most of each cell (ioaa_kmap.py).
Tavok's classes are not changed (lore).
usage: python3 ioaa_koppen_revision.py despeckle | revise
"""
import sys, json, numpy as np, cv2
from scipy import ndimage as ndi

MIN_SPECK = 64; MIN_AREA = 16


def tavok_mask(shape):
    N = np.load('../nations.npy'); names = json.load(open('../nations_oil.json'))['names']
    return cv2.resize((N == names.index('Tavok') + 1).astype(np.uint8), (shape[1], shape[0]), interpolation=cv2.INTER_NEAREST) > 0


def despeckle(F, keep):
    F = F.copy()
    for it in range(3):
        n = 0
        for c in np.unique(F[F >= 0]):
            lab, k = ndi.label(F == c, structure=np.ones((3, 3)))
            if k == 0: continue
            sz = np.bincount(lab.ravel())
            small = np.nonzero(sz < MIN_SPECK)[0]; small = small[small > 0]
            if len(small) == 0: continue
            objs = ndi.find_objects(lab)
            for j in small:
                s = objs[j - 1]
                ys = slice(max(0, s[0].start - 2), s[0].stop + 2); xs = slice(max(0, s[1].start - 2), s[1].stop + 2)
                m = lab[ys, xs] == j
                if keep[ys, xs][m].any(): continue
                ring = cv2.dilate(m.astype(np.uint8), np.ones((3, 3), np.uint8)).astype(bool) & ~m
                nb = F[ys, xs][ring]
                land = nb[nb >= 0]
                if len(land) < 0.5*len(nb) or len(land) == 0: continue          # mostly sea around: an island, kept
                vals, cnt = np.unique(land[land != c], return_counts=True)
                if len(vals) == 0: continue
                F[ys, xs][m] = vals[np.argmax(cnt)]; n += 1
        print('despeckle pass %d: %d patches' % (it + 1, n))
        if n == 0: break
    return F


def revise(F, keep):
    d = np.load('ioaa_koppen.npz'); K = d['map'].astype(int); M = d['model'].astype(int)
    h, w = K.shape; H, W = F.shape; f = H//h
    keep_c = cv2.resize(keep.astype(np.uint8), (w, h), interpolation=cv2.INTER_AREA) > 0
    mis = (K >= 0) & (M >= 0) & (K != M) & ~keep_c
    lab, k = ndi.label(mis, structure=np.ones((3, 3)))
    sz = np.bincount(lab.ravel()); big = (sz >= MIN_AREA); big[0] = False
    R = big[lab]
    print('conflict areas: %d of %d (cells %d of %d)' % (big.sum(), k, R.sum(), mis.sum()))
    if R.sum() == 0: return F, 0
    # conflict area on the fine grid, with a smooth (Gaussian, ~50 km) outline
    up = lambda A: cv2.resize(A, (W, H), interpolation=cv2.INTER_NEAREST)
    Rf = cv2.GaussianBlur(up(R.astype(np.float32)), (0, 0), 4) > 0.35
    _, (iy, ix) = ndi.distance_transform_edt(~R, return_indices=True)
    Kof = up(K[iy, ix].astype(np.int16)); Mf = up(M[iy, ix].astype(np.int16))
    # a patch of the old class mostly inside the conflict area changes as a whole (it keeps its own outline);
    # otherwise only its part inside the smooth area changes
    chg = np.zeros((H, W), bool)
    for c in np.unique(K[R]):
        cand = (F == c) & ~keep
        labc, kc = ndi.label(cand, structure=np.ones((3, 3)))
        if kc == 0: continue
        tot = np.bincount(labc.ravel(), minlength=kc + 1)
        ins = np.bincount(labc.ravel(), weights=(Rf & (Kof == c)).ravel().astype(float), minlength=kc + 1)
        frac = ins/np.maximum(tot, 1); frac[0] = 0
        whole = frac >= 0.3
        chg |= whole[labc] | (cand & Rf & (Kof == c) & (frac[labc] > 0))
    chg |= Rf & (F < 0) & (Kof >= 0) & ~keep                                 # land without a class
    # the new classes: the classes of the normals, by a smoothed majority vote (no grid steps between them)
    cls = np.unique(Mf[chg])
    if len(cls) == 0: return F, 0
    if len(cls) > 1:
        vote = np.stack([cv2.GaussianBlur((Mf == c).astype(np.float32), (0, 0), 6) for c in cls])
        NEW = cls[np.argmax(vote, 0)].astype(np.int16)
    else:
        NEW = np.full((H, W), cls[0], np.int16)
    F = F.copy(); F[chg] = NEW[chg]
    F = despeckle(F, keep | chg)                                             # no new specks along the outlines
    return F, int(chg.sum())


if __name__ == '__main__':
    keep = tavok_mask(np.load('cls2.npy').shape)
    if sys.argv[1] == 'despeckle':
        F = despeckle(np.load('cls2.npy'), keep); np.save('cls3.npy', F)
    else:
        F, n = revise(np.load('cls3.npy'), keep); np.save('cls3.npy', F); print('pixels changed', n)
