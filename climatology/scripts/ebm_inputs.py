"""Geography inputs of the energy-balance model on the 90x180 grid: Earth (calibration) and Eurth."""
import numpy as np, sys
from ebm import NY, NX, LAT, LON

def earth():
    from global_land_mask import globe
    sub = 8
    la = 90 - (np.arange(NY*sub) + 0.5)*180/(NY*sub); lo = (np.arange(NX*sub) + 0.5)*360/(NX*sub) - 180
    LO, LA = np.meshgrid(lo, la)
    m = globe.is_land(LA, LO).astype(float)
    land = m.reshape(NY, sub, NX, sub).mean(axis=(1, 3))
    LAg, LOg = np.meshgrid(LON, LAT)[::-1]
    ice = np.zeros((NY, NX)); ice[LAT < -62] = land[LAT < -62]           # Antarctica
    gr = (LAg > 60) & (LOg > -60) & (LOg < -20); ice[gr] = land[gr]       # Greenland
    elev = 0.62*land                                                     # mean ice-free land elevation (km)
    elev[LAT < -62] = 2.3*land[LAT < -62]; elev[gr] = 2.0*land[gr]
    tib = (LAg > 28) & (LAg < 38) & (LOg > 78) & (LOg < 100); elev[tib] = 4.5*land[tib]
    andes = (LOg > -75) & (LOg < -66) & (LAg > -35) & (LAg < 5); elev[andes] = np.maximum(elev[andes], 2.5*land[andes])
    des = np.zeros((NY, NX))
    for la0, la1, lo0, lo1 in [(15, 32, -15, 50), (18, 33, 50, 75), (-30, -20, 115, 140), (25, 40, 75, 110), (-30, -18, -72, -68), (25, 35, -115, -105), (-28, -18, 15, 25)]:
        b = (LAg > la0) & (LAg < la1) & (LOg > lo0) & (LOg < lo1); des[b] = land[b]
    return land, ice, elev, des

def eurth(d='.', cls='cls3.npy', h6=True):
    """d: folder with lv_new.npy (elevation bands), cls3.npy (Koppen classes) and classes.py.
    cls, h6: another Koppen grid, and the ice under the old legend box left out (h6=False), for ebm_calibrate.py."""
    lv = np.load(f'{d}/lv_new.npy'); cl = np.load(f'{d}/{cls}')
    import cv2
    blk = lambda a: cv2.resize(a.astype(np.float32), (NX, NY), interpolation=cv2.INTER_AREA)
    landm = lv >= 1
    land = blk(landm.astype(np.float32))
    MID = np.array([0, 0.025, 0.275, 1.25, 3.0, 5.0, 6.5], np.float32)  # km, band mid-points
    elev = blk(MID[np.clip(lv, 0, 6)])/np.maximum(land, 1e-6)*land
    sys.path.insert(0, d)
    from classes import C as KC
    idx = {k[0]: i for i, k in enumerate(KC)}
    # review H6: the land of the southern ice sheet that has no class (under the old legend box) is ice too
    _lat = (90 - (np.arange(cl.shape[0]) + 0.5)*180/cl.shape[0])[:, None]
    ice = blk(((cl == idx['EF']) | (h6 & landm & (cl < 0) & (_lat < -60))).astype(np.float32))
    des = blk(np.isin(cl, [idx['BWh'], idx['BWk']]).astype(np.float32))
    return land, ice, elev, des
