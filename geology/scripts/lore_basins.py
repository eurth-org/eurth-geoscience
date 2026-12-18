# Lore basins: sedimentary basins added so that the reported oil reserves of some nations are geologically justified.
# Needs H, W, LAND, ICE in the calling script; defines LORE_CORE, LORE_RING (bool) and LORE_DEPTH (km, basin floor).
import json as _json, numpy as _np, cv2 as _cv2
from PIL import Image as _Image
from scipy import ndimage as _ndi
_LB=_json.load(open('lore_basins.json'))['basins']
_N=_cv2.resize(_np.array(_Image.open('nations_2026.png')).astype(_np.int16),(W,H),interpolation=_cv2.INTER_NEAREST)
_yy,_xx=_np.mgrid[0:H,0:W]
LORE_CORE=_np.zeros((H,W),bool); LORE_RING=_np.zeros((H,W),bool); LORE_DEPTH=_np.zeros((H,W),_np.float32)
for _b in _LB:
    if 'polygon' in _b:
        _pm=_np.zeros((H,W),_np.uint8); _cv2.fillPoly(_pm,[_np.round(_np.array(_b['polygon'])).astype(_np.int32).reshape(-1,1,2)],1)
        _nat=(_pm>0)&(LAND|ICE)
    else: _nat=(_N==_b['nation_index'])&(LAND|ICE)
    _zone=_nat|((~(LAND|ICE))&(_ndi.distance_transform_edt(~_nat)<30))          # the nation and its waters (300 km)
    _lat=90-(_b['y']+0.5)/H*180; _ry=_b['r_km']/10.0; _rx=_ry/max(_np.cos(_np.radians(_lat)),0.25)
    _ang=_np.radians(_b['x']*7%180)                                                    # each basin gets its own orientation
    _dx=(_xx-_b['x']); _dy=(_yy-_b['y'])
    _u=(_dx*_np.cos(_ang)+_dy*_np.sin(_ang))/(_rx*1.25); _v=(-_dx*_np.sin(_ang)+_dy*_np.cos(_ang))/(_ry*0.8)
    _r=_np.sqrt(_u**2+_v**2)*(1+0.28*n2+0.14*n3)                                       # irregular outline (noise from geo_model)
    _m=(_r<1)&_zone
    LORE_CORE|=_m&(_r<0.6); LORE_RING|=_m&(_r>=0.6)
    LORE_DEPTH=_np.maximum(LORE_DEPTH,_np.where(_m,_b['depth_km']*_np.clip(1-_r**2,0,1)**0.6,0).astype(_np.float32))
LORE_DEPTH=_ndi.gaussian_filter(LORE_DEPTH,4.0)
