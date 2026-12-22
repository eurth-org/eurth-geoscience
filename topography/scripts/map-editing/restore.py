import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np, copy
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.constants import Tag
W,H=8000,4000
M=np.load('mask.npy')
p=PSDImage.open('src.psd'); o=PSDImage.open(WORK + '/psd2/src.psd')
def full(l):
    im=l.topil().convert('RGBA'); f=np.zeros((H,W,4),np.uint8); a=np.asarray(im)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
def grp(P,a,b=None):
    g=[x for x in P if x.name==a][0]
    return [x for x in g if x.name==b][0] if b else g
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
jobs=[(('lands','topography layers'),n) for n in ['50-500m','500-2000m','2000-4000m','+4000m','+6000m']]+[(('lines',None),'Rivers and Lakes')]
for (ga,gb),n in jobs:
    gp=grp(p,ga,gb); go=grp(o,ga,gb)
    lp=[x for x in gp if x.name==n][0]; lo=[x for x in go if x.name==n][0]
    A=full(lp); B=full(lo); ch=(A[M]!=B[M]).any(-1).sum()
    A[M]=B[M]
    im=Image.fromarray(A); bb=im.getbbox()
    nl=PixelLayer.frompil(im.crop(bb),p,name=n,top=bb[1],left=bb[0])
    for t in list(lp._record.tagged_blocks.keys()):
        if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
    nl._record.flags=lp._record.flags; nl._record.opacity=lp._record.opacity; nl._record.blend_mode=lp._record.blend_mode
    i=gp.index(lp); gp.remove(lp); gp.insert(i,nl)
    print(n,'pixels restored',ch)
PSDImage.pil_mode=_pm
import os
rgb=np.load('preview.npy') if os.path.exists('preview.npy') else None
if rgb is not None:
    from psd_tools.api import numpy_io
    p._update_preview=lambda: None
    p._record.image_data.set_data(numpy_io.encode_image_data(p,rgb.astype(np.float32)/255.,np.ones(rgb.shape[:2]+(1,),np.float32)),p._record.header)
else:
    p._update_preview=lambda: None
p.save('out.psd')
