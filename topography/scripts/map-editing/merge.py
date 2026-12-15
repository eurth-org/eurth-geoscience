import numpy as np, gc
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.api import numpy_io
from psd_tools.constants import Tag
W,H=8000,4000
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
A=PSDImage.open('Eurth_Map_07122026_1_3.psd')   # my base
B=PSDImage.open('Eurth_Map_07122026_1_7.psd')   # my latest
U=PSDImage.open('merge/user.psd')               # user's edits
la=[(l.name,l.kind) for l in A.descendants()]; lu=[(l.name,l.kind) for l in U.descendants()]
print('same structure as my 1_3:',la==lu, len(la),len(lu))
def get(P,n,parent=None): return [x for x in P.descendants() if x.name==n and (parent is None or x.parent.name==parent)]
names=[('topography layers',n) for n in ['0-50m','50-500m','500-2000m','2000-4000m','+4000m','+6000m']]+[(None,'Rivers and Lakes')]
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
changed_any=np.zeros((H,W),bool)
for par,n in names:
    la_,lb_,lu_=get(A,n,par),get(B,n,par),get(U,n,par)
    if not la_ or not lu_: print('skip',n); continue
    a=full(la_[0]); b=full(lb_[0]); m=(a!=b).any(-1)
    if not m.any(): print(n,'no change'); continue
    u=full(lu_[0]); conflict=(u!=a).any(-1)&m
    print(n,'my changes',m.sum(),'user changed same px',conflict.sum(), 'user changes overall',(u!=a).any(-1).sum())
    u[m]=b[m]; changed_any|=m
    lp=lu_[0]; im=Image.fromarray(u); bb=im.getbbox()
    nl=PixelLayer.frompil(im.crop(bb),U,name=lp.name,top=bb[1],left=bb[0])
    for t in list(lp._record.tagged_blocks.keys()):
        if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
    nl._record.flags=lp._record.flags; nl._record.opacity=lp._record.opacity; nl._record.blend_mode=lp._record.blend_mode
    pp=lp.parent; i=pp.index(lp); pp.remove(lp); pp.insert(i,nl)
    del a,b,u; gc.collect()
PSDImage.pil_mode=_pm
np.save('merge/changed.npy',changed_any)
# preview: user's preview, with my changed areas (dilated) taken from my latest preview
import cv2
pu=np.array(U.topil().convert('RGB')); pb=np.array(B.topil().convert('RGB'))
mm=cv2.dilate(changed_any.astype(np.uint8),np.ones((5,5),np.uint8))>0
pu[mm]=pb[mm]
U._update_preview=lambda: None
U._record.image_data.set_data(numpy_io.encode_image_data(U,pu.astype(np.float32)/255.,np.ones(pu.shape[:2]+(1,),np.float32)),U._record.header)
U.save('Eurth_Map_07122026_1_8.psd')
print('done')
