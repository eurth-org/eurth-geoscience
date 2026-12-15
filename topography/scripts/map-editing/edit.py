import numpy as np, cv2
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.constants import Tag
W,H=8000,4000
hp=np.load('hi_patch.npy')               # region y1000:1300, x3780:4130
up=cv2.resize(hp,None,fx=4,fy=4,interpolation=cv2.INTER_LINEAR)
up=cv2.GaussianBlur(up,(0,0),5)
sm=cv2.resize((up>0.45).astype(np.float32),(hp.shape[1],hp.shape[0]),interpolation=cv2.INTER_AREA)>0.5
p=PSDImage.open('src.psd')
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
topo=[g for g in p.descendants() if g.name=='topography layers'][0]
L={l.name:l for l in topo}
mid=full(L['50-500m'])
R=(slice(1000,1300),slice(3780,4130))
inside=mid[R][...,3]>127
inside_e=cv2.erode(inside.astype(np.uint8),np.ones((5,5),np.uint8))>0
sm&=inside_e
print('pixels added',sm.sum(),'outside-trimmed',(sm.sum()))
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
old=L['500-2000m']; A=full(old)
col=A[A[...,3]>200][0,:3]; print('band colour',col)
sub=A[R]; sub[sm]=np.r_[col,255]; A[R]=sub
im=Image.fromarray(A); bb=im.getbbox()
nl=PixelLayer.frompil(im.crop(bb),p,name=old.name,top=bb[1],left=bb[0])
for t in list(old._record.tagged_blocks.keys()):
    if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=old._record.tagged_blocks[t]
nl._record.flags=old._record.flags; nl._record.opacity=old._record.opacity; nl._record.blend_mode=old._record.blend_mode
i=topo.index(old); topo.remove(old); topo.insert(i,nl)
PSDImage.pil_mode=_pm
np.save('sm.npy',sm)
p._update_preview=lambda: None
p.save('stage.psd')
