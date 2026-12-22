import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np, cv2
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.constants import Tag
W,H=8000,4000
p=PSDImage.open('src.psd'); o=PSDImage.open(WORK + '/psd2/src.psd')
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
def find(P,gname,n):
    g=[x for x in P.descendants() if x.is_group() and x.name==gname][0]
    return g,[x for x in g if x.name==n][0]
# island mask from current 0-50m
_,l050=find(p,'topography layers','0-50m'); land=full(l050)[...,3]>127
_,lab=cv2.connectedComponents(land.astype(np.uint8),connectivity=8)
M=lab==lab[1146,3970]
ys,xs=np.where(M); print('island bbox',xs.min(),xs.max(),ys.min(),ys.max(),M.sum())
M=cv2.dilate(M.astype(np.uint8),np.ones((5,5),np.uint8))>0
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
for gname,n in [('topography layers',x) for x in ['50-500m','500-2000m','2000-4000m','+4000m','+6000m']]+[('lines','Rivers and Lakes')]:
    try: gp,lp=find(p,gname,n); go,lo=find(o,gname,n)
    except IndexError: print('missing',n); continue
    A=full(lp); B=full(lo); ch=(A[M]!=B[M]).any(-1).sum()
    if ch==0: print(n,'unchanged'); continue
    A[M]=B[M]
    im=Image.fromarray(A); bb=im.getbbox()
    nl=PixelLayer.frompil(im.crop(bb),p,name=n,top=bb[1],left=bb[0])
    for t in list(lp._record.tagged_blocks.keys()):
        if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
    nl._record.flags=lp._record.flags; nl._record.opacity=lp._record.opacity; nl._record.blend_mode=lp._record.blend_mode
    i=gp.index(lp); gp.remove(lp); gp.insert(i,nl)
    print(n,'pixels restored',ch)
PSDImage.pil_mode=_pm
np.save('isl_mask.npy',M)
p._update_preview=lambda: None
p.save('stage2.psd')
o_c=np.array(o.composite(apply_icc=False).convert('RGB'))
Image.fromarray(o_c).crop((3850,1080,4080,1220)).resize((920,560),Image.NEAREST).save('orig_island.png')
np.save('o_comp_crop.npy',o_c[1000:1300,3780:4130])
