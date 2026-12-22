import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np, cv2
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.constants import Tag
W,H=8000,4000
p=PSDImage.open('Eurth_Map_07122026_1_3.psd'); o=PSDImage.open(WORK + '/psd2/src.psd')
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
def find(P,n):
    g=[x for x in P.descendants() if x.is_group() and x.name=='topography layers'][0]
    return g,[x for x in g if x.name==n][0]
names=['50-500m','500-2000m','2000-4000m','+4000m','+6000m']
LA={};LB={}
for n in names: LA[n]=full(find(p,n)[1]); LB[n]=full(find(o,n)[1])
def level(D): 
    v=np.zeros((H,W),np.uint8)
    for i,n in enumerate(names): v[D[n][...,3]>127]=i+1
    return v
va,vb=level(LA),level(LB)
diff=(va!=vb)
rect=np.zeros((H,W),bool); rect[384:452,2896:3012]=True
big=np.zeros((H,W),bool); big[360:480,2870:3040]=True
_,lab=cv2.connectedComponents((diff&big).astype(np.uint8),connectivity=8)
ids=np.unique(lab[rect&diff]); ids=ids[ids>0]
M=(np.isin(lab,ids)&big)|(rect&~diff)
print('mask px',M.sum(),'changed px',(diff&M).sum())
np.save('ch_mask.npy',M)
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
for n in names:
    gp,lp=find(p,n); A=LA[n]; B=LB[n]
    if not ((A[M][...,3]>127)!=(B[M][...,3]>127)).any(): print(n,'unchanged'); continue
    A[M]=B[M]
    im=Image.fromarray(A); bb=im.getbbox()
    nl=PixelLayer.frompil(im.crop(bb),p,name=n,top=bb[1],left=bb[0])
    for t in list(lp._record.tagged_blocks.keys()):
        if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
    nl._record.flags=lp._record.flags; nl._record.opacity=lp._record.opacity; nl._record.blend_mode=lp._record.blend_mode
    i=gp.index(lp); gp.remove(lp); gp.insert(i,nl); print(n,'restored')
PSDImage.pil_mode=_pm
va2=level({n:(LA[n]) for n in names})
pal=np.array([[200,235,250],[150,175,110],[185,200,150],[220,215,180],[240,230,210],[255,255,255]])
l050=full(find(p,'0-50m')[1])[...,3]>127
def show(v,fn):
    img=pal[v].copy(); img[(v==0)&l050]=[120,150,90]; img[~l050]=[200,235,250]
    img=img[350:500,2800:3040].astype(np.uint8); img[M[350:500,2800:3040]&(np.arange(240)[None,:]%2==0)&False]=0
    Image.fromarray(img).resize((960,600),Image.NEAREST).save(fn)
show(va,'lv_before.png'); show(va2,'lv_after.png'); show(vb,'lv_orig.png')
p._update_preview=lambda: None
p.save('stage3.psd')
