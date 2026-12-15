import numpy as np, cv2
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.api import numpy_io
from psd_tools.constants import Tag
W,H=8000,4000
rng=np.random.default_rng(7)
p=PSDImage.open('Eurth_Map_07122026_1_4.psd')
g=[x for x in p.descendants() if x.is_group() and x.name=='topography layers'][0]
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
names=['0-50m','50-500m','500-2000m','2000-4000m']
F={n:full([x for x in g if x.name==n][0]) for n in names}
riv=[x for x in p.descendants() if x.name=='Rivers and Lakes'][0]; RV=full(riv)[...,3]>60
def lev():
    v=np.zeros((H,W),np.uint8)
    for i,n in enumerate(names): v[F[n][...,3]>127]=i+1
    return v
land=F['0-50m'][...,3]>127
# work window
y0,y1,x0,x1=600,800,2680,2860
P0=np.load('plateau.npy')[y0:y1,x0:x1].astype(np.uint8)
def fbm(shape,scales,amps):
    out=np.zeros(shape,np.float32)
    for s,a in zip(scales,amps):
        n=rng.standard_normal((shape[0]//s+3,shape[1]//s+3)).astype(np.float32)
        out+=a*cv2.resize(n,(shape[1]+3*s,shape[0]+3*s),interpolation=cv2.INTER_CUBIC)[:shape[0],:shape[1]]
    return out
# signed distance (px): + inside
d_in=cv2.distanceTransform(P0,cv2.DIST_L2,5); d_out=cv2.distanceTransform(1-P0,cv2.DIST_L2,5)
sd=d_in-d_out
# upscale x4 for smooth irregular edge
S=4; sdU=cv2.resize(sd,None,fx=S,fy=S,interpolation=cv2.INTER_CUBIC)
shp=sdU.shape
noise=fbm(shp,[48,20,8],[3.2,1.6,0.6])          # in map px units
# domain warp: elongated lobes / spurs
wx=fbm(shp,[40],[10*S]); wy=fbm(shp,[40],[10*S])
yy,xx=np.mgrid[0:shp[0],0:shp[1]].astype(np.float32)
sdW=cv2.remap(sdU,xx+wx,yy+wy,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
field=sdW+noise
hi=field>0.5
mid=field>-4.5+fbm(shp,[30,10],[2.0,0.8])       # irregular escarpment ring
def down(m): return cv2.resize(m.astype(np.float32),(x1-x0,y1-y0),interpolation=cv2.INTER_AREA)>0.5
HI,MID=down(hi),down(mid)
# river valleys cut into the plateau
r=RV[y0:y1,x0:x1].astype(np.uint8)
val=cv2.dilate(r,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(5,5)))>0
HI&=~val
# isolated small bits cleanup
def clean(m,minpx):
    n,l,st,_=cv2.connectedComponentsWithStats(m.astype(np.uint8),8)
    keep=np.zeros(n,bool); keep[1:]=st[1:,4]>=minpx; return keep[l]
HI=clean(HI,12)
HI=~clean(~HI,15)
# a few higher knolls? no — plateau: keep flat top, add 2 tiny residual buttes outside edge
LAND=land[y0:y1,x0:x1]
HI&=LAND; MID=(MID|HI)&LAND
va=lev()
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
base=np.load('plateau.npy')[y0:y1,x0:x1]
for n,m in [('50-500m',MID),('500-2000m',HI)]:
    lp=[x for x in g if x.name==n][0]; A=F[n]
    col=A[A[...,3]>200][0,:3]; sub=A[y0:y1,x0:x1]
    sub[m]=np.r_[col,255]; A[y0:y1,x0:x1]=sub
    im=Image.fromarray(A); bb=im.getbbox()
    nl=PixelLayer.frompil(im.crop(bb),p,name=n,top=bb[1],left=bb[0])
    for t in list(lp._record.tagged_blocks.keys()):
        if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
    nl._record.flags=lp._record.flags; nl._record.opacity=lp._record.opacity; nl._record.blend_mode=lp._record.blend_mode
    i=g.index(lp); g.remove(lp); g.insert(i,nl)
PSDImage.pil_mode=_pm
vb=lev()
prev=np.array(Image.open('comp14.png')).astype(float)
R=prev[y0:y1,x0:x1].reshape(-1,3); V=va[y0:y1,x0:x1].ravel(); col={}
for k in (1,2,3):
    px=R[V==k].astype(int); keys,cnt=np.unique(px,axis=0,return_counts=True); col[k]=keys[cnt.argmax()].astype(float)
ch=(va!=vb)&(va>0); ys,xs=np.where(ch); n=0
for y,x in zip(ys,xs):
    c1=col[va[y,x]]; c2=col[vb[y,x]]; o=prev[y,x]
    if np.abs(o-c1).max()<=3: prev[y,x]=c2; n+=1; continue
    a=(o-c1)/(255-c1+1e-6); am=a.mean()
    if np.abs(a-am).max()<0.05 and 0<am<=1: prev[y,x]=(1-am)*c2+am*255; n+=1
print('changed',len(ys),'recoloured',n)
rgb=prev.astype(np.uint8)
p._update_preview=lambda: None
p._record.image_data.set_data(numpy_io.encode_image_data(p,rgb.astype(np.float32)/255.,np.ones(rgb.shape[:2]+(1,),np.float32)),p._record.header)
p.save('Eurth_Map_07122026_1_5.psd')
bef=np.array(Image.open('comp14.png'))
cr=(slice(600,760),slice(2660,2860))
s=Image.new('RGB',(800,1285),'white')
s.paste(Image.fromarray(bef[cr]).resize((800,640),Image.NEAREST),(0,0))
s.paste(Image.fromarray(rgb[cr]).resize((800,640),Image.NEAREST),(0,645))
s.save('Garindina_altopiano_prima_dopo.png')
pal=np.array([[200,235,250],[165,187,140],[184,199,163],[198,211,180],[230,215,180]],np.uint8)
lv=pal[vb[cr]]; lv[RV[cr]]=[70,130,200]
Image.fromarray(lv).resize((800,640),Image.NEAREST).save('plateau_levels.png')
