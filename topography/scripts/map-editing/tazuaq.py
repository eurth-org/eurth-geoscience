import numpy as np, cv2, json
from PIL import Image
from skimage.graph import route_through_array
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.api import numpy_io
from psd_tools.constants import Tag
W,H=8000,4000
rng=np.random.default_rng(11)
SRC='Eurth_Map_07122026_1_5.psd'
p=PSDImage.open(SRC)
g=[x for x in p.descendants() if x.is_group() and x.name=='topography layers'][0]
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
names=['0-50m','50-500m','500-2000m','2000-4000m']
F={n:full([x for x in g if x.name==n][0]) for n in names}
rivL=[x for x in p.descendants() if x.name=='Rivers and Lakes'][0]; RV=full(rivL)
def lev():
    v=np.zeros((H,W),np.uint8)
    for i,n in enumerate(names): v[F[n][...,3]>127]=i+1
    return v
va=lev(); land=va>0
y0,y1,x0,x1=1440,1680,1880,2160
sh=(y1-y0,x1-x0)
def fbm(shape,scales,amps):
    out=np.zeros(shape,np.float32)
    for s,a in zip(scales,amps):
        n=rng.standard_normal((shape[0]//s+3,shape[1]//s+3)).astype(np.float32)
        out+=a*cv2.resize(n,(shape[1]+3*s,shape[0]+3*s),interpolation=cv2.INTER_CUBIC)[:shape[0],:shape[1]]
    return out
yy,xx=np.mgrid[y0:y1,x0:x1].astype(np.float32)
def ell(e,grow=1.0):
    t=np.radians(e['ang']); dx=xx-e['cx']; dy=yy-e['cy']
    u=(dx*np.cos(t)+dy*np.sin(t))/(e['a']*grow); w=(-dx*np.sin(t)+dy*np.cos(t))/(e['b']*grow)
    return 1-np.sqrt(u*u+w*w)          # >0 inside
E=json.load(open('tz_ellipses.json'))
E=sorted(E,key=lambda e:e['cx'])      # C2(1929), C1(1963), C3(1990), C4(2061)
C2,C1,C3,C4=E
# ---------- new river (routed first so terrain respects it) ----------
lv=va[y0:y1,x0:x1].astype(int)
cost=1+np.choose(np.clip(lv,0,6),[60,1,5,40,200,400,400]).astype(float)
cost+=np.clip(fbm(sh,[14,6],[2.2,1.2]),-2.5,None)+2.6        # meander roughness
cost[RV[y0:y1,x0:x1,3]>60]+=40
wps=[(2110,1612),(2080,1578),(2052,1560),(2036,1525),(2020,1480)]
path=[]
for a,b in zip(wps[:-1],wps[1:]):
    pp,_=route_through_array(cost,(a[1]-y0,a[0]-x0),(b[1]-y0,b[0]-x0),fully_connected=True,geometric=True)
    path+=pp if not path else pp[1:]
P=np.array(path,float)
k=11; pad=np.r_[np.repeat(P[:1],k,0),P,np.repeat(P[-1:],k,0)]
ker=np.ones(k)/k
Ps=np.stack([np.convolve(pad[:,0],ker,'same'),np.convolve(pad[:,1],ker,'same')],1)[k:-k]
Ps[0]=P[0]; Ps[-1]=P[-1]
# add gentle meander perpendicular
d=np.gradient(Ps,axis=0); n=np.stack([-d[:,1],d[:,0]],1); n/=np.linalg.norm(n,axis=1,keepdims=True)+1e-9
t=np.arange(len(Ps)); amp=1.3*np.sin(t/6.0)*np.sin(t/23.0+1); amp[:4]=0; amp[-4:]=0
Ps=Ps+n*amp[:,None]
R=np.zeros(sh,np.uint8)
pts=np.round(Ps[:,::-1]).astype(np.int32)
cv2.polylines(R,[pts.reshape(-1,1,2)],False,1,1,cv2.LINE_8)
R=R.astype(bool)
from skimage.morphology import skeletonize
R=skeletonize(R)
Rbuf=cv2.dilate(R.astype(np.uint8),cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(7,7)))>0
oldR=cv2.dilate((RV[y0:y1,x0:x1,3]>60).astype(np.uint8),cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(7,7)))>0
keepout=Rbuf|oldR
L=land[y0:y1,x0:x1]
def shape(e,grow,thr,noise_amp=0.22,warp=4):
    f=ell(e,grow)
    wx=fbm(sh,[12],[warp]); wy=fbm(sh,[12],[warp])
    f=cv2.remap(f.astype(np.float32),(xx-x0+wx).astype(np.float32),(yy-y0+wy).astype(np.float32),cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
    return (f+fbm(sh,[10,4],[noise_amp,noise_amp*0.4]))>thr
MID=np.zeros(sh,bool); HI=np.zeros(sh,bool)
# C1 coastal cape: hills (50-500) + small knoll
MID|=shape(C1,1.15,0.0); HI|=shape(C1,0.45,0.15,0.1,2)
# C2 small: hills with a knoll
MID|=shape(C2,1.2,0.0); HI|=shape(C2,0.5,0.15,0.1,2)
# C3 volcanic plateau: broad 500-2000 top, escarpment ring
MID|=shape(C3,1.25,0.0,0.25,5); HI|=shape(C3,0.95,0.05,0.25,5)
# C4 eastern uplands: rolling 50-500 with 500-2000 lobes joining the eastern highland
MID|=shape(C4,1.15,0.0,0.25,5); HI|=shape(C4,0.8,0.1,0.35,6)
HI&=L&~keepout; MID=(MID|HI)&L&~(keepout&~HI)
MID&=~keepout
def clean(m,minpx):
    n,l,st,_=cv2.connectedComponentsWithStats(m.astype(np.uint8),8)
    k=np.zeros(n,bool); k[1:]=st[1:,4]>=minpx; return k[l]
HI=clean(HI,10); HI=~clean(~HI,12)&L; MID=clean(MID|HI,15)
# volcano cone on C3 plateau (small 2000-4000 summit)
cx,cy=int(C3['cx'])-x0,int(C3['cy'])-y0
VOL=np.zeros(sh,bool); cv2.circle(VOL.view(np.uint8),(cx,cy),2,1,-1); VOL=VOL.astype(bool)&HI
np.save('tz_masks.npy',np.stack([MID,HI,VOL,R]))
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
def put(n,m,colsrc=None):
    lp=[x for x in p.descendants() if x.name==n][0]; parent=lp.parent
    A=F[n] if n in F else RV
    col=(A[A[...,3]>200][0,:3]) if colsrc is None else colsrc
    sub=A[y0:y1,x0:x1]; sub[m]=np.r_[col,255]; A[y0:y1,x0:x1]=sub
    im=Image.fromarray(A); bb=im.getbbox()
    nl=PixelLayer.frompil(im.crop(bb),p,name=n,top=bb[1],left=bb[0])
    for t in list(lp._record.tagged_blocks.keys()):
        if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
    nl._record.flags=lp._record.flags; nl._record.opacity=lp._record.opacity; nl._record.blend_mode=lp._record.blend_mode
    i=parent.index(lp); parent.remove(lp); parent.insert(i,nl)
cur=va[y0:y1,x0:x1]
put('50-500m',MID&(cur<=2)|(MID&(cur>2)))
put('500-2000m',HI)
put('2000-4000m',VOL)
put('Rivers and Lakes',R)
PSDImage.pil_mode=_pm
vb=lev()
# preview patch
prev=np.array(Image.open('comp15.png')).astype(float)
Rg=prev[y0:y1,x0:x1].reshape(-1,3); V=va[y0:y1,x0:x1].ravel(); col={}
for k in (1,2,3,4):
    px=Rg[V==k].astype(int); keys,cnt=np.unique(px,axis=0,return_counts=True); col[k]=keys[cnt.argmax()].astype(float)
print(col)
ch=(va!=vb)&(va>0); ys,xs=np.where(ch); n=0
for y,x in zip(ys,xs):
    c1=col[va[y,x]]; c2=col[vb[y,x]]; o=prev[y,x]
    if np.abs(o-c1).max()<=3: prev[y,x]=c2; n+=1; continue
    a=(o-c1)/(255-c1+1e-6); am=a.mean()
    if np.abs(a-am).max()<0.05 and 0<am<=1: prev[y,x]=(1-am)*c2+am*255; n+=1
print('relief px',len(ys),'recoloured',n)
rc=RV[RV[...,3]>200][0,:3]
prev[y0:y1,x0:x1][R]=rc   # river drawn plain (effects come in Photoshop)
rgb=prev.astype(np.uint8)
p._update_preview=lambda: None
p._record.image_data.set_data(numpy_io.encode_image_data(p,rgb.astype(np.float32)/255.,np.ones(rgb.shape[:2]+(1,),np.float32)),p._record.header)
p.save('Eurth_Map_07122026_1_6.psd')
print('river len',len(path))
