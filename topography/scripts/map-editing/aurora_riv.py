import numpy as np, cv2, json
from PIL import Image
from skimage.graph import route_through_array
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.api import numpy_io
from psd_tools.constants import Tag
W,H=8000,4000
p=PSDImage.open('Eurth_Map_07122026_1_6.psd')
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
lp=[x for x in p.descendants() if x.name=='Rivers and Lakes'][0]; RV=full(lp)
land=full([x for x in p.descendants() if x.name=='0-50m'][0])[...,3]>127
y0,y1,x0,x1=1355,1400,1880,1925
sub=RV[y0:y1,x0:x1,3]>60
n,l=cv2.connectedComponents(sub.astype(np.uint8),connectivity=8)
oldm=np.zeros(sub.shape,bool)
for x,y in [(1903,1368),(1904,1368),(1905,1368),(1906,1368),(1907,1368),(1908,1368),(1897,1369),(1898,1369),(1899,1369),(1900,1369),(1901,1369),(1902,1369)]: oldm[y-y0,x-x0]=True
ys,xs=np.where(oldm); print('old extent',xs.min()+x0,xs.max()+x0,ys.min()+y0,ys.max()+y0)
# mouth = old river pixel closest to sea
L=land[y0:y1,x0:x1]
seaD=cv2.distanceTransform(L.astype(np.uint8),cv2.DIST_L2,3)
my,mx=1369-y0,1909-x0; print('mouth',mx+x0,my+y0,seaD[my,mx])
D=np.zeros((y1-y0,x1-x0),np.uint8)
for x,y in json.load(open('drawn_pts.json')): D[y-y0,x-x0]=1
dist=cv2.distanceTransform((1-D).astype(np.uint8),cv2.DIST_L2,3)
cost=1+8*dist+np.where(L,0,200)
src=(1388-y0,1893-x0)
path,_=route_through_array(cost,src,(my,mx),fully_connected=True,geometric=True)
R=np.zeros_like(oldm)
for r,c in path: R[r,c]=True
col=RV[RV[...,3]>200][0]
s=RV[y0:y1,x0:x1]; s[oldm]=0; s[R]=col; RV[y0:y1,x0:x1]=s
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
im=Image.fromarray(RV); bb=im.getbbox()
nl=PixelLayer.frompil(im.crop(bb),p,name=lp.name,top=bb[1],left=bb[0])
for t in list(lp._record.tagged_blocks.keys()):
    if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
nl._record.flags=lp._record.flags; nl._record.opacity=lp._record.opacity; nl._record.blend_mode=lp._record.blend_mode
par=lp.parent; i=par.index(lp); par.remove(lp); par.insert(i,nl)
PSDImage.pil_mode=_pm
# preview: restore pixels of old river from neighbours, draw new
prev=np.array(p.topil().convert('RGB'))
pv=prev[y0:y1,x0:x1].copy()
mask=cv2.dilate(oldm.astype(np.uint8),np.ones((3,3),np.uint8))
mask&=L.astype(np.uint8)
pv=cv2.inpaint(pv,mask,3,cv2.INPAINT_TELEA)
pv[R]=prev[1550,1963]
prev[y0:y1,x0:x1]=pv
p._update_preview=lambda: None
p._record.image_data.set_data(numpy_io.encode_image_data(p,prev.astype(np.float32)/255.,np.ones(prev.shape[:2]+(1,),np.float32)),p._record.header)
p.save('Eurth_Map_07122026_1_7.psd')
print('river px',R.sum(), 'preview river colour',prev[1550,1963])
v=np.full((y1-y0,x1-x0,3),(200,230,250),np.uint8); v[L]=(170,190,140); v[RV[y0:y1,x0:x1,3]>60]=(20,60,220)
Image.fromarray(v).resize(((x1-x0)*12,(y1-y0)*12),Image.NEAREST).save('aur_new_riv.png')
