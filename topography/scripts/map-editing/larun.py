import numpy as np, copy
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.constants import Tag
from psd_tools.psd.engine_data import String as EString, Integer as EInt
W,H=8000,4000
PX,PY=2104,1351                     # Mt Larun summit (8k px) = 29.2N 85.3W
p=PSDImage.open('out.psd')
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
def full(l):
    im=l.topil().convert('RGBA'); f=np.zeros((H,W,4),np.uint8); a=np.asarray(im)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
def replace(gp,old,arr):
    im=Image.fromarray(arr); bb=im.getbbox()
    nl=PixelLayer.frompil(im.crop(bb),p,name=old.name,top=bb[1],left=bb[0])
    for t in list(old._record.tagged_blocks.keys()):
        if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID): nl._record.tagged_blocks[t]=old._record.tagged_blocks[t]
    nl._record.flags=old._record.flags; nl._record.opacity=old._record.opacity
    i=gp.index(old); gp.remove(old); gp.insert(i,nl)
# ---- volcanic cone in the topography (Paektu-like, ~2700 m): 500-2000 m flank, 2000-4000 m summit ----
topo=[g for g in [g for g in p if g.name=='lands'][0] if g.name=='topography layers'][0]
yy,xx=np.mgrid[0:H,0:W]; d=np.hypot(xx-PX,(yy-PY)*1.0)
for n,r in [('50-500m',11.5),('500-2000m',7.0),('2000-4000m',3.2)]:
    l=[x for x in topo if x.name==n][0]; A=full(l)
    a=np.clip(r-d+0.5,0,1)*255
    land=full([x for x in topo if x.name=='0-50m'][0])[...,3]>127
    a=np.where(land,a,0)
    ref=A[A[...,3]>250][:,:3]; col=np.median(ref,0).astype(np.uint8)
    m=a>A[...,3]
    A[m,:3]=col; A[m,3]=a[m].astype(np.uint8)
    replace(topo,l,A)
# ---- label "Mt Larun ▲" as a real type layer (copied from 'Storvitinden Mnt. ▲') ----
tpl=[x for x in p.descendants() if x.kind=='type' and x.name.startswith('Storvitinden')][0]
T=np.array(tpl.topil().convert('RGBA')); tx0,ty0=tpl.offset
tri=T[:,149:161].copy()
f='/usr/share/fonts/truetype/google-fonts/ofl/gelasio/Gelasio-Italic[wght].ttf'
ft=ImageFont.truetype(f,18); ft.set_variation_by_axes([400])
def rend(s):
    im=Image.new('L',(400,40)); ImageDraw.Draw(im).text((20,5),s,font=ft,fill=255); return np.array(im)
ref=rend('Storvitinden Mnt.'); r1=np.where(ref.max(0)>30)[0]; q1=np.where(ref.max(1)>30)[0]
# offset that maps the Gelasio render onto the template raster
tc=np.where(T[:, :145,3].max(0)>30)[0]; tr=np.where(T[:, :145,3].max(1)>30)[0]
dx=tc[0]-r1[0]; dy=tr[-1]-q1[-1]
gap=149-(np.where(T[:, :147,3].max(0)>30)[0][-1])     # space between text and triangle
txt=rend('Mt Larun'); c2=np.where(txt.max(0)>30)[0]
tw=c2[-1]-c2[0]+1
Wl=tw+gap+12+2; Hl=T.shape[0]
lab=np.zeros((Hl,Wl,4),np.uint8); col=np.array([97,115,91],np.uint8)
sub=txt[:, c2[0]:c2[-1]+1]; ys=5+dy                    # same baseline as template
for yy_ in range(Hl):
    sy=yy_-dy
    if 0<=sy<txt.shape[0]: lab[yy_,:tw,3]=sub[sy]; lab[yy_,:tw,:3]=col
lab[:,tw+gap-1:tw+gap+11]=np.maximum(lab[:,tw+gap-1:tw+gap+11],tri)
# triangle centre on the summit
tri_cx=tw+gap-1+6; tri_cy=int(np.mean(np.where(tri[...,3].max(1)>30)[0]))
left=PX-tri_cx; top=PY-tri_cy
mtn=tpl.parent
nl=PixelLayer.frompil(Image.fromarray(lab),p,name='Mt Larun',top=top,left=left)
for t in list(tpl._record.tagged_blocks.keys()):
    if t not in (Tag.LAYER_ID,): nl._record.tagged_blocks[t]=copy.deepcopy(tpl._record.tagged_blocks[t])
from psd_tools.psd.tagged_blocks import TaggedBlock
nl._record.tagged_blocks.set_data(Tag.UNICODE_LAYER_NAME,'Mt Larun ▲')
nl._record.name=tpl._record.name.replace('Storvitinden Mnt.','Mt Larun')
ty=nl._record.tagged_blocks[Tag.TYPE_TOOL_OBJECT_SETTING].data
e=ty.text_data[b'EngineData'].value['EngineDict']
e['Editor']['Text']=EString('Mt Larun ▲\r')
e['StyleRun']['RunLengthArray'][0]=EInt(9); e['StyleRun']['RunLengthArray'][1]=EInt(2)
e['ParagraphRun']['RunLengthArray'][0]=EInt(11)
ty.text_data[b'Txt ']=ty.text_data[b'Txt '].__class__('Mt Larun ▲\x00')
# right-justified anchor: same relation as the template (anchor = right end of triangle + 2.5)
otx,oty=tpl.transform[4],tpl.transform[5]
ax_=left+(otx-tx0)-(T.shape[1]-Wl); ay_=top+(oty-ty0)
ty.transform=(1.0,0.0,0.0,1.0,float(ax_),float(ay_))
k=Wl/T.shape[1]
for key in (b'bounds',b'boundingBox'):
    d_=ty.text_data[key]; d_[b'Left']=d_[b'Left'].__class__(float(d_[b'Left'])*k)
mtn.insert(mtn.index(tpl)+1,nl)
PSDImage.pil_mode=_pm
p._update_preview=lambda: None
import os
if os.path.exists('preview2.npy'):
    from psd_tools.api import numpy_io
    rgb=np.load('preview2.npy')
    p._record.image_data.set_data(numpy_io.encode_image_data(p,rgb.astype(np.float32)/255.,np.ones(rgb.shape[:2]+(1,),np.float32)),p._record.header)
p.save('out2.psd')
print('label at',left,top,Wl,Hl,'anchor',ax_,ay_)
