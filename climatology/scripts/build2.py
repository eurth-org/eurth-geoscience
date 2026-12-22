import numpy as np, copy
from PIL import Image, ImageDraw, ImageFont
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.api import numpy_io
from classes import C,IDX
W,H=8000,4000
cls=np.load('cls3.npy'); leg=np.load('legmask.npy')
p=PSDImage.open('src.psd')
old=[l for l in list(p) if l.name not in ('Colophon','Eurth Map 14022026')]
L1=[l for l in p if l.name=='Livello 1'][0]
base=np.array(L1.topil().convert('RGB'))
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
def mk(arr,name):
    im=Image.fromarray(arr); bb=im.getbbox()
    if bb is None: bb=(0,0,1,1); im=Image.new('RGBA',(1,1))
    return PixelLayer.frompil(im.crop(bb),p,name=name,top=bb[1],left=bb[0])
# ---------- legend: frame from the old flattened layer, class list redrawn ----------
cols={'Hot Climates':['Af','Am','Aw/As','BWh','BSh','Cfa','Cwa','Cwb','Cwc'],
      'Temperate Climates':['Dfa','Dfb','Dsa','Dsb','Dwa','Dwb','Csa','Csb','Csc','BWk','BSk','Cfb'],
      'Cold Climates':['Dfc','Dfd','Dsc','Dsd','Dwc','Dwd','Cfc','ET','EF']}
inter=[(878,1167),(1211,1501),(1545,1834)]
frame=np.zeros((H,W,4),np.uint8); frame[leg,:3]=base[leg]; frame[leg,3]=255
for x0,x1 in inter: frame[3640:3996,x0+1:x1,:3]=255
keyl=np.zeros((H,W,4),np.uint8)
img=Image.new('RGBA',(W,H),(0,0,0,0)); d=ImageDraw.Draw(img)
fr='/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf'
fh=ImageFont.truetype(fr,18)
NAMES={c[0]:c[1] for c in C}
for (title,codes),(x0,x1) in zip(cols.items(),inter):
    d.text((x0+12,3651),title,font=fh,fill=(0,0,0,255))
    tw=d.textlength(title,font=fh); d.line([(x0+12,3671),(x0+12+tw,3671)],fill=(0,0,0,255),width=1)
    size=14
    while True:
        ft=ImageFont.truetype(fr,size)
        if max(d.textlength(f'{c} - {NAMES[c]}',font=ft) for c in codes)<=(x1-x0)-12-36-6 or size<=11: break
        size-=0.5
    for i,c in enumerate(codes):
        y=3678+i*19.3
        d.rectangle([x0+12,y,x0+12+28,y+16],fill=C[IDX[c]][2]+(255,))
        d.text((x0+12+32,y+0.5),f'{c} - {NAMES[c]}',font=ft,fill=(0,0,0,255))
keyl=np.array(img)
# ---------- climate layers ----------
groups={'A':'A - Tropical','B':'B - Arid','C':'C - Temperate','D':'D - Continental','E':'E - Polar'}
new_layers={}
for i,(code,name,col,g) in enumerate(C):
    m=cls==i
    a=np.zeros((H,W,4),np.uint8); a[m,:3]=col; a[m,3]=255
    new_layers.setdefault(g,[]).append(mk(a,f'{code.replace("/","-")} - {name}'))
bg=np.zeros((H,W,4),np.uint8); bg[...,:3]=28; bg[...,3]=255
bgl=mk(bg,'Ocean & lakes (background)')
frl=mk(frame,'Legend frame'); kl=mk(keyl,'Legend - climate classes')
PSDImage.pil_mode=_pm
# ---------- reorganise ----------
created=[bgl,frl,kl]+[l for g in new_layers.values() for l in g]
for l in created+old:
    if l in list(p): p.remove(l)
so=[l for l in p if l.name=='Eurth Map 14022026'][0]
colo=[l for l in p if l.name=='Colophon'][0]
# order bottom -> top
p.insert(p.index(so)+1,bgl)
pos=p.index(bgl)+1
for g in ['E','D','C','B','A']:
    for l in new_layers[g]: p.insert(pos,l)
    grp=p.create_group(new_layers[g],name=groups[g],open_folder=False)
    pos=p.index(grp)+1
p.insert(pos,frl); p.insert(pos+1,kl)
lg=p.create_group([frl,kl],name='Legend',open_folder=True)
p.remove(colo); lg.append(colo)
arch=p.create_group([], name='_Archive (old 14-02-2026 layers)') if False else None
# keep old layers in a hidden archive group at the bottom
for l in old: p.insert(1,l)
ag=p.create_group(old,name='_Archive (old layers, hidden)',open_folder=False); ag.visible=False
p.remove(ag); p.insert(0,ag)
print([ (l.name,[c.name for c in l] if l.is_group() else '') for l in p])
# composite
comp=bg[...,:3].copy().astype(np.float32)
pal=np.array([c[2] for c in C],np.float32)
comp[cls>=0]=pal[cls[cls>=0]]
for a in (frame,keyl):
    al=a[...,3:]/255.; comp=a[...,:3]*al+comp*(1-al)
# colophon text from the original composite
oc=np.load('comp.npy'); cb=colo.bbox; comp[cb[1]:cb[3],cb[0]:cb[2]]=oc[cb[1]:cb[3],cb[0]:cb[2]]
comp=np.clip(comp+0.5,0,255).astype(np.uint8); np.save('newcomp2.npy',comp)
p._update_preview=lambda: None
p._record.image_data.set_data(numpy_io.encode_image_data(p,comp.astype(np.float32)/255.,np.ones((H,W,1),np.float32)),p._record.header)
p.save('EurthKoppenMap_14122026.psd')
Image.fromarray(comp).save('EurthKoppenMap_14122026.png',optimize=True)
