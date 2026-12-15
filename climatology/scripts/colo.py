import numpy as np
from PIL import Image, ImageDraw, ImageFont
from psd_tools import PSDImage
from psd_tools.constants import Tag
from psd_tools.psd.engine_data import String as EString
from psd_tools.psd.descriptor import String as DString
from psd_tools.api import numpy_io
SRC='EurthKoppenMap_14122026.psd'
p=PSDImage.open(SRC)
c=[l for l in p.descendants() if l.name=='Colophon' and l.kind=='type'][0]
blk=c._record.tagged_blocks[Tag.TYPE_TOOL_OBJECT_SETTING].data
td=blk.text_data; e=td[b'EngineData'].value['EngineDict']
old=e['Editor']['Text'].value
new=old.replace('December 31st, 2025.','December 14th, 2025.').replace('For www.europans.com','For https://eurth.org/')
assert new!=old
e['Editor']['Text']=EString(new)
sr=e['StyleRun']['RunLengthArray']; pr=e['ParagraphRun']['RunLengthArray']
sr[2]=type(sr[2])(18); pr[5]=type(pr[5])(23)
print(sr,pr,len(new),sum(int(x) for x in sr),sum(int(x) for x in pr))
td[b'Txt ']=DString(new.rstrip('\r'))
# ---- pixels ----
im=c.topil().convert('RGBA'); A=np.array(im); W_,H_=im.size
fr='/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf'
ft=ImageFont.truetype(fr,13.75)
A[17:34,139:]=0
A[98:116,22:]=0
layer=Image.fromarray(A); d=ImageDraw.Draw(layer)
asc=ft.getmetrics()[0]
d.text((140,30-asc),'14th, 2025.',font=ft,fill=(0,0,0,255))
d.text((23,110-asc),'https://eurth.org/',font=ft,fill=(48,0,253,255))
w=ft.getlength('https://eurth.org/')
d.rectangle([23,112,23+int(round(w))-1,113],fill=(48,0,253,255))
layer.save('colo_new.png')
B=np.array(layer)
# write channels
rec=c._record; chans=c._channels
for i,ci in enumerate(rec.channel_info):
    idx={-1:3,0:0,1:1,2:2}[ci.id]
    chans[i].set_data(B[...,idx].tobytes(),W_,H_,8,1)
    ci.length=len(chans[i].data)+2
# preview patch
comp=np.array(p.topil().convert('RGB')).astype(np.float32)
x0,y0=c.offset
o=np.array(im).astype(np.float32); n=B.astype(np.float32)
reg=comp[y0:y0+H_,x0:x0+W_]
bgc=np.array([255,255,255],np.float32)  # legend background
under=(reg-o[...,:3]*(o[...,3:]/255.))/np.clip(1-o[...,3:]/255.,1e-3,1)
under=np.where(o[...,3:]>250,bgc,under)
reg=n[...,:3]*(n[...,3:]/255.)+under*(1-n[...,3:]/255.)
comp[y0:y0+H_,x0:x0+W_]=reg
comp=np.clip(comp+0.5,0,255).astype(np.uint8)
p._update_preview=lambda: None
p._record.image_data.set_data(numpy_io.encode_image_data(p,comp.astype(np.float32)/255.,np.ones(comp.shape[:2]+(1,),np.float32)),p._record.header)
p.save('EurthKoppenMap_14122026_v2.psd')
Image.fromarray(comp).save('EurthKoppenMap_14122026_v2.png')
q=PSDImage.open('EurthKoppenMap_14122026_v2.psd')
cc=[l for l in q.descendants() if l.name=='Colophon' and l.kind=='type'][0]
print(repr(cc.text)); cc.topil().save('colo_check.png')
Image.fromarray(comp[3660:3820,1880:2180]).resize((1200,640),Image.NEAREST).save('colo_prev.png')
