import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np, sys
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.api import numpy_io
from psd_tools.constants import Tag
sys.path.insert(0,'.')
from cblend import color_blend
W,H=8000,4000
p=PSDImage.open(WORK + '/son/Eurth_Map_07122026_1_8.psd')
lp=[l for l in p.descendants() if l.name.startswith('Ground colour (biomes')][0]
B=np.array(Image.open('biome_layer_1412.png'))
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
im=Image.fromarray(B); bb=im.getbbox()
nl=PixelLayer.frompil(im.crop(bb),p,name='Ground colour (biomes, Koppen 14-12-2026)',top=bb[1],left=bb[0])
for t in list(lp._record.tagged_blocks.keys()):
    if t not in (Tag.UNICODE_LAYER_NAME,Tag.LAYER_ID,Tag.LAYER_NAME_SOURCE_SETTING): nl._record.tagged_blocks[t]=lp._record.tagged_blocks[t]
nl._record.blend_mode=lp._record.blend_mode; nl._record.opacity=lp._record.opacity
nl._record.flags=lp._record.flags
par=lp.parent; i=par.index(lp); par.remove(lp); par.insert(i,nl)
nl.visible=True
PSDImage.pil_mode=_pm
# preview: colour-blend on unobstructed terrain pixels
prev=np.array(p.topil().convert('RGB')).astype(np.float32)
phys=np.array(Image.open(WORK + '/newmap_base.png')).astype(np.float32)
clean=np.abs(prev-phys).max(-1)<10
al=(B[...,3:]/255.)*(lp.opacity/255.)
cb=color_blend(prev/255.,B[...,:3]/255.)*255.
out=np.where(clean[...,None],cb*al+prev*(1-al),prev)
out=np.clip(out+0.5,0,255).astype(np.uint8)
p._update_preview=lambda: None
p._record.image_data.set_data(numpy_io.encode_image_data(p,out.astype(np.float32)/255.,np.ones((H,W,1),np.float32)),p._record.header)
p.save(WORK + '/son/Eurth_Map_14122026.psd')
Image.fromarray(out).save(WORK + '/son/Eurth_Map_14122026.png')
Image.fromarray(out[1300:1800,1700:2400]).save(WORK + '/son/biome_check.png')
print('clean frac on land', clean[B[...,3]>0].mean())
