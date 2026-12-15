import numpy as np, os
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.api import numpy_io
p=PSDImage.open('out3.psd')
topo=[g for g in [g for g in p if g.name=='lands'][0] if g.name=='topography layers'][0]
old=[l for l in topo if l.name.startswith('Ground colour')][0]
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
im=Image.open('biome_layer.png'); bb=im.getbbox()
nl=PixelLayer.frompil(im.crop(bb),p,name='Ground colour (biomes, Koppen 02-12-2026)',top=bb[1],left=bb[0])
PSDImage.pil_mode=_pm
nl.blend_mode=old.blend_mode; nl.opacity=old.opacity
i=topo.index(old); topo.remove(old); topo.insert(i,nl)
p._update_preview=lambda: None
if os.path.exists('preview4.npy'):
    rgb=np.load('preview4.npy')
    p._record.image_data.set_data(numpy_io.encode_image_data(p,rgb.astype(np.float32)/255.,np.ones(rgb.shape[:2]+(1,),np.float32)),p._record.header)
p.save('out4.psd')
print([l.name for l in topo])
