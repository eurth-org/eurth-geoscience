import numpy as np, os
from PIL import Image
from psd_tools import PSDImage
from psd_tools.api.layers import PixelLayer
from psd_tools.constants import BlendMode
from psd_tools.api import numpy_io
p=PSDImage.open('out2.psd')
topo=[g for g in [g for g in p if g.name=='lands'][0] if g.name=='topography layers'][0]
_pm=PSDImage.__dict__['pil_mode']; PSDImage.pil_mode=property(lambda self:'RGBA')
im=Image.open('biome_layer.png'); bb=im.getbbox()
nl=PixelLayer.frompil(im.crop(bb),p,name='Ground colour (biomes, Koppen)',top=bb[1],left=bb[0])
PSDImage.pil_mode=_pm
nl.blend_mode=BlendMode.COLOR; nl.opacity=179     # 70 %
p6=[l for l in topo if l.name=='+6000m'][0]
topo.insert(topo.index(p6)+1,nl)
print([l.name for l in topo])
p._update_preview=lambda: None
if os.path.exists('preview3.npy'):
    rgb=np.load('preview3.npy')
    p._record.image_data.set_data(numpy_io.encode_image_data(p,rgb.astype(np.float32)/255.,np.ones(rgb.shape[:2]+(1,),np.float32)),p._record.header)
p.save('out3.psd')
