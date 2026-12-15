import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from psd_tools import PSDImage
W,H=8000,4000
p=PSDImage.open('out2.psd')
topo=[g for g in [g for g in p if g.name=='lands'][0] if g.name=='topography layers'][0]
def full(l):
    im=l.topil().convert('RGBA'); f=np.zeros((H,W,4),np.uint8); a=np.asarray(im)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
L={l.name:full(l) for l in topo if l.name!='zigzag pattern'}
z=L['0-50m'].astype(int)
# land interior only: keep the blue coastline stroke and the soft coastal fringe untouched
inner=(z[...,3]>250)&(np.abs(z[...,:3]-[165,185,139]).sum(-1)<40)
inner=ndi.binary_erosion(inner,iterations=1)
# ---- Koppen classes -> ground colour (biome) ----
K=np.array(Image.open('/mnt/user-data/uploads/2f3077f6-image.png').convert('RGB')).astype(int)
B={ # Koppen colour : (biome colour, label)
 (0,55,255):((38,112,52),'Af tropical rainforest'),(0,127,255):((62,128,58),'Am tropical monsoon forest'),
 (37,172,252):((150,158,72),'Aw/As savanna'),(255,34,0):((222,190,128),'BWh hot desert'),
 (251,162,0):((200,178,112),'BSh hot steppe'),(255,152,147):((196,182,150),'BWk cold desert'),
 (255,216,93):((178,172,122),'BSk cold steppe'),(255,251,0):((160,158,86),'Csa mediterranean scrub'),
 (201,195,0):((140,150,84),'Csb mediterranean woodland'),(152,147,0):((118,138,86),'Csc'),
 (198,250,70):((86,144,64),'Cfa humid subtropical forest'),(144,251,149):((104,150,70),'Cwa'),
 (33,194,0):((76,136,72),'Cfb temperate forest'),(0,253,255):((84,130,66),'Dfa'),
 (0,200,255):((74,120,68),'Dfb mixed forest'),(0,125,126):((60,98,72),'Dfc taiga'),
 (0,70,95):((72,92,78),'Dfd taiga'),(178,178,178):((150,148,124),'ET tundra'),(104,104,104):((240,242,244),'EF ice')}
cls=np.full((H,W),-1,np.int16); cols=np.zeros((len(B),3),np.float32)
for i,(kc,(bc,_)) in enumerate(B.items()):
    cls[(K==kc).all(-1)]=i; cols[i]=bc
known=cls>=0
_,(iy,ix)=ndi.distance_transform_edt(~known,return_indices=True)
cls=cls[iy,ix]                                   # fill coast mismatches / labels with the nearest class
col=cols[cls]
# soft transitions between biomes (~15 km)
col=np.stack([ndi.gaussian_filter(col[...,c],2.0,mode='wrap') for c in range(3)],-1)
# ---- tint strength fades with altitude (alpine zones keep the hypsometric colours) ----
a2=L['2000-4000m'][...,3]/255.; a4=L['+4000m'][...,3]/255.; a6=L['+6000m'][...,3]/255.
ice=L['Antargis ice cap'][...,3]/255.
s=1.0-0.35*a2-0.35*a4-0.30*a6
s=s*(1-ice)*(cls!=list(B).index((104,104,104)))
alpha=np.where(inner,s,0)
alpha=ndi.gaussian_filter(alpha,0.7)*inner
out=np.zeros((H,W,4),np.uint8); out[...,:3]=np.clip(col+0.5,0,255); out[...,3]=np.clip(alpha*255+0.5,0,255)
Image.fromarray(out).save('biome_layer.png')
print('land tinted px',(alpha>0.5).sum())
