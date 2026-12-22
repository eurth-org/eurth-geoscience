import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from psd_tools import PSDImage
W,H=8000,4000
p=PSDImage.open(WORK + '/son/Eurth_Map_07122026_1_8.psd')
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
# ---- Koppen classes (new climate map, 30 classes) -> ground colour (biome) ----
import sys; sys.path.insert(0,WORK + '/clim')
from classes import C as KC
BC={'Af':(38,112,52),'Am':(62,128,58),'Aw/As':(150,158,72),'BWh':(222,190,128),'BSh':(200,178,112),'BWk':(196,182,150),
 'BSk':(178,172,122),'Cfa':(86,144,64),'Cfb':(76,136,72),'Cfc':(70,118,82),'Csa':(160,158,86),'Csb':(140,150,84),'Csc':(118,138,86),
 'Cwa':(104,150,70),'Cwb':(96,140,72),'Cwc':(120,135,95),'Dfa':(84,130,66),'Dfb':(74,120,68),'Dfc':(60,98,72),'Dfd':(72,92,78),
 'Dsa':(170,160,100),'Dsb':(140,145,95),'Dsc':(100,115,85),'Dsd':(110,112,95),'Dwa':(90,130,68),'Dwb':(78,118,70),'Dwc':(62,96,74),
 'Dwd':(74,90,80),'ET':(150,148,124),'EF':(240,242,244)}
cols=np.array([BC[k[0]] for k in KC],np.float32)
cls=np.load(WORK + '/clim/cls2.npy').astype(np.int32)
known=cls>=0
_,(iy,ix)=ndi.distance_transform_edt(~known,return_indices=True)
cls=cls[iy,ix]
col=cols[cls]
EFI=[k[0] for k in KC].index('EF')
# soft transitions between biomes (~15 km)
col=np.stack([ndi.gaussian_filter(col[...,c],2.0,mode='wrap') for c in range(3)],-1)
# ---- tint strength fades with altitude (alpine zones keep the hypsometric colours) ----
a2=L['2000-4000m'][...,3]/255.; a4=L['+4000m'][...,3]/255.; a6=L['+6000m'][...,3]/255.
ice=L['Antargis ice cap'][...,3]/255.
s=1.0-0.35*a2-0.35*a4-0.30*a6
s=s*(1-ice)*(cls!=EFI)
alpha=np.where(inner,s,0)
alpha=ndi.gaussian_filter(alpha,0.7)*inner
out=np.zeros((H,W,4),np.uint8); out[...,:3]=np.clip(col+0.5,0,255); out[...,3]=np.clip(alpha*255+0.5,0,255)
Image.fromarray(out).save('biome_layer_1412.png')
print('land tinted px',(alpha>0.5).sum())
