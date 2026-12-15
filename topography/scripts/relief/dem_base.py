import numpy as np
from PIL import Image
from scipy import ndimage as ndi
c8=np.load('cls8k.npy')
# downsample by mode-ish: take max-of-majority via 2x2 median
c=c8.reshape(2000,2,4000,2).transpose(0,2,1,3).reshape(2000,4000,4)
c=np.sort(c,axis=-1)[...,2]          # upper-median of the 4
land=c>=0
lv=[(0,50),(50,500),(500,2000),(2000,4000),(4000,6000),(6000,7500)]
# Antarctic ice sheet: big white component touching the south edge
ice=np.zeros_like(land)
lab,k=ndi.label(c==5); 
for q in np.unique(lab[-5:,:]): 
    if q: ice|=lab==q
e=np.zeros(c.shape,np.float32)
def edt_wrap(mask):
    # distance to True pixels with horizontal wrap (pad 400px)
    P=400; m=np.concatenate([mask[:,-P:],mask,mask[:,:P]],1)
    d=ndi.distance_transform_edt(~m)[:,P:-P]; return d
for k,(lo,hi) in enumerate(lv):
    mk=c==k
    if not mk.any(): continue
    dl=edt_wrap(c<k)          # includes sea (-1)
    du=edt_wrap(c>k) if (c>k).any() else np.full(c.shape,1e6)
    du=np.minimum(du,dl*1.5+25)  # interiors without higher ground: rise toward mid-band
    t=dl/(dl+du)
    e[mk]=(lo+(hi-lo)*t)[mk]
e[~land]=0
np.save('e_base.npy',e); np.save('land4k.npy',land); np.save('ice4k.npy',ice); np.save('c4k.npy',c)
print('done', e.max())
