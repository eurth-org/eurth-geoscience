import numpy as np
from PIL import Image
from scipy import ndimage as ndi
a=np.array(Image.open('/mnt/user-data/uploads/2f3077f6-image.png').convert('RGB'))[::2,::2].astype(int)
K={(0,55,255):1.0,(0,127,255):0.9,(37,172,252):0.6,(255,34,0):0.04,(251,162,0):0.22,(198,250,70):0.75,(144,251,149):0.6,
   (0,253,255):0.6,(0,200,255):0.6,(255,251,0):0.33,(201,195,0):0.45,(152,147,0):0.5,(255,152,147):0.07,(255,216,93):0.22,
   (33,194,0):0.8,(0,125,126):0.5,(0,70,95):0.35,(178,178,178):0.3,(104,104,104):0.0}
wet=np.full(a.shape[:2],np.nan,np.float32); arid=np.zeros(a.shape[:2],bool)
for c,v in K.items():
    m=(a==c).all(-1); wet[m]=v
    if c in [(255,34,0),(255,152,147)]: arid[m]=True
wet[1800:]=np.where(np.isnan(wet[1800:]),np.nan,wet[1800:])
known=~np.isnan(wet); _,(iy,ix)=ndi.distance_transform_edt(~known,return_indices=True)
wet=wet[iy,ix]; arid=arid[iy,ix]
wet=ndi.gaussian_filter(wet,3,mode='wrap')
np.save('wet4k.npy',wet); np.save('arid4k.npy',arid)
print(wet.min(),wet.max())
