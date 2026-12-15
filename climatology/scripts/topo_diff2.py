import numpy as np
from scipy import ndimage as ndi
from psd_tools import PSDImage
W,H=8000,4000
names=['0-50m','50-500m','500-2000m','2000-4000m','+4000m','+6000m']
def levels(fn):
    p=PSDImage.open(fn)
    g=[x for x in p.descendants() if x.is_group() and x.name=='topography layers'][0]
    lv=np.zeros((H,W),np.uint8)
    for i,n in enumerate(names):
        ls=[x for x in g if x.name==n]
        if not ls: continue
        l=ls[0]; a=np.asarray(l.topil().convert('RGBA'))[...,3]; x0,y0=l.offset
        f=np.zeros((H,W),bool); h,w=a.shape; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
        f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]>127; lv[f]=i+1; del a
    return lv
lo=levels('/mnt/user-data/uploads/Eurth_Map_07122026_1.psd')
ln=np.load('lv_new.npy')
np.save('lv_dec2.npy',lo)
land=np.load('land.npy')
d=(lo!=ln)&land
lab,k=ndi.label(d); sz=ndi.sum(d,lab,range(1,k+1))
big=np.isin(lab,1+np.where(sz>=20)[0])
print('diff px',d.sum(),'big',big.sum())
lab2,k2=ndi.label(ndi.binary_dilation(big,iterations=15))
for s in ndi.find_objects(lab2):
    n=big[s].sum(); dd=(ln[s].astype(int)-lo[s].astype(int))[big[s]]
    print(s[1].start,s[1].stop,s[0].start,s[0].stop,n,'up',(dd>0).sum(),'down',(dd<0).sum())
np.save('diff2.npy',d)
