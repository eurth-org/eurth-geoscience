import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np, cv2, gc
from PIL import Image
from scipy import ndimage as ndi
from psd_tools import PSDImage
W,H=8000,4000
e4=np.load('e_final.npy')
E=np.array(Image.fromarray(ndi.gaussian_filter(e4,1.5)).resize((W,H),Image.BILINEAR)).astype(np.float32)
TH=[50,500,2000,4000,6000]
lv_old=np.zeros((H,W),np.uint8)
for i,t in enumerate(TH): lv_old[E>=t]=i+2
p=PSDImage.open(WORK + '/son/Eurth_Map_07122026_1_8.psd')
g=[x for x in p.descendants() if x.is_group() and x.name=='topography layers'][0]
names=['0-50m','50-500m','500-2000m','2000-4000m','+4000m','+6000m']
lv=np.zeros((H,W),np.uint8)
for i,n in enumerate(names):
    ls=[x for x in g if x.name==n]
    if not ls: continue
    l=ls[0]; a=np.asarray(l.topil().convert('RGBA'))[...,3]; x0,y0=l.offset
    f=np.zeros((H,W),bool); h,w=a.shape; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]>127; lv[f]=i+1; del a
land=np.load('land.npy')
d=(lv!=np.where(lv_old==0,1,lv_old))&land&(lv>0)
lab,k=ndi.label(d); sz=ndi.sum(d,lab,range(1,k+1))
big=np.isin(lab,1+np.where(sz>=40)[0])
print('diff px',d.sum(),'in big comps',big.sum())
lab2,k2=ndi.label(ndi.binary_dilation(big,iterations=15))
for s in ndi.find_objects(lab2):
    n=big[s].sum()
    if n>300: print(s[1].start,s[1].stop,s[0].start,s[0].stop,n)
np.save('lv_new.npy',lv); np.save('lv_old.npy',lv_old); np.save('diffbig.npy',big)
