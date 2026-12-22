import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
H8,W8=4000,8000
L=WORK + '/psd2/lay/'
e=np.load('e_final.npy')
e8=np.array(Image.fromarray(e).resize((W8,H8),Image.BICUBIC)).astype(np.float32)
Ha=np.load(WORK + '/antar/antar_h8.npy')
land_a=np.array(Image.open(L+'t_0-50m.png'))[...,3].astype(np.float32)/255.
landm=land_a>0.5
c8=np.load('cls8k.npy')
lab,k=ndi.label(c8==5); ice8=np.zeros((H8,W8),bool)
for q in np.unique(lab[-5:,:]):
    if q: ice8|=lab==q
ice8=ndi.binary_dilation(ice8,iterations=6)
ice_core=ice8&landm
e8=np.where(ice_core,Ha,e8)
st=ndi.generate_binary_structure(2,1)
names=['50-500m','500-2000m','2000-4000m','+4000m','+6000m']; thr=[50,500,2000,4000,6000]
cols=[(184,199,163),(198,211,180),(215,225,205),(220,201,170),(255,255,255)]
dsea=ndi.distance_transform_edt(landm)
inner=dsea>=3.0          # keep the blue coastline and a thin 0-50 m rim always visible
prev=landm
tav=ndi.binary_dilation(np.load(WORK + '/psd2/tavok_region.npy'),iterations=2)
mind={'50-500m':6,'500-2000m':9,'2000-4000m':12,'+4000m':14,'+6000m':16}
for n,t,c in zip(names,thr,cols):
    m=(e8>t)&prev&(dsea>=mind[n])
    m=ndi.binary_closing(ndi.binary_opening(m,st,iterations=1),st,iterations=1)&prev
    lab,kk=ndi.label(m); sz=ndi.sum(m,lab,range(1,kk+1)); m=np.isin(lab,1+np.where(sz>=120)[0])
    h=~m; lab,kk=ndi.label(h); sz=ndi.sum(h,lab,range(1,kk+1)); m|=np.isin(lab,1+np.where(sz<120)[0])&prev
    prev=m
    S=ndi.gaussian_filter(m.astype(np.float32),0.9)
    a=np.clip((S-0.5)*2.6+0.5,0,1)
    a=np.minimum(a,land_a); a[dsea<mind[n]-1]=0
    old=np.array(Image.open(L+'new_%s.png'%n.replace('+','p')))   # ice sheet kept exactly as it was
    out=np.zeros((H8,W8,4),np.uint8); out[...,:3]=c; out[...,3]=np.round(a*255).astype(np.uint8)
    out[tav]=old[tav]                       # Tavok: keep the topography imported from the Tavok PSD
    Image.fromarray(out).save(L+'gen_%s.png'%n.replace('+','p'))
    print(n,'cover',(a>0.5).mean())

# Antargis ice cap: the former white fill, now a separate overlay layer
old6=np.array(Image.open(L+'new_p6000m.png'))
cap=np.zeros((H8,W8,4),np.uint8); cap[...,:3]=255
cap[...,3]=np.where(ice8,old6[...,3],0)
Image.fromarray(cap).save(L+'gen_icecap.png')
print('ice cap px',(cap[...,3]>127).sum())
