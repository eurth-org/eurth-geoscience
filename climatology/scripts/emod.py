import numpy as np
from PIL import Image
from scipy import ndimage as ndi
W,H=8000,4000
e4=np.load('e_final.npy')
E=np.array(Image.fromarray(ndi.gaussian_filter(e4,1.5)).resize((W,H),Image.BILINEAR)).astype(np.float32)
np.save('E_orig.npy',E)
ln=np.load('lv_new.npy'); d=np.load('diff2.npy')
R=ndi.binary_dilation(d,iterations=6)
ys,xs=np.where(R); y0,y1,x0,x1=ys.min(),ys.max()+1,xs.min(),xs.max()+1
L=ln[y0:y1,x0:x1].astype(int); Eo=E[y0:y1,x0:x1]
LO=np.array([0,0,50,500,2000,4000,6000],float); HI=np.array([0,50,500,2000,4000,6000,7500],float)
prox=np.zeros_like(Eo)
for k in range(1,7):
    m=L==k
    if not m.any(): continue
    dk=ndi.distance_transform_edt(L>=k)   # distance from lower terrain
    f=np.clip(0.15+dk/15,0.15,0.9)
    prox[m]=(LO[k]+(HI[k]-LO[k])*f)[m]
# keep original elevation where it already agrees with the new band
agree=(Eo>=LO[np.clip(L,0,6)])&(Eo<HI[np.clip(L,0,6)]+1)
new=np.where(agree,Eo,prox)
sm=ndi.gaussian_filter(new,1.0)
Rs=R[y0:y1,x0:x1]
Eo2=Eo.copy(); Eo2[Rs]=np.where(agree[Rs],Eo[Rs],sm[Rs])
E[y0:y1,x0:x1]=Eo2
np.save('E_mod.npy',E); print('modified px',(Eo2!=Eo).sum())
