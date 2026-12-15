import numpy as np
from scipy import ndimage as ndi
lab=np.load('lab.npy'); fam=np.load('fam.npy'); land=np.load('land.npy')
H,W=lab.shape
ids,cnt=np.unique(lab[lab>0],return_counts=True)
big=ids[cnt>4000]
for i,c in zip(ids,cnt):
    if c>4000:
        m=lab==i; ys,xs=np.nonzero(m); fm=np.bincount(fam[m],minlength=4)
        print(i,c,'RBGY'[fm.argmax()],int(xs.mean()),int(ys.mean()))
L=np.where(np.isin(lab,big),lab,0)
# fill gaps by nearest label, using padded wrap
pad=200
Lp=np.concatenate([L[:,-pad:],L,L[:,:pad]],1)
_,(iy,ix)=ndi.distance_transform_edt(Lp==0,return_indices=True)
F=Lp[iy,ix][:,pad:pad+W]
np.save('F.npy',F)
