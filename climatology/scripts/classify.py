import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from classes import C,IDX
W,H=8000,4000
comp=np.load('comp.npy').astype(np.int32)
orig=[IDX[k] for k in ['Af','Am','Aw/As','BWh','BSh','BWk','BSk','Cfa','Cfb','Csa','Csb','Csc','Cwa','Dfa','Dfb','Dfc','Dfd','ET','EF']]
pal=np.array([C[i][2] for i in orig]+[(28,28,28)],np.int32)
best=np.full((H,W),1e9); cls=np.full((H,W),-1,np.int16)
for j,c in enumerate(pal):
    d=((comp-c)**2).sum(-1); m=d<best; best[m]=d[m]; cls[m]=orig[j] if j<len(orig) else -1
cls[best>40**2]=-1
# land = current coastline (main map) without lakes
land=np.array(Image.open(WORK + '/psd2/lay/t_0-50m.png'))[...,3]>127
riv=np.array(Image.open(WORK + '/psd2/lay/tavok_rivers_base.png'))[...,3]>0
lakes=ndi.binary_dilation(ndi.binary_opening(riv,iterations=2),iterations=2)&riv
lakes=ndi.binary_fill_holes(lakes)|lakes
land&=~lakes
leg=np.zeros((H,W),bool); leg[3590:,480:2580]=True
land&=~leg
cls[~land]=-1
known=cls>=0
_,(iy,ix)=ndi.distance_transform_edt(~known,return_indices=True)
filled=np.where(land&~known,cls[iy,ix],cls)
print('filled land px',(land&~known).sum())
np.save('cls0.npy',filled.astype(np.int16)); np.save('land.npy',land); np.save('legmask.npy',leg)
from collections import Counter
cnt=Counter(filled[filled>=0].ravel().tolist()); print({C[k][0]:v for k,v in sorted(cnt.items())})
