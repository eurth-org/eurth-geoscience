import numpy as np
from scipy import ndimage as ndi
lab=np.load('lab.npy')
names={1:'Argic',2:'Thalassa',3:'Thalassa',4:'Europa',12:'Adlantic',13:'Paran',14:'Herenthem',
15:'Dolch-Adisi',20:'Alharun',24:'Tiauhain',50:'Aurelian',62:'Marenesia',92:'Antargic',93:'Helka'}
order=sorted(set(names.values()))
pid=np.zeros(lab.shape,int)-1
for k,v in names.items(): pid[lab==k]=order.index(v)
# fill holes inside Helka region (text)
H=order.index('Helka')
m=ndi.binary_fill_holes(ndi.binary_closing(pid==H,iterations=6))
pid[m & (pid<0)]=H
# also fill holes for each plate (text)
for i in range(len(order)):
    f=ndi.binary_fill_holes(pid==i); pid[f&(pid<0)]=i
# remaining -> nearest
idx=ndi.distance_transform_edt(pid<0,return_distances=False,return_indices=True)
pid=pid[idx[0],idx[1]]
np.save('pid.npy',pid); print(order); print(np.bincount(pid.ravel()))
