from PIL import Image; import numpy as np
from scipy import ndimage as ndi
im=np.array(Image.open('src.png').convert('RGB')).astype(int)
H,W,_=im.shape
pal={('R',0):(176,119,119),('R',1):(218,180,183),('B',0):(119,123,176),('B',1):(178,183,221),
     ('G',0):(119,176,120),('G',1):(178,219,183),('Y',0):(176,163,119),('Y',1):(218,209,183)}
keys=list(pal); P=np.array([pal[k] for k in keys])
d=((im[:,:,None,:]-P[None,None])**2).sum(-1)
idx=d.argmin(-1); dmin=d.min(-1)
lum=im.mean(-1)
black=lum<90
fam=np.array(['RBGY'.index(k[0]) for k in keys])[idx]
land=np.array([k[1] for k in keys])[idx]
fam[black]=-1
np.save('fam.npy',fam); np.save('land.npy',land)
# components of non-black, with wrap
lab,n=ndi.label(~black)
# merge across wrap
parent=list(range(n+1))
def f(a):
    while parent[a]!=a: parent[a]=parent[parent[a]]; a=parent[a]
    return a
for y in range(H):
    a,b=lab[y,0],lab[y,W-1]
    if a and b: parent[f(a)]=f(b)
lab=np.vectorize(lambda v: f(v) if v else 0)(np.arange(n+1))[lab]
ids,cnt=np.unique(lab[lab>0],return_counts=True)
big=ids[cnt>20000]
for i in big:
    m=lab==i; ys,xs=np.nonzero(m)
    fm=np.bincount(fam[m],minlength=4)
    print(i,m.sum(),'RBGY'[fm.argmax()],fm, int(xs.mean()),int(ys.mean()))
np.save('lab.npy',lab)
