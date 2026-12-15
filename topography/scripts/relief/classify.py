import numpy as np
from PIL import Image
S=np.load('../psd2/stack_new.npy').astype(np.int32)
land0=np.array(Image.open('../psd2/lay/t_0-50m.png'))[...,3]>127
pal=np.array([(165,185,139),(184,199,163),(198,211,180),(215,225,205),(220,201,170),(255,255,255)])
d=((S[...,None,:]-pal[None,None])**2).sum(-1) if False else None
cls=np.zeros(S.shape[:2],np.int8); best=np.full(S.shape[:2],1e9)
for i,c in enumerate(pal):
    dd=((S-c)**2).sum(-1); m=dd<best; best[m]=dd[m]; cls[m]=i
cls[~land0]=-1
np.save('cls8k.npy',cls)
print([(i,(cls==i).mean()) for i in range(-1,6)], 'badfit', (best[land0]>300).mean())
im=np.zeros(cls.shape+(3,),np.uint8); cols=[(0,0,0),(40,120,40),(120,170,60),(200,200,80),(200,120,40),(150,60,20),(255,255,255)]
for i in range(-1,6): im[cls==i]=cols[i+1]
Image.fromarray(im).resize((2000,1000),Image.NEAREST).save('cls_s.png')
