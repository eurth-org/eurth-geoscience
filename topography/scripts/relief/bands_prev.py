import numpy as np, sys
from PIL import Image
e=np.load(sys.argv[1]); land=np.load('land4k.npy')
pal=np.array([(104,213,246),(165,185,139),(184,199,163),(198,211,180),(215,225,205),(220,201,170),(255,255,255)],np.uint8)
k=np.digitize(e,[50,500,2000,4000,6000])+1; k[~land]=0
im=pal[k]
Image.fromarray(im).save(sys.argv[2])
