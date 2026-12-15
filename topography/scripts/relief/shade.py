import numpy as np, sys
from PIL import Image
def shade(e,land,out,scale=0.02):
    gy,gx=np.gradient(e*scale)
    az,alt=np.radians(315),np.radians(45)
    sl=np.arctan(np.hypot(gx,gy)); asp=np.arctan2(-gx,gy)
    hs=np.sin(alt)*np.cos(sl)+np.cos(alt)*np.sin(sl)*np.cos(az-asp)
    t=np.clip(e/5000,0,1)
    col=np.stack([90+150*t,140+60*t,80+100*t],-1)*(0.55+0.6*np.clip(hs,0,1))[...,None]
    col[~land]=(40,60,90)
    Image.fromarray(np.clip(col,0,255).astype(np.uint8)).save(out)
if __name__=='__main__':
    e=np.load(sys.argv[1]); land=np.load('land4k.npy'); shade(e,land,sys.argv[2])
