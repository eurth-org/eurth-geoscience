import numpy as np, cv2, json, sys
from PIL import Image, ImageDraw
from psd_tools import PSDImage
W,H=8000,4000
def full(l):
    a=np.asarray(l.topil().convert('RGBA')); f=np.zeros((H,W,4),np.uint8)
    x0,y0=l.offset; h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
    f[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]; return f
def load(fn):
    p=PSDImage.open(fn)
    g=[x for x in p.descendants() if x.is_group() and x.name=='topography layers'][0]
    names=[x.name for x in g]
    order=['0-50m','50-500m','500-2000m','2000-4000m','+4000m','+6000m']
    v=np.zeros((H,W),np.uint8)
    for i,n in enumerate(order):
        if n in names: v[full([x for x in g if x.name==n][0])[...,3]>127]=i+1
    rv=full([x for x in p.descendants() if x.name=='Rivers and Lakes'][0])
    return p,v,rv
if __name__=='__main__':
    p,v,rv=load(sys.argv[1]); np.save('lv_v.npy',v); np.save('lv_rv.npy',rv[...,3])
    x0,y0,x1,y1=1850,1430,2250,1720
    pal=np.array([[200,225,245],[60,120,40],[200,190,90],[170,80,40],[240,240,240],[255,255,255],[255,255,255]],np.uint8)
    img=pal[v[y0:y1,x0:x1]]; img[rv[y0:y1,x0:x1,3]>60]=[30,80,230]
    im=Image.fromarray(img).resize(((x1-x0)*3,(y1-y0)*3),Image.NEAREST); d=ImageDraw.Draw(im)
    for e in json.load(open('tz_ellipses.json')):
        cx,cy=(e['cx']-x0)*3,(e['cy']-y0)*3
        pts=cv2.ellipse2Poly((int(cx),int(cy)),(int(e['a']*3),int(e['b']*3)),int(e['ang']),0,360,10)
        d.line([tuple(q) for q in pts]+[tuple(pts[0])],fill=(255,0,0),width=2)
    for k in range(0,x1-x0,50): d.text((k*3,2),str(x0+k),fill=(0,0,0))
    for k in range(0,y1-y0,50): d.text((2,k*3),str(y0+k),fill=(0,0,0))
    im.save(sys.argv[2])
