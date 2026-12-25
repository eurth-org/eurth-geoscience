"""Compare a temperature field (ioaa_t.npz) with the published Plate 1a, class by class.

    python tools/compare_plate1a.py IOAA_T.npz FILLS LV_NEW.npy

FILLS: a folder with ioaa_plate1a_ann_fill.png and ioaa_plate1a_range_fill.png of Map-Archive (Fill/IOAA). The colours are
read with the plate script's own scales. Used to check the calibration of the energy-balance model (ebm_calibrate.py).
"""
import os
import numpy as np, cv2, sys
from PIL import Image
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'climatology', 'scripts', 'ioaa_p1a_map.py')).read()
P=sys.argv[2].rstrip('/')+'/'
import matplotlib; matplotlib.use('Agg')
from matplotlib.colors import ListedColormap, BoundaryNorm, LinearSegmentedColormap
_ls=src.split("\n"); ns=dict(np=np,ListedColormap=ListedColormap,BoundaryNorm=BoundaryNorm,LinearSegmentedColormap=LinearSegmentedColormap)
a_=next(i for i,l in enumerate(_ls) if l.startswith('LEV_T')); b_=next(i for i,l in enumerate(_ls) if 'NM_R = BoundaryNorm' in l)
exec("\n".join(_ls[a_-4 if a_>4 and 'tc' not in "".join(_ls[a_:b_]) else a_:b_+1]),ns)
def classes(f,vals,lev):
    cm=ns['CM_T'] if 'ann' in f else ns['CM_R']
    im=np.array(Image.open(P+f).convert('RGB'))[1::2,1::2].astype(np.int32)
    pal=np.round(np.array(cm.colors if hasattr(cm,'colors') else [cm(i) for i in range(cm.N)],object).tolist() if not isinstance(cm.colors[0],str) else [matplotlib.colors.to_rgb(q) for q in cm.colors],6)
    pal=(np.array(pal,float)[:,:3]*255).round().astype(int)
    d=np.stack([np.abs(im-q).max(-1) for q in pal]); p=d.argmin(0); 
    if (d.min(0)>4).mean()>0.001: print('unmatched colours',(d.min(0)>4).mean())
    return p,np.clip(np.digitize(vals,lev)-1,0,cm.N-1)
z=np.load(sys.argv[1]); a=z['ann'].astype(np.float32); r=(z['warm']-z['cold']).astype(np.float32)
lat=90-(np.arange(2000)+.5)*.09; c=np.cos(np.radians(lat))[:,None]*np.ones((1,4000))
land=cv2.resize((np.load(sys.argv[3])>=1).astype(np.float32),(4000,2000),interpolation=cv2.INTER_AREA)>0.5
for n,f,v,lev in (('annual','ioaa_plate1a_ann_fill.png',a,np.arange(-60,41,5)),('range','ioaa_plate1a_range_fill.png',r,np.arange(0,61,5))):
    p,k=classes(f,v,lev); 
    for nm,m in (('all',land|~land),('land',land),('sea',~land)):
        d=(k-p)[m]; w=c[m]; print(n,nm,'same class %.1f%%'%(100*w[d==0].sum()/w.sum()),'off by >1: %.2f%%'%(100*w[np.abs(d)>1].sum()/w.sum()),'mean shift %.2f C'%(5*(d*w).sum()/w.sum()))
print('lat   land: d-annual d-range | sea: d-annual d-range')
pa,ka=classes('ioaa_plate1a_ann_fill.png',a,np.arange(-60,41,5)); pr,kr=classes('ioaa_plate1a_range_fill.png',r,np.arange(0,61,5))
for l0 in range(80,-90,-10):
    b=((lat<=l0+10)&(lat>l0))[:,None]
    q=lambda k,p,m: 5*((k-p)*c)[m].sum()/max(c[m].sum(),1)
    print('%4d'%l0,'%6.2f %6.2f | %6.2f %6.2f'%(q(ka,pa,b&land),q(kr,pr,b&land),q(ka,pa,b&~land),q(kr,pr,b&~land)), round(float(r[b&land].mean()),1) if (b&land).any() else '')
