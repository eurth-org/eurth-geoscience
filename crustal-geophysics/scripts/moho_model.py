# Crustal thickness (Moho depth) model for Eurth, km
import numpy as np, json
exec(open('prov_model.py').read())
from scipy import ndimage as ndi
code=lambda c:P==PI[c]
# elevation proxy (km) from topographic bands, regionally smoothed
# review N1: indexed by the band code (1 = 0-50 m ... 5 = 4,000 m and more); the table was one band off
MID=np.array([0,0.025,0.275,1.25,3.0,5.0,6.5])
Ekm=MID[np.clip(LV,0,6)]
Ekm=ndi.gaussian_filter(Ekm,3.0)
landall=LAND|ICE|code('LK')
# --- continental crust: Airy isostasy + province corrections ---
T=33.0+7.0*Ekm
T+=ndi.gaussian_filter(np.select([code('SH'),code('PL'),code('PO'),code('MO'),code('CO'),code('RF'),code('BA'),code('LP'),code('IC')],
             [6.0,3.0,4.0,2.0,3.0,-7.0,-3.0,6.0,4.0],0.0),7.0)
T+=1.5*fbm([80,30],[1.0,0.4],7)
# --- oceanic crust ---
ocean=~landall
dcoast=ndi.distance_transform_edt(ocean)*KM          # km from shore
Toc=6.4+0.8*np.clip(AGEf/150,0,1)+0.6*fbm([60],[1.0],8)
Toc=np.where(OMf,Toc,Toc)
# continental margins: thinning over ~250 km, and oceanic plateaus / hotspot swells thicker
tcoast=ndi.gaussian_filter(np.where(landall,T,np.nan_to_num(T)),1)
_,(iy,ix)=ndi.distance_transform_edt(ocean,return_indices=True)
Tshore=T[iy,ix]
wmar=np.clip(1-dcoast/np.where(OMf,180.0,320.0),0,1)**1.3
Toc=Toc*(1-wmar)+np.maximum(Tshore-8,18)*wmar*np.where(OMf,0.9,1.0)
Toc=np.where(ocean&~OMf,np.maximum(Toc,14+6*np.clip(1-dcoast/600,0,1)),Toc)
_hm=np.zeros((H,W),np.uint8)
for h_ in D['HOT']: cv2.circle(_hm,(int(h_['x']),int(h_['y'])),2,1,-1)
dHP=ndi.distance_transform_edt(_hm==0)*KM
hs=np.clip(1-dHP/350,0,1); Toc=Toc+9*hs**1.5*ocean
Toc=Toc+np.where(LIPm>0,12,0)
MOHO=np.where(landall,T,Toc)
MOHO=ndi.gaussian_filter(MOHO,2.0)
MOHO=np.clip(MOHO,4.5,75)
np.save('moho.npy',MOHO.astype(np.float32))
# statistics
w=np.cos(np.radians(lat))
st={'mean_cont':float((MOHO*w)[landall].sum()/w[landall].sum()),'mean_ocean':float((MOHO*w)[ocean].sum()/w[ocean].sum()),
    'max':float(MOHO.max()),'min':float(MOHO.min())}
byp={}
names={'SH':'Shields','PL':'Platforms','PO':'Paleozoic orogens','MO':'Mesozoic orogens','CO':'Cenozoic orogens',
       'RF':'Continental rifts','BA':'Basins','LP':'Large igneous provinces','IC':'Ice-covered continent (Antargis)',
       'CM':'Continental margins','RC':'Ridge crests','YB':'Young ocean basins','MB':'Mature ocean basins','OB':'Old ocean basins'}
for c,nm in names.items():
    m=code(c)
    if m.sum()==0: continue
    v=MOHO[m]; byp[nm]={'mean':float((v*w[m]).sum()/w[m].sum()),'p10':float(np.percentile(v,10)),'p90':float(np.percentile(v,90))}
# thickest points (named province nearest)
pts=[]
mm=MOHO.copy()
for k in range(8):
    y_,x_=np.unravel_index(np.argmax(mm),mm.shape)
    best=min(prov,key=lambda q:(q['x']-x_)**2+(q['y']-y_)**2)
    pts.append(dict(x=int(x_),y=int(y_),v=float(MOHO[y_,x_]),lat=float(90-(y_+0.5)/H*180),lon=float((x_+0.5)/W*360-180),near=best['name']))
    yy,xx=np.ogrid[:H,:W]; mm[(yy-y_)**2+(xx-x_)**2<120**2]=0
st['by']=byp; st['thick']=pts
json.dump(st,open('moho_stats.json','w'))
print(st['mean_cont'],st['mean_ocean'],st['max'],st['min']); [print(k,v) for k,v in byp.items()]; [print(p) for p in pts]
from PIL import Image
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.imsave('moho_prev.png',MOHO[::2,::2],cmap='viridis_r',vmin=5,vmax=70)
