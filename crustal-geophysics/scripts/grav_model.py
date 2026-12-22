# Free-air gravity anomaly model for Eurth (mGal)
import numpy as np, json, cv2
exec(open('moho_model.py').read().split("np.save('moho.npy'")[0])
from scipy import ndimage as ndi
# ---- surface height h (m): land from bands, ocean from crustal age (plate cooling) ----
Hm=Ekm*1000.0
depth=2600+330*np.sqrt(np.clip(AGEf,0,200))
depth=np.where(OMf,depth,np.nan)
dsh=ndi.distance_transform_edt(ocean)*KM
shelf_depth=120+np.clip(dsh-40,0,None)*38.0             # shelf (~40 km) then continental slope
deep=np.where(np.isnan(depth),4300.0,depth)
dep=np.minimum(deep,shelf_depth)
h=np.where(landall,Hm,-dep)
# ---- topographic (uncompensated part): Bouguer slab of short-wavelength relief ----
k=0.1119*0.33   # mGal per metre (2πGρ), partly compensated
hreg=ndi.gaussian_filter(h,12.0,mode=['nearest','wrap'])               # ~120 km regional isostatic compensation
FA=k*(h-hreg)*np.where(landall,0.7,1.0)
# ---- subduction zones: trench low, outer rise, forearc/arc high ----
TR=np.zeros((H,W),np.float32); AR=np.zeros((H,W),np.float32); RI=np.zeros((H,W),np.float32)
for s in out:
    if s['L']<40: continue
    p,n=s['p'],s['n']
    for i,j,c in runs(s['cls']):
        if c!='C': continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        if ca>0.42 and cb>0.42: continue
        over=1 if cb>=ca else -1
        seg=p[i:min(j+1,len(p))]; nn=n[i:min(j+1,len(p))]*over
        for arr,off,lw in ((TR,-3.5,3),(AR,7,4),(RI,-14,6)):
            q=seg+nn*off
            cv2.polylines(arr,[np.round(q).astype(np.int32).reshape(-1,1,2)],False,1.0,lw)
TRb=ndi.gaussian_filter(TR,2.2); TRb/=max(TRb.max(),1e-6)
ARb=ndi.gaussian_filter(AR,3.5); ARb/=max(ARb.max(),1e-6)
RIb=ndi.gaussian_filter(RI,5.0); RIb/=max(RIb.max(),1e-6)
FA+=-210*TRb+130*ARb+28*RIb
# ---- ridges, hotspots, rifts, sedimentary basins ----
FA+=32*np.exp(-np.clip(AGEf,0,60)/6.0)*OMf
FA+=45*np.clip(1-dHP/500,0,1)**1.5
FA+=-38*np.exp(-(dD/80.0)**2)*landall
FA+=-15*ndi.gaussian_filter(code('BA').astype(np.float32),6)
FA+=-25*ndi.gaussian_filter(code('IC').astype(np.float32)*(lat<-60),8)   # post-glacial rebound still in progress
# review A25: the northern ice sheets of the last glacial (Plate 11) left their rebound lows too (Hudson Bay, -30 mGal on the Earth)
_LG=cv2.resize(np.load('clim/ioaa_lgm.npz')['sheet'].astype(np.uint8),(W,H),interpolation=cv2.INTER_NEAREST)>0
FA+=-22*ndi.gaussian_filter((_LG&(lat>0)).astype(np.float32),12)
# long-wavelength mantle signal
FA+=14*fbm([300,120],[1.0,0.5],11)
FA=ndi.gaussian_filter(FA,1.0)
FA=np.clip(FA,-260,260).astype(np.float32)
np.save('gravity.npy',FA)
w=np.cos(np.radians(lat))
st={'mean':float((FA*w).sum()/w.sum()),'rms':float(np.sqrt((FA**2*w).sum()/w.sum())),'min':float(FA.min()),'max':float(FA.max())}
feat={}
masks={'Ocean trenches':TRb>0.5,'Volcanic arcs and forearcs':ARb>0.5,'Outer rises':(RIb>0.6)&ocean,
       'Mid-ocean ridge crests':(AGEf<5)&OMf,'Hotspot swells':(dHP<300),'Continental rifts':(dD<60)&landall,
       'Cenozoic mountain belts':code('CO'),'Paleozoic mountain belts':code('PO'),'Shields':code('SH'),'Platforms':code('PL'),
       'Ocean basins (> 40 Ma)':(AGEf>40)&OMf&(TRb<0.1)}
for nm,m in masks.items():
    if m.sum()==0: continue
    v=FA[m]; feat[nm]={'mean':float((v*w[m]).sum()/w[m].sum()),'p10':float(np.percentile(v,10)),'p90':float(np.percentile(v,90))}
ext=[]
for sign in (-1,1):
    mm=FA*sign; mm=mm.copy()
    for kk in range(5):
        y_,x_=np.unravel_index(np.argmax(mm),mm.shape)
        typ=max(masks,key=lambda nm:masks[nm][y_,x_])
        ext.append(dict(x=int(x_),y=int(y_),v=float(FA[y_,x_]),lat=float(90-(y_+0.5)/H*180),lon=float((x_+0.5)/W*360-180),
                        typ=typ if masks[typ][y_,x_] else ('Mountain belt' if landall[y_,x_] else 'Ocean floor')))
        yy,xx=np.ogrid[:H,:W]; mm[(yy-y_)**2+(xx-x_)**2<150**2]=-1e9
st['feat']=feat; st['ext']=ext
json.dump(st,open('grav_stats.json','w'))
print(st['mean'],st['rms'],st['min'],st['max']); [print(k,v) for k,v in feat.items()]; [print(e) for e in ext]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.imsave('grav_prev.png',FA[::2,::2],cmap='RdBu_r',vmin=-200,vmax=200)
