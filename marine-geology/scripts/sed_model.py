# Total sediment thickness model for Eurth (km)
import numpy as np, json, cv2
exec(open('grav_model.py').read().split("np.save('gravity.npy'")[0])
from scipy import ndimage as ndi
# ---------- ocean ----------
pel=0.05+0.55*(1-np.exp(-np.clip(AGEf,0,250)/70.0))
pel*=1+0.35*np.exp(-(lat/12.0)**2)                       # equatorial productivity belt
dsh=ndi.distance_transform_edt(ocean)*KM
_,(iy,ix)=ndi.distance_transform_edt(ocean,return_indices=True)
active=dConv[iy,ix]<350                                  # nearest coast lies on an active margin
actw=ndi.gaussian_filter(active.astype(np.float32),15.0,mode=['nearest','wrap'])
_ll,_nl=ndi.label(landall,structure=np.ones((3,3)))
_sz=np.r_[0,ndi.sum(np.ones((H,W)),_ll,range(1,_nl+1))]
bodyf=np.clip((np.log10(np.maximum(_sz[_ll[iy,ix]],1))-2.0)/3.0,0,1)   # small islands: little shelf sediment
bodyf=ndi.gaussian_filter(bodyf,6.0,mode=['nearest','wrap'])
marg=bodyf*(actw*2.0*np.exp(-dsh/90.0)+(1-actw)*7.5*np.exp(-dsh/260.0))
SEDo=pel+marg*ocean
# deep-sea fans at the mouths of large rivers
rv=RIV&LAND
lab,nr=ndi.label(rv,structure=np.ones((3,3)))
sz=ndi.sum(np.ones((H,W)),lab,range(1,nr+1))
coastadj=ndi.binary_dilation(ocean,iterations=2)&LAND
mouths=[]
for k in np.where(sz>=60)[0]:
    m=(lab==k+1)&coastadj
    if not m.any(): continue
    ys,xs=np.nonzero(m); i=len(ys)//2
    mouths.append((int(xs[i]),int(ys[i]),float(sz[k])))
FAN=np.zeros((H,W),np.float32)
for x,y,s_ in mouths:
    A=min(9.0,1.5+np.sqrt(s_)/4.0)
    img=np.zeros((H,W),np.float32); img[y,x]=1.0
    FAN=np.maximum(FAN,A*ndi.gaussian_filter(img,12.0)/ndi.gaussian_filter(img,12.0).max())
FAN*=ocean*np.clip(dsh/30.0,0,1)
SEDo=SEDo+FAN+1.6*TRb*ocean
# ---------- land ----------
LANDV={'SH':0.1,'PL':2.4,'PO':0.6,'MO':1.2,'CO':1.6,'RF':4.8,'LP':0.8,'BA':6.0,'IC':0.6,'LK':1.5}
SEDl=np.zeros((H,W),np.float32)
for c,v in LANDV.items(): SEDl[code(c)]=v
SEDl=ndi.gaussian_filter(SEDl,6.0)
SEDl*=np.exp(0.35*fbm([60,20],[1.0,0.4],21))
# foreland deeps next to the young belts
fore=np.exp(-((dConv-380)/180.0)**2)*landall*(HI<0.4)
SEDl+=3.5*fore
SEDl+=0.8*ndi.gaussian_filter((U==UI['Qa']).astype(np.float32),3)
SED=np.where(landall,SEDl,SEDo)
SED=np.maximum(SED,LORE_DEPTH)                          # lore basins (see geology/data/lore_basins.json)
SED=ndi.gaussian_filter(SED,1.5)
SED=np.clip(SED,0,16).astype(np.float32)
np.save('sediment.npy',SED)
w=np.cos(np.radians(lat))
vol=(SED*w*100).sum()   # km3 (10x10 km cells at equator)
st={'mean_land':float((SED*w)[landall].sum()/w[landall].sum()),'mean_ocean':float((SED*w)[ocean].sum()/w[ocean].sum()),'max':float(SED.max()),'vol_Mkm3':float(vol/1e6)}
masks={'Deep-sea fans (river mouths)':(FAN>2)&ocean,'Passive continental margins':ocean&~active&(dsh<250),'Active continental margins':ocean&active&(dsh<120),
       'Ocean trenches':(TRb>0.5)&ocean,'Abyssal plains (> 80 Ma)':(AGEf>80)&OMf&(FAN<0.5)&(dsh>400),'Young ocean floor (< 20 Ma)':(AGEf<20)&OMf,
       'Foreland and intracratonic basins':code('BA'),'Continental rifts':code('RF'),'Platforms':code('PL'),'Orogens':code('CO')|code('MO')|code('PO'),'Shields':code('SH')}
feat={}
for nm,m in masks.items():
    if m.sum()==0: continue
    v=SED[m]; feat[nm]={'mean':float((v*w[m]).sum()/w[m].sum()),'p10':float(np.percentile(v,10)),'p90':float(np.percentile(v,90))}
ext=[]; mm=SED.copy()
for kk in range(10):
    y_,x_=np.unravel_index(np.argmax(mm),mm.shape)
    typ=next((nm for nm,m in masks.items() if m[y_,x_]),'Basin')
    ext.append(dict(x=int(x_),y=int(y_),v=float(SED[y_,x_]),lat=float(90-(y_+0.5)/H*180),lon=float((x_+0.5)/W*360-180),typ=typ))
    yy,xx=np.ogrid[:H,:W]; mm[(yy-y_)**2+(xx-x_)**2<110**2]=-1
st['feat']=feat; st['ext']=ext; st['mouths']=len(mouths)
json.dump(st,open('sed_stats.json','w'))
print({k:v for k,v in st.items() if k not in ('feat','ext')}); [print(k,v) for k,v in feat.items()]; [print(e) for e in ext]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.imsave('sed_prev.png',SED[::2,::2],cmap='YlOrBr',vmin=0,vmax=12)
