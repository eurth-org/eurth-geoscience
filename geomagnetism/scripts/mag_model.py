import numpy as np, json
from scipy import ndimage as ndi
rng=np.random.default_rng(1963)
W,H=4000,2000
_sm=np.load('oceanage.npy'); _raw=np.load('oceanage_raw.npy')
_w=np.exp(-_raw/12.0)
age=ndi.zoom(_w*_raw+(1-_w)*_sm,4,order=1)[:H,:W]
om=ndi.zoom(np.load('oceanmask.npy').astype(np.uint8),4,order=0)[:H,:W].astype(bool)
# ---------- synthetic Eurthian geomagnetic polarity time scale (IGPTS) ----------
# fixed recent epochs (named), then random reversals, superchron and quiet zone
iv=[(0.00,0.78,1,'Kawamura normal chron'),(0.78,0.99,-1,''),(0.99,1.07,1,'Ricci subchron'),(1.07,1.78,-1,''),
    (1.78,1.95,1,'Okada subchron'),(1.95,2.58,-1,''),(2.58,3.03,1,''),(3.03,3.11,-1,''),(3.11,3.58,1,''),
    (3.58,4.19,-1,''),(4.19,4.48,1,''),(4.48,4.80,-1,''),(4.80,5.23,1,'')]
EPOCHS=[('Kawamura','Normal',0.00,0.78),('Bellini','Reversed',0.78,2.58),('Sakamoto','Normal',2.58,3.58),('Esposito','Reversed',3.58,5.23)]
t=5.23; pol=-1
while t<84:
    d=rng.exponential(0.32 if t<40 else 0.45); iv.append((t,min(t+d,84),pol,'')); t+=d; pol=-pol
iv.append((84,121,1,'Ionian Normal Superchron'))
t=121; pol=-1
while t<200:
    d=rng.exponential(0.40); iv.append((t,min(t+d,200),pol,'')); t+=d; pol=-pol
edges=np.array([a for a,b,p,n in iv]+[200]); pols=np.array([p for a,b,p,n in iv])
json.dump(dict(iv=[(float(a),float(b),int(p)) for a,b,p,n in iv],epochs=EPOCHS),open('igpts.json','w'))
nrev=lambda a,b:int(((edges>a)&(edges<b)).sum())
print('reversals 0-84:',nrev(0,84),' 121-160:',nrev(121,160))
# ---------- anomaly field ----------
idx=np.clip(np.searchsorted(edges,age,side='right')-1,0,len(pols)-1)
p=pols[idx].astype(float)
amp=300*(0.35+0.65*np.exp(-age/40))
amp=np.where(age<0.78,amp*1.5,amp)                       # strong central anomaly
amp=np.where(age>160,amp*0.3,amp)                        # Jurassic-type quiet zone
mag=p*amp
mag=ndi.gaussian_filter(mag,1.1,mode=('nearest','wrap'))
# continental / non-oceanic crust: long-wavelength crustal field
n1=ndi.gaussian_filter(rng.normal(0,1,(H,W)),28,mode='wrap'); n1/=n1.std()
n2=ndi.gaussian_filter(rng.normal(0,1,(H,W)),5,mode='wrap'); n2/=n2.std()
cont=55*n1+25*n2
blend=ndi.gaussian_filter(om.astype(float),2.0,mode=('nearest','wrap'))   # second check: continuous at the date line
mag=blend*mag+(1-blend)*cont
mag=mag.astype(np.float32)
np.save('maganom.npy',mag)
print('nT range',float(mag.min()),float(mag.max()),'ocean |mean|',float(np.abs(mag[om]).mean()))
