import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from classes import C,IDX
W,H=8000,4000
cls=np.load('cls0.npy').astype(np.int16); land=np.load('land.npy')
I=IDX
import sys
e4=np.load('e_final.npy')
E=np.array(Image.fromarray(ndi.gaussian_filter(e4,1.5)).resize((W,H),Image.BILINEAR)).astype(np.float32)
if len(sys.argv)>1: E=np.load(sys.argv[1])
lat=np.repeat((90-(np.arange(H)+0.5)/H*180)[:,None],W,1); alat=np.abs(lat)
ant=np.zeros((H,W),bool); ant[3150:]=True          # Antargis keeps its ice cap / tundra as drawn
new=cls.copy()
def isin(a,codes): return np.isin(a,[I[c] for c in codes])
def setw(mask,code): new[mask&land]=I[code]
# 1) tropical & subtropical highlands
setw(isin(cls,['Aw/As','Cwa'])&(E>1500)&(E<=3000)&~ant,'Cwb')
setw(isin(cls,['Aw/As','Cwa'])&(E>3000)&~ant,'Cwc')
setw(isin(cls,['Af','Am'])&(E>1800)&~ant,'Cfb')
setw(isin(cls,['Cfa'])&(E>1500)&~ant,'Cfb')
setw(isin(cls,['Csa'])&(E>1200)&(E<=2200)&~ant,'Csb')
# 2) dry-summer continental: cold-winter uplands and interiors next to the mediterranean belts
cs=isin(new,['Csa','Csb','Csc'])
rng=np.random.default_rng(5)
def nz(sc):
    z=ndi.gaussian_filter(rng.standard_normal((H//8,W//8)),sc,mode='wrap'); z=z/z.std()
    return np.array(Image.fromarray(z.astype(np.float32)).resize((W,H),Image.BILINEAR))
N1=nz(3); N2=nz(4)
near_cs=(ndi.distance_transform_edt(~cs)<(55+30*N1))&(E>600+250*N2)   # uplands/interiors within ~150-400 km
D2S={'Dfa':'Dsa','Dfb':'Dsb','Dfc':'Dsc','Dfd':'Dsd'}
for d,s in D2S.items(): setw((cls==I[d])&near_cs&~ant,s)
setw(isin(new,['Csa','Csb'])&(alat>35)&(E>1700)&(E<=2600)&~ant,'Dsb')
setw(isin(new,['Csa','Csb','Csc'])&(alat>35)&(E>2600)&~ant,'Dsc')
dsea=ndi.distance_transform_edt(land)
# 3) monsoon continental: cold, dry winters poleward of the dry-winter subtropics
cw=isin(new,['Cwa','Cwb','Cwc'])
near_cw=(ndi.distance_transform_edt(~cw)<(90+45*N2))&(dsea>12+8*N1)       # irregular, not on the coast
D2W={'Dfa':'Dwa','Dfb':'Dwb','Dfc':'Dwc','Dfd':'Dwd','Dsa':'Dwa','Dsb':'Dwb','Dsc':'Dwc','Dsd':'Dwd'}
for d,w in D2W.items(): setw((new==I[d])&near_cw&~cs&~ant,w)
# 4) subpolar oceanic coasts warmed by poleward warm currents (from the ocean-current map)
cur=np.array(Image.open('ocean_currents.png').convert('RGB')).astype(int)
warm=(cur[...,0]>200)&(cur[...,1]<60)&(cur[...,2]<60)
warm=np.array(Image.fromarray(warm.astype(np.uint8)*255).resize((W,H),Image.NEAREST))>0
dwarm=ndi.distance_transform_edt(~warm)
coastal=(dsea<35)&(dwarm<140)                                      # <175 km inland, warm current within ~700 km
setw(isin(cls,['Cfb','Dfb','Dfc'])&coastal&(alat>=50)&(alat<68)&(E<1200)&~ant,'Cfc')
setw((cls==I['Cfb'])&(alat>=57)&(E<1200)&~ant,'Cfc')
# 5) alpine tundra and summit ice outside Antargis
setw((E>4000)&(alat<50)&~isin(new,['EF'])&~ant,'ET')
setw((E>3000)&(alat>=50)&~isin(new,['EF'])&~ant,'ET')
setw((E>5800)&~ant,'EF')
# clean-up: remove speckles of the new classes (majority of neighbours)
changed=(new!=cls)&land
lab,k=ndi.label(changed); sz=ndi.sum(changed,lab,range(1,k+1)); small=np.isin(lab,1+np.where(sz<150)[0])
new[small]=cls[small]
for _ in range(2):
    m=new.copy(); m[~land]=-1
    from scipy.stats import mode
    # 5x5 majority on class boundaries only
    pad=np.pad(m,2,mode='edge')
    win=np.lib.stride_tricks.sliding_window_view(pad,(5,5))
    b=ndi.binary_dilation((ndi.generic_filter(m.astype(np.float32),np.ptp,size=3)>0)&land) if False else None
    break
np.save(sys.argv[2] if len(sys.argv)>2 else 'cls1.npy',new)
from collections import Counter
c0=Counter(cls[land].tolist()); c1=Counter(new[land].tolist())
for i,(code,name,col,g) in enumerate(C):
    if c1.get(i,0)!=c0.get(i,0): print(code,c0.get(i,0),'->',c1.get(i,0))
