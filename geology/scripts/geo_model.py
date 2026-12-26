# Geological map model for Eurth: surface lithology and age of rocks (4000x2000 grid)
import numpy as np, json, cv2
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from scipy import ndimage as ndi
from PIL import Image
D=json.load(open('volc.json'))
rng=np.random.default_rng(42)
AGE=np.load('oceanage.npy'); OMK=np.load('oceanmask.npy')
gh,gw=AGE.shape; S=W//gw
# 26 December 2026: zoom() ends both ways at the date line, so the age of the floor stepped there (a boundary of the geologic
# provinces along it); within 40 cells of the line it goes over into the field that is interpolated across it
_dl=np.clip(1-(np.minimum(np.arange(W),W-1-np.arange(W))/40.0),0,1).astype(np.float32)[None,:]
def _zoom(A):
    A=A.astype(np.float32); z=ndi.zoom(A,S,order=1)[:H,:W]; q=np.concatenate([A[:,-4:],A,A[:,:4]],1)
    y=cv2.resize(q,(W+8*S,H),interpolation=cv2.INTER_LINEAR)[:,4*S:4*S+W]; return z*(1-_dl)+y*_dl
AGEf=_zoom(np.nan_to_num(AGE,nan=0)); OMf=ndi.gaussian_filter(_zoom(OMK),2.0,mode=('nearest','wrap'))>0.5
LAND=landm.copy(); ICE=ice.copy()
KM=10.0
lat=np.repeat((90-(np.arange(H)+0.5)/H*180)[:,None],W,1); alat=np.abs(lat)
def fbm(scales,amps,seed=0):
    r=np.random.default_rng(seed); o=np.zeros((H,W),np.float32)
    for s,a in zip(scales,amps):
        n=r.standard_normal((H//s+3,W//s+3)).astype(np.float32)
        f=cv2.resize(n,(W+3*s,H+3*s),interpolation=cv2.INTER_CUBIC)[:H]
        # review C: the field is made continuous across the date line: over the first 3 cells of each scale the
        # west edge fades into the continuation of the east edge (the rest of the map is unchanged)
        k=min(3*s,W//4); w=((np.arange(k)+0.5)/k).astype(np.float32)[None,:]
        g=f[:,:W].copy(); g[:,:k]=(1-w)*f[:,W:W+k]+w*g[:,:k]
        o+=a*g
    return o
# ---- elevation levels (from the latest topography, 8000 -> 4000) ----
lv8=np.load('clim/lv_new.npy'); LV=lv8.reshape(H,2,W,2).max(axis=(1,3)).astype(np.int16)   # 1:0-50 2:50-500 3:500-2000 4:2000-4000 5:4000+
# ---- rivers (major) ----
riv8=np.load('geo_rivers8.npy'); RIV=riv8.reshape(H,2,W,2).any(axis=(1,3))
# ---- climate ----
c8=np.load('clim/cls3.npy'); CL=c8[::2,::2]
import sys; sys.path.insert(0,'clim'); from classes import C as KC
kidx={k[0]:i for i,k in enumerate(KC)}
# ---- plate boundaries rasterised by kind ----
def runs(cls_,minlen=22):
    c=list(cls_); changed=True
    while changed:
        changed=False; i=0; R=[]
        while i<len(c):
            j=i
            while j<len(c) and c[j]==c[i]: j+=1
            R.append([i,j,c[i]]); i=j
        for k,(i,j,v) in enumerate(R):
            if j-i<minlen and len(R)>1:
                nb_=R[k-1][2] if k>0 else R[k+1][2]
                if 0<k<len(R)-1 and (R[k+1][1]-R[k+1][0])>(R[k-1][1]-R[k-1][0]): nb_=R[k+1][2]
                for q in range(i,j): c[q]=nb_
                changed=True; break
    R=[];i=0
    while i<len(c):
        j=i
        while j<len(c) and c[j]==c[i]: j+=1
        R.append((i,j,c[i])); i=j
    return R
BM={k:np.zeros((H,W),np.uint8) for k in 'DCKT'}
for s in out:
    if s['L']<40: continue
    p=s['p']
    for i,j,c in runs(s['cls']):
        seg=p[i:min(j+1,len(p))]
        if len(seg)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        kind='K' if (c=='C' and ca>0.42 and cb>0.42) else c
        if kind not in BM: continue
        cv2.polylines(BM[kind],[np.round(seg).astype(np.int32).reshape(-1,1,2)],False,1,2)
for r_ in D['IRIFT']:
    pp=np.array(r_['pts']); cv2.polylines(BM['D'],[np.round(pp).astype(np.int32).reshape(-1,1,2)],False,1,2)
def dist(m):                                                    # across the date line (26 December 2026: the belts stopped at it)
    q=W//4; return ndi.distance_transform_edt(np.concatenate([m[:,-q:],m,m[:,:q]],1)==0)[:,q:q+W]*KM
dD=dist(BM['D']); dC=dist(BM['C']); dK=dist(BM['K']); dT=dist(BM['T'])
dConv=np.minimum(dC,dK); dAny=np.minimum.reduce([dD,dC,dK,dT])
# volcano proximity
def vdist(pred):
    m=np.zeros((H,W),np.uint8)
    for v in D['V']:
        if pred(v): cv2.circle(m,(int(round(v['x'])),int(round(v['y']))),1,1,-1)
    return dist(m)
dArc=vdist(lambda v:v['setting']=='arc')
dRiftV=vdist(lambda v:v['setting'] in ('rift','leaky','caldera','plateau','intraplate'))
dHot=np.full((H,W),1e9,np.float32)
for h_ in D['HOT']:
    m=np.zeros((H,W),np.uint8)
    pts=np.array([[q[1],q[2]] for q in h_['track'] if q[0]<=40])
    cv2.polylines(m,[np.round(pts).astype(np.int32).reshape(-1,1,2)],False,1,3)
    dHot=np.minimum(dHot,dist(m))
LIPm=np.zeros((H,W),np.uint8)
for l in (D['LIP'] if isinstance(D['LIP'],list) else [D['LIP']]):
    cv2.fillPoly(LIPm,[np.round(np.array(l['poly'])).astype(np.int32).reshape(-1,1,2)],1)
dCoast=ndi.distance_transform_edt(LAND|ICE)*KM
dRiv=dist(RIV.astype(np.uint8))
n1=fbm([50,20],[1.0,0.35],1); n2=fbm([70,28],[1.0,0.35],2); n3=fbm([30,12],[1.0,0.4],3); n4=fbm([120,45],[1.0,0.35],4)
# ---------------- units ----------------
U_DEF=[  # code, name, colour, group
 ('OQ','Oceanic crust, Quaternary (0–2.6 Ma)','#f9f97f','ocean'),
 ('ON','Oceanic crust, Neogene (2.6–23 Ma)','#ffe619','ocean'),
 ('OPg','Oceanic crust, Paleogene (23–66 Ma)','#fda75f','ocean'),
 ('OK','Oceanic crust, Cretaceous (66–145 Ma)','#8ccd57','ocean'),
 ('OJ','Oceanic crust, Jurassic (145–201 Ma)','#34b2c9','ocean'),
 ('Ms','Continental-margin sediments (submerged)','#e3ddcc','ocean'),
 ('Qa','Alluvial, deltaic and coastal deposits','#fff4b8','sed'),
 ('Qe','Aeolian sand and desert deposits','#f6dc8a','sed'),
 ('Qg','Glacial and periglacial deposits','#c9dfe2','sed'),
 ('Ns','Cenozoic sedimentary rocks (foreland and rift basins)','#ffd24d','sed'),
 ('Mzs','Mesozoic sedimentary rocks (platform cover)','#7fcbb2','sed'),
 ('Pzs','Paleozoic sedimentary rocks (platform cover)','#9fbf8f','sed'),
 ('Czv','Cenozoic volcanic rocks (arcs, rifts, volcanic fields)','#e8604c','ign'),
 ('Mzb','Flood basalts and volcanic plateaus (Mesozoic–Cenozoic)','#a8443a','ign'),
 ('Mzi','Mesozoic–Cenozoic granitic intrusions (batholiths)','#d9466f','ign'),
 ('Czo','Cenozoic fold-and-thrust belts (deformed sedimentary rocks)','#f5b870','met'),
 ('Mzo','Mesozoic orogenic belts (metamorphic and sedimentary)','#b7d77a','met'),
 ('Pzo','Paleozoic orogenic belts (metamorphic rocks)','#7fa89f','met'),
 ('Pt','Proterozoic crystalline basement','#f6b8c6','bsm'),
 ('Ar','Archean crystalline basement (cratonic cores)','#d65d97','bsm'),
 ('ICE','Ice sheets and ice caps','#ffffff','ice'),
 ('LK','Lakes','#bfe4f6','ice'),
]
UI={u[0]:i+1 for i,u in enumerate(U_DEF)}
U=np.zeros((H,W),np.uint8)
L=LAND
def put(code,m): U[m]=UI[code]
# --- ocean ---
oc=~(LAND|ICE)
age=AGEf
put('Ms',oc)
oo=oc&OMf
put('OJ',oo&(age>145)); put('OK',oo&(age>66)&(age<=145))
put('OPg',oo&(age>23)&(age<=66)); put('ON',oo&(age>2.6)&(age<=23)); put('OQ',oo&(age<=2.6))
# --- continents: smoothed relief indices (provinces are regional, ~50-100 km) ---
HI=ndi.gaussian_filter((LV>=3).astype(np.float32),4.0)      # share of land above 500 m
LO=ndi.gaussian_filter((LV<=1).astype(np.float32),3.0)      # share of land below 50 m
put('Pt',L)
put('Ar',L&(dAny>1500+400*n4)&(n4>0.1)&(HI<0.55))
plat=L&(HI<0.3)&(dAny>650+250*n2)&(n4>-0.6)
put('Pzs',plat&(dAny>1450+300*n4)&(n2>-0.3))
put('Mzs',plat&(dAny<=1450+300*n4)&(n2>-0.45))
# inactive mountain belts far from active convergence
put('Pzo',L&(HI>0.5)&(dConv>1150+250*n4)&(n3>-0.5))
put('Mzo',L&(HI>0.32)&(dConv>650+150*n4)&(dConv<=1150+250*n4))
# active-margin belts
belt=L&(dConv<=650+150*n4)
put('Czo',belt&(HI>0.35))
put('Ns',belt&(HI<=0.35)&(dConv>100))
put('Mzi',belt&(HI>0.45)&(dConv>130)&(dConv<500)&(n1>0.55))
put('Mzi',L&(HI>0.5)&(dConv>650)&(dConv<1500)&(n1>1.05))
# rifts
put('Ns',L&(dD<150+50*n2))
# volcanic rocks
put('Czv',L&(dArc<70+25*n1))
put('Czv',L&(dRiftV<100+30*n1))
put('Czv',L&(dD<60+25*n1)&(n2>0.2))
put('Mzb',L&((dHot<120+40*n2)|(LIPm>0)))
# lore basins (reported oil reserves): Cenozoic basin fill in the core, Mesozoic platform cover around it
exec(open('lore_basins.py').read())
put('Mzs',L&LORE_RING); put('Ns',L&LORE_CORE)
# Quaternary cover
put('Qa',L&(LO>0.55)&((dRiv<45+20*n1)|(dCoast<35+20*n2)))
desert=np.isin(CL,[kidx['BWh'],kidx['BWk']])
put('Qe',L&ndi.binary_opening(desert,iterations=3)&(HI<0.35)&(n2>-0.4))
# review A24: glacial and periglacial deposits where the last ice age's ice stood (Plate 11) and on its periglacial fringe,
# not poleward of a fixed latitude
_LG=cv2.resize(np.load('clim/ioaa_lgm.npz')['ice'].astype(np.uint8),(W,H),interpolation=cv2.INTER_NEAREST)>0
_LGF=cv2.dilate(_LG.astype(np.uint8),np.ones((31,31),np.uint8))>0
put('Qg',L&(_LGF|(alat>64))&(HI<0.3)&(n4>-0.3)&~desert)
put('ICE',ICE)
put('ICE',L&(CL==kidx['EF']))
# clean speckles: majority filter on land units
lab=U.copy()
for _ in range(2):
    m=ndi.generic_filter(lab.astype(np.float32),lambda v:np.bincount(v.astype(int)).argmax(),size=3) if False else None
# fast mode filter via one-hot box counts
K=len(U_DEF)+1
best=np.zeros((H,W),np.float32); arg=U.copy()
for k in range(1,K):
    c=cv2.boxFilter((U==k).astype(np.float32),-1,(7,7),normalize=False)
    upd=c>best; best[upd]=c[upd]; arg[upd]=k
land_any=LAND|ICE
U=np.where(land_any,arg,U)
U[ICE]=UI['ICE']
_lab,_n=ndi.label(~(LAND|ICE))
_sz=ndi.sum(np.ones((H,W)),_lab,range(1,_n+1))
LAKE=np.isin(_lab,1+np.where(_sz<20000)[0])&(LV>=1)
U[LAKE]=UI['LK']
np.save('geounits.npy',U); json.dump(U_DEF,open('geounits.json','w'))
from collections import Counter
cnt=Counter(U[land_any].tolist()); tot=land_any.sum()
for k,v in sorted(cnt.items(),key=lambda kv:-kv[1]): print(U_DEF[k-1][0],round(100*v/tot,1))
pal=np.array([[255,255,255]]+[[int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)] for _,_,c,_ in U_DEF],np.uint8)
Image.fromarray(pal[U]).save('geo_preview.png')

w=np.cos(np.radians(90-(np.arange(H)+0.5)/H*180))[:,None]*np.ones((1,W))
landu=np.isin(U,[i+1 for i,u in enumerate(U_DEF) if u[3]!='ocean'])
tl=(w*landu).sum(); ta=w.sum(); st={}
for i,u in enumerate(U_DEF):
    a=(w*(U==i+1)).sum(); st[u[0]]={'pland':100*a/tl if u[3]!='ocean' else None,'pall':100*a/ta}
json.dump(st,open('geo_stats.json','w'))
