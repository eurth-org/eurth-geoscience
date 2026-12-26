# Geologic provinces of Eurth, derived from the geologic map model
import numpy as np, json, cv2
exec(open('geo_model.py').read())
from scipy import ndimage as ndi
P_DEF=[ # code, name, colour, kind
 ('SH','Shield (exposed Precambrian basement)','#e7a1c4','land'),
 ('PL','Platform (sedimentary cover on stable craton)','#c9b06e','land'),
 ('PO','Paleozoic orogen','#8fa4c9','land'),
 ('MO','Mesozoic orogen','#b5d47a','land'),
 ('CO','Cenozoic orogen and active margin','#f4a26a','land'),
 ('RF','Continental rift','#f2d43c','land'),
 ('LP','Large igneous province','#b8433e','land'),
 ('BA','Intracratonic and foreland basin','#f3e4b0','land'),
 ('IC','Ice sheet','#ffffff','land'),
 ('LK','Lakes','#bfe4f6','land'),
 ('CM','Continental margin (extended crust)','#d5dce1','ocean'),
 ('RC','Mid-ocean ridge crest (< 10 Ma)','#fbd0c8','ocean'),
 ('YB','Young ocean basin (10–40 Ma)','#d4e6f4','ocean'),
 ('MB','Mature ocean basin (40–100 Ma)','#a9cde8','ocean'),
 ('OB','Old ocean basin (> 100 Ma)','#7fb2d9','ocean'),
]
PI={p[0]:i+1 for i,p in enumerate(P_DEF)}
u=lambda c:U==UI[c]
P=np.zeros((H,W),np.uint8)
def pp(code,m): P[m]=PI[code]
# ocean
oc=~(LAND|ICE)
LAKE=U==UI['LK']; oc=oc&~LAKE
pp('CM',oc); oo=oc&OMf
pp('OB',oo&(AGEf>100)); pp('MB',oo&(AGEf>40)&(AGEf<=100)); pp('YB',oo&(AGEf>10)&(AGEf<=40)); pp('RC',oo&(AGEf<=10))
# land: from units, then context for surficial cover
L_=LAND|ICE
pp('SH',L_&(u('Pt')|u('Ar')))
pp('PL',L_&(u('Pzs')|u('Mzs')))
pp('PO',L_&u('Pzo'))
pp('MO',L_&u('Mzo'))
pp('CO',L_&(u('Czo')|u('Czv')|u('Mzi')))
pp('BA',L_&u('Ns')&(dConv<=750))
pp('RF',L_&u('Ns')&(dD<200))
pp('LP',L_&u('Mzb'))
cover=L_&(u('Qa')|u('Qe')|u('Qg')|(u('Ns')&(dConv>750)&(dD>=200)))
pp('PL',cover&(dConv>750)&(dD>=200)); pp('BA',cover&(dConv<=750)); pp('RF',cover&(dD<200))
pp('IC',ICE|(L_&u('ICE')))
# regionalise: large mode filter on land (provinces are hundreds of km across)
# 26 December 2026: the window goes round the globe (it stopped at the date line and left a boundary there) and is a Gaussian of
# the same spread as the square one, which left edges along the rows and columns
def modef(A,mask,k):
    pad=2*k; sg=k/np.sqrt(12.0)
    best=np.zeros(A.shape,np.float32); arg=A.copy()
    for c in range(1,len(P_DEF)+1):
        cnt=np.pad(((A==c)&mask).astype(np.float32),((0,0),(pad,pad)),mode='wrap')
        cnt=cv2.GaussianBlur(cnt,(0,0),sg)[:,pad:-pad]
        upd=cnt>best; best[upd]=cnt[upd]; arg[upd]=c
    return np.where(mask,arg,A)
landP=L_&(P!=PI['IC'])
for k in (45,35,25,15): P=modef(P,landP,k)
P[L_&LORE_CORE&~ICE]=PI['BA']; P[L_&LORE_RING&~ICE&np.isin(P,[PI['SH']])]=PI['PL']     # lore basins
P[ICE|(L_&u('ICE'))]=PI['IC']
P=modef(P,oc,9)
P[LAKE]=PI['LK']
# merge tiny land fragments into neighbours
for c in range(1,len(P_DEF)+1):
    lab,n=ndi.label((P==c)&L_)
    if n==0: continue
    sz=ndi.sum(np.ones_like(lab),lab,range(1,n+1))
    small=np.isin(lab,1+np.where(sz<700)[0])
    P[small]=0
hole=(P==0)&L_
if hole.any():
    _,(iy,ix)=ndi.distance_transform_edt(hole|~L_ ,return_indices=True) if False else ndi.distance_transform_edt(hole,return_indices=True)
    P[hole]=P[iy,ix][hole]
# ---- named provinces (land only, large components) ----
TYPEN={'SH':'Shield','PL':'Platform','PO':'Paleozoic Belt','MO':'Mesozoic Belt','CO':'Cordillera','RF':'Rift','LP':'Traps','BA':'Basin'}
# F67: the names and numbers of the 40 provinces are a record (prov_names_2026.json, those published on 26 December 2026): a
# province takes them where it holds the recorded one's inner point; IGS_NEW_RECORD=1 names them anew
import os
REC=[]; MATCH={}
if os.environ.get('IGS_NEW_RECORD','0') in ('','0'):
    if not os.path.exists('prov_names_2026.json'): raise SystemExit('prov_model: prov_names_2026.json is missing; set IGS_NEW_RECORD=1 to name the provinces again')
    REC=json.load(open('prov_names_2026.json'))
w=np.cos(np.radians(lat))*(10*10)      # km2 per cell (10 km cells at the equator)
prov=[]
for code,tn in TYPEN.items():
    lab,n=ndi.label(P==PI[code],structure=np.ones((3,3)))
    if n==0: continue
    area=ndi.sum(w,lab,range(1,n+1))
    for q in np.argsort(-area):
        if area[q]<4.0e5: break
        m=lab==q+1
        pl=np.bincount(F[m]).argmax(); dd=ndi.distance_transform_edt(m); y_,x_=np.unravel_index(dd.argmax(),dd.shape)
        _in=[r for r in REC if r['code']==code and m[int(r['y']),int(r['x'])]]
        if _in: MATCH[(int(x_),int(y_))]=max(_in,key=lambda r:r['area'])
        prov.append(dict(code=code,plate=NAMES[pl].replace(' Plate',''),area=float(area[q]),x=int(x_),y=int(y_),cx=float(np.mean(np.nonzero(m)[1])),cy=float(np.mean(np.nonzero(m)[0])),tn=tn))
# qualifiers for duplicates
from collections import defaultdict
grp=defaultdict(list)
for p_ in prov: grp[(p_['plate'],p_['code'])].append(p_)
for (pl,c),L in grp.items():
    if len(L)==1: L[0]['name']=f"{pl} {L[0]['tn']}"; continue
    mx=np.mean([q['cx'] for q in L]); my=np.mean([q['cy'] for q in L])
    for q in L:
        dx=q['cx']-mx; dy=q['cy']-my
        d='North' if abs(dy)>=abs(dx) and dy<0 else 'South' if abs(dy)>=abs(dx) else 'East' if dx>0 else 'West'
        q['name']=f"{d} {pl} {q['tn']}"
    seen=defaultdict(list)
    for q in L: seen[q['name']].append(q)
    for nm,QQ in seen.items():
        if len(QQ)>1:
            for q in QQ:
                dx=q['cx']-mx; dy=q['cy']-my
                q['name']=f"{'North' if dy<0 else 'South'}-{'East' if dx>0 else 'West'}ern {pl} {q['tn']}"
for q in prov:
    if (q['x'],q['y']) in MATCH: q['name']=MATCH[(q['x'],q['y'])]['name']; q['rec']=MATCH[(q['x'],q['y'])]['n']
prov=sorted(prov,key=lambda q:(0 if 'rec' in q else 1,-q['area']))[:40]
cnt=defaultdict(list)
for q in prov: cnt[q['name']].append(q)
ROM=['I','II','III','IV','V']
for nm,QQ in cnt.items():
    if len(QQ)>1:
        _r=any('rec' in q for q in QQ)
        for i,q in enumerate(sorted([q for q in QQ if 'rec' not in q],key=lambda q:-q['area'])): q['name']=nm+' '+ROM[i+_r]
_free=[k for k in range(1,len(prov)+1) if k not in {q.get('rec') for q in prov}]
for i,q in enumerate(sorted(prov,key=lambda q:(q['y']//400,q['x']))): q['n']=q['rec'] if q.get('rec',99)<=len(prov) else (_free.pop(0) if REC else i+1)
for q in prov: q.pop('rec',None)
prov=sorted(prov,key=lambda q:q['n'])
np.save('provinces.npy',P); json.dump(P_DEF,open('provinces_def.json','w')); json.dump(prov,open('provinces_named.json','w'))
wa=np.cos(np.radians(lat)); st={}
for i,p_ in enumerate(P_DEF):
    st[p_[0]]=100*(wa*(P==i+1)).sum()/wa.sum()
json.dump(st,open('prov_stats.json','w'))
print(len(prov)); [print(q['n'],q['name'],round(q['area']/1e6,2)) for q in prov]
pal=np.array([[255,255,255]]+[[int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)] for _,_,c,_ in P_DEF],np.uint8)
from PIL import Image
Image.fromarray(pal[P]).resize((2000,1000),Image.NEAREST).save('prov_prev_s.png')
