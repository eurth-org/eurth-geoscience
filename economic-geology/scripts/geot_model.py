# Geothermal resources of Eurth (IGS SIM 2026-15), modelled on the maps of geological surveys and of the
# International Geothermal Association (IGA). Background: temperature at 3 km depth from the heat flow (SIM 2026-5),
# surface temperature and the thermal blanket of the sediments (SIM 2026-12). Fields from the volcanoes (SIM 2026-2),
# rifts and young volcanic rocks of the geologic map; hot sedimentary aquifers, hot dry rock in radiogenic granites
# (cross-reference with the uranium and thorium of SIM 2026-14b) and geopressured zones of deep basins.
# Totals are calibrated on the Earth: about 16 GW of installed electric capacity.
import numpy as np, json, cv2
exec(open('geo_model.py').read())
from scipy import ndimage as ndi
rng=np.random.default_rng(1515)
SED=np.load('sediment.npy')
HF=np.load('heatflow.npy'); HF=np.where(np.isnan(HF),np.nanmedian(HF),HF)
HF=cv2.resize(HF.astype(np.float32),(W,H),interpolation=cv2.INTER_LINEAR)
P=np.load('provinces.npy'); PDEF=json.load(open('provinces_def.json')); PI={p[0]:i+1 for i,p in enumerate(PDEF)}
LBL=json.load(open('map_labels.json')); VJ=json.load(open('volc.json'))
u=lambda *c:np.isin(U,[UI[k] for k in c])
pv=lambda *c:np.isin(P,[PI[k] for k in c])
g=lambda m,s:ndi.gaussian_filter(m.astype(np.float32),s,mode=['nearest','wrap'])
LANDF=LAND&~ICE&~u('ICE','LK')
cosl=np.cos(np.radians(lat))
NAT=np.load('nations.npy'); NATN=json.load(open('nations_oil.json'))['names']
def nation(x,y):
    k=NAT[y,x]; return NATN[k-1] if k else None
CU=json.load(open('coalu.json')); M13=json.load(open('minerals.json'))
# ---------------------------------------------------------------- temperature at 3 km
# T(z) = Ts + q z / k: conductivity 2.5 W/m/K in crystalline rocks, 2.0 in thick sedimentary cover (thermal blanket)
# review A30: the ground surface is about 1.5 C above the mean air temperature of Plate 1 (which includes the height)
import cv2 as _cv2
_TA=np.load('clim/ioaa_t.npz')['ann'].astype(np.float32)
_TA=_cv2.resize(np.nan_to_num(_TA,nan=10.0),(W,H),interpolation=_cv2.INTER_LINEAR) if _TA.shape!=(H,W) else np.nan_to_num(_TA,nan=10.0)
Ts=np.clip(_TA+1.5,-15,30).astype(np.float32)
k=np.where(SED>=3,2.0,np.where(SED>=1,2.25,2.5)).astype(np.float32)
T3=Ts+HF*3.0/k
T3=g(T3,1.5)
# ---------------------------------------------------------------- resource areas (hatched on the map)
dVolc=np.full((H,W),1e9,np.float32)
_vm=np.zeros((H,W),np.uint8)
for v in VJ['V']:
    if v['activity']!='extinct': cv2.circle(_vm,(int(round(v['x'])),int(round(v['y']))),1,1,-1)
dVolc=ndi.distance_transform_edt(_vm==0)*KM
_gm=np.zeros((H,W),np.uint8)
for d in CU['U']+CU['TH']:
    if d['type'] in ('GRN','VEN'): cv2.circle(_gm,(d['x'],d['y']),1,1,-1)
dRad=ndi.distance_transform_edt(_gm==0)*KM
EGS=LANDF&u('Mzi','Pt','Ar')&(HF>68)&(dRad<900)&(T3>110)
EGS=ndi.binary_opening(g(EGS,2)>0.5,iterations=2)
HSA=LANDF&u('Ns','Mzs','Pzs','Qa')&(SED>2.0)&(T3>90)&(T3<160)
HSA=ndi.binary_opening(g(HSA,2)>0.5,iterations=2)
GEOP=LANDF&u('Ns','Qa')&(SED>7.5)&~ICE
GEOP=ndi.binary_opening(g(GEOP,2)>0.5,iterations=1)
for M_ in (EGS,HSA,GEOP):
    l_,n_=ndi.label(M_)
    if n_:
        s_=ndi.sum(np.ones((H,W)),l_,range(1,n_+1)); M_[np.isin(l_,1+np.where(s_<60)[0])]=False
# ---------------------------------------------------------------- geothermal fields
places=[(s['x'],s['y'],s['name'].replace('- ','-')) for s in LBL['places']]
for _q in json.load(open('map_places_2026.json'))['places']:
    if not any((_q['x']-a)**2+(_q['y']-b)**2<12**2 for a,b,_ in places): places.append((_q['x'],_q['y'],_q['name']))
vnames=[(v['x'],v['y'],v['name']) for v in VJ['V'] if v.get('name')]
def nearest(lst,x,y):
    d=[(((x-a+W/2)%W-W/2)**2+(y-b)**2,nm) for a,b,nm in lst]; return min(d)
FIELDS=[]
def add(x,y,kind,cls,status=None,name=None,nat=None,lore=None,li=False):
    if not LANDF[y,x]:
        c=[(abs(dx)+abs(dy),x+dx,y+dy) for dy in range(-6,7) for dx in range(-6,7) if LANDF[y+dy,x+dx]]
        if not c: return None
        _,x,y=min(c)
    if any((x-f['x'])**2+(y-f['y'])**2<7**2 for f in FIELDS): return None
    f=dict(x=int(x),y=int(y),kind=kind,cls=cls,lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
           nation=nat or nation(x,y),T=0.0,status=status,name=name,lore=lore,li=li)
    FIELDS.append(f); return f
KIND={'VOL':'Volcanic (arc, hotspot)','RFT':'Rift and graben','FLT':'Fault-controlled, non-volcanic','SED':'Hot sedimentary aquifer'}
# 1. high enthalpy: land volcanoes and the young volcanic rocks around them
for v in sorted(VJ['V'],key=lambda v:-v['rate']):
    if v['activity']=='extinct': continue
    x,y=int(round(v['x'])),int(round(v['y']))
    ok=LANDF[max(0,y-4):y+5,max(0,x-4):x+5].any()
    if not ok or rng.random()>0.8: continue
    dx,dy=rng.integers(-4,5,2)
    add(x+int(dx),y+int(dy),'RFT' if v['setting']=='rift' else 'VOL','H')
fav=(LANDF&u('Czv')&(HF>85)).astype(np.float32)*cosl
def sample(fav,n,kind,cls,sp=20):
    f=fav.ravel().astype(np.float64); s=f.sum()
    if s<=0: return
    got=0
    for i in rng.choice(f.size,size=n*60,replace=True,p=f/s):
        y,x=divmod(int(i),W)
        if any((x-q['x'])**2+(y-q['y'])**2<sp**2 for q in FIELDS): continue
        if add(x,y,kind,cls): got+=1
        if got>=n: break
sample(fav,22,'VOL','H',22)
sample((LANDF&pv('RF')&(HF>80)).astype(np.float32)*cosl,10,'RFT','H',25)
# 2. medium enthalpy: fault-controlled systems in hot crust, and hot sedimentary aquifers
sample((LANDF&(HF>78)&(dVolc>150)&u('Czo','Mzo','Pzo','Mzi','Pt')).astype(np.float32)*cosl,24,'FLT','M',30)
sample((HSA&(T3>110)).astype(np.float32)*cosl,18,'SED','M',35)
# ---------------------------------------------------------------- lore fields (requests of the community, Dec 2026)
LORE_GEO=[(1556,575,'VOL','H','producing','Visagris','Baltica: the volcano 18 km from Visagris, a Larderello-type field'),
          (1423,1427,'VOL','H','producing','Pachetan Islet','Kíziáuke: the volcanic islet off its mainland'),
          (1553,1488,'VOL','M','producing','Plateau Islands','Kíziáuke: modest late-stage volcanism of the plateau islands'),
          (1511,1621,'VOL','H','exploration','Southern Islets','Kíziáuke: volcanoes of the southern islets'),
          (946,716,'RFT','M','exploration','Florentia Rift','Aurora: the southern territory near Florentia, 30 km from the rift axis'),
          (712,912,'FLT','M','producing','Nanzan','Esonice: Nanzan ("southern hot spring"), fault-controlled waters over a subduction zone, like the non-volcanic onsen of Japan'),
          (971,721,'RFT','M','producing','Arcadian Keys','Aurora: the Arcadian Keys, islets on the hot shoulder of the Hei Sea rift (heat flow about 120 mW/m2), fault-controlled hot water like the rift-shoulder fields of the Gulf of Suez')]
for x,y,kind,cls,st,nm,why in LORE_GEO:
    for f in list(FIELDS):                                  # a lore field replaces a model field on the same spot
        if (f['x']-x)**2+(f['y']-y)**2<10**2: FIELDS.remove(f)
    nat=None
    if 'Kíziáuke' in why: nat='Kíziáuke'
    if 'Aurora' in why: nat='Aurora'
    if 'Baltica' in why: nat='Baltica'
    if 'Esonice' in why: nat='Esonice'
    f=add(x,y,kind,cls,st,nm,nat,why)
    if f is None:                                           # islets below the model's resolution
        f=dict(x=x,y=y,kind=kind,cls=cls,lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),nation=nat,T=0.0,status=st,name=nm,lore=why,li=False)
        FIELDS.append(f)
# ---------------------------------------------------------------- attributes: temperature, status, capacity, names
used={}
for f in FIELDS:
    x,y=f['x'],f['y']
    if f['lore'] and 'Esonice' in f['lore']:                     # fixed values: no draws from the shared random stream
        f['T']=145.0; f['li']=False; used[f['name']]=1; f['pot']=(f['T']-80)**1.5; f['inst']=f['pot']*0.45; continue
    if f['cls']=='H': f['T']=float(np.clip(rng.normal(250,35),180,340))
    else: f['T']=float(np.clip(rng.normal(130,15),95,175))
    if f['lore'] and f['cls']=='M': f['T']=max(f['T'],155.0)
    if f['status'] is None:
        r=rng.random(); ph=0.62 if f['cls']=='H' else 0.35
        f['status']=('producing' if r<ph else ('exploration' if r<ph+0.3 else 'prospective')) if f['nation'] else ('prospective' if r<0.8 else 'exploration')
    f['li']=f['li'] or (f['kind'] in ('RFT','SED') and SED[y,x]>2.5 and rng.random()<0.45)
    if f['name'] is None:
        dv,vn=nearest(vnames,x,y) if vnames else (1e9,None); dp,pn=nearest(places,x,y)
        base=vn if (f['kind']=='VOL' and dv<25**2) else pn
        f['name']=base
    if f['name'] in used: used[f['name']]+=1; f['name']=f"{f['name']} {['','II','III','IV','V','VI','VII','VIII'][min(used[f['name']],7)]}"
    else: used[f['name']]=1
    pw=float(np.exp(rng.normal(0,0.6)))*(f['T']-80)**1.5
    f['pot']=pw
    f['inst']=pw*float(rng.uniform(0.25,0.6)) if f['status']=='producing' else 0.0
# calibration: installed 16 000 MWe, potential of the identified fields 120 000 MWe (both Earth-like)
ki=16000.0/sum(f['inst'] for f in FIELDS); kp=120000.0/sum(f['pot'] for f in FIELDS)
for f in FIELDS:
    f['inst']=round(f['inst']*ki/5)*5; f['pot']=max(round(f['pot']*kp/10)*10,f['inst']+10)
# ---------------------------------------------------------------- surface manifestations
MANI=[]
def put(x,y,t):
    if 0<=x<W and 0<=y<H and LANDF[y,x] and not any((x-m['x'])**2+(y-m['y'])**2<5**2 for m in MANI):
        MANI.append(dict(x=int(x),y=int(y),type=t))
for f in sorted(FIELDS,key=lambda f:-f['T']):
    if f['cls']=='H':
        put(f['x']+int(rng.integers(-9,10)),f['y']+int(rng.integers(-9,10)),'fumarole')
        if rng.random()<0.35: put(f['x']+int(rng.integers(-10,11)),f['y']+int(rng.integers(-10,11)),'mud')
gey=[f for f in FIELDS if f['cls']=='H' and f['kind']=='VOL' and f['T']>255]
for f in gey[:12]: put(f['x']+int(rng.integers(-7,8)),f['y']+int(rng.integers(-7,8)),'geyser')
hs=(LANDF&(HF>82)).astype(np.float64)*cosl
hsf=hs.ravel(); idx=rng.choice(hsf.size,size=4000,replace=True,p=hsf/hsf.sum()); nhs=0
for i in idx:
    y,x=divmod(int(i),W)
    if any((x-m['x'])**2+(y-m['y'])**2<18**2 for m in MANI if m['type']=='spring'): continue
    n0=len(MANI); put(x,y,'spring'); nhs+=len(MANI)>n0
    if nhs>=150: break
# lore hot springs (requests of the community, Dec 2026): Esonice, hot springs central to its culture, as in Japan;
# most of them in Nanzan (southern Esonice), a few along the mountain belt
for x,y in [(706,906),(716,905),(721,914),(708,919),(727,921),(698,914),(690,880),(704,858),(672,893),(737,890)]:
    c=[(abs(dx)+abs(dy),x+dx,y+dy) for dy in range(-7,8) for dx in range(-7,8) if LANDF[y+dy,x+dx]
       and not any((x+dx-m['x'])**2+(y+dy-m['y'])**2<4**2 for m in MANI)]
    if c: _,x_,y_=min(c); MANI.append(dict(x=x_,y=y_,type='spring',lore='Esonice'))
# ---------------------------------------------------------------- the record
# review E1 (25 December 2026): the fields and the manifestations are those first published, kept in
# geot_record_2026.json; only the nation of a field that is not a lore one follows today's borders. The draws above are
# used only to make a new record (IGS_NEW_RECORD=1).
import os
if (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')): pass
elif os.path.exists('geot_record_2026.json'):
    _rc=json.load(open('geot_record_2026.json')); FIELDS=_rc['FIELDS']; MANI=_rc['MANI']
    for f in FIELDS:
        if not f['lore']: f['nation']=nation(f['x'],f['y'])
else: raise SystemExit('geot_model: geot_record_2026.json is missing; set IGS_NEW_RECORD=1 to draw the fields again')
# ---------------------------------------------------------------- statistics
NS={}
for f in FIELDS:
    n=f['nation'] or 'Unattributed'; NS.setdefault(n,dict(inst=0,pot=0,prod=0,n=0)); s=NS[n]
    s['inst']+=f['inst']; s['pot']+=f['pot']; s['prod']+=f['status']=='producing'; s['n']+=1
area=lambda m:float((cosl[m]*100).sum())
ST=dict(inst=sum(f['inst'] for f in FIELDS),pot=sum(f['pot'] for f in FIELDS),nfields=len(FIELDS),
        nprod=sum(f['status']=='producing' for f in FIELDS),nations=NS,KIND=KIND,
        area=dict(egs=area(EGS),hsa=area(HSA),geop=area(GEOP),high=area(LANDF&(T3>150)),med=area(LANDF&(T3>90)&(T3<=150))),
        mani={t:sum(m['type']==t for m in MANI) for t in ('geyser','fumarole','spring','mud')},
        li=sum(f['li'] for f in FIELDS))
json.dump(dict(FIELDS=FIELDS,MANI=MANI,ST=ST),open('geothermal.json','w'),default=lambda o:o.item() if hasattr(o,'item') else str(o))
np.save('t3km.npy',T3.astype(np.float32)); np.save('geo_egs.npy',EGS); np.save('geo_hsa.npy',HSA); np.save('geo_geop.npy',GEOP)
print(len(FIELDS),'fields,',ST['nprod'],'producing; installed',round(ST['inst']),'MWe; potential',round(ST['pot']),'MWe; Li',ST['li'])
print('manifestations',ST['mani'],'areas',{k:round(v/1e3) for k,v in ST['area'].items()})
print('T3 land percentiles',np.percentile(T3[LANDF],[5,50,95]).round(0))
for n,v in sorted(NS.items(),key=lambda kv:-kv[1]['inst'])[:14]: print(f"  {n:20s} {v['inst']:7.0f} MWe  pot {v['pot']:7.0f}  prod {v['prod']}/{v['n']}")
for f in FIELDS:
    if f['lore']: print('lore',f['name'],f['nation'],f['cls'],f['status'],f['inst'],f['pot'])
