# Coal, uranium and thorium of Eurth (IGS SIM 2026-14b).
# Coal basins and their rank come from the geologic map (age of the sedimentary cover), the sediment thickness
# (burial depth) and the geologic provinces; uranium and thorium deposits from the deposit models of the IAEA
# (Red Book) and the thorium occurrences of SIM 2026-13 (heavy-mineral sands, carbonatites).
# Totals are calibrated on the Earth: coal proved reserves 1 074 Gt (about 70% hard coal), identified uranium
# resources 6.08 Mt U below 130 USD/kg, thorium resources about 6.4 Mt Th.
import numpy as np, json, cv2, os
exec(open('geo_model.py').read())
from scipy import ndimage as ndi
rng=np.random.default_rng(1402)
SED=np.load('sediment.npy')
P=np.load('provinces.npy'); PDEF=json.load(open('provinces_def.json')); PI={p[0]:i+1 for i,p in enumerate(PDEF)}
LBL=json.load(open('map_labels.json'))
u=lambda *c:np.isin(U,[UI[k] for k in c])
pv=lambda *c:np.isin(P,[PI[k] for k in c])
g=lambda m,s:ndi.gaussian_filter(m.astype(np.float32),s,mode=['nearest','wrap'])
LANDF=LAND&~ICE&~u('ICE','LK')
cosl=np.cos(np.radians(lat))
NAT=np.load('nations.npy'); NATN=json.load(open('nations_oil.json'))['names']
def nation(x,y):
    k=NAT[y,x]; return NATN[k-1] if k else None
NI=lambda n:NATN.index(n)+1
M13=json.load(open('minerals.json'))
FRESH=os.environ.get('IGS_NEW_RECORD','0') not in ('','0')       # review Z12: IGS_NEW_RECORD=0 is not a new record
# ---------------------------------------------------------------- coal-bearing basins
# Coal formed in swamps of the past: Paleozoic platform cover (Carboniferous-Permian coal measures), Mesozoic cover and
# Cenozoic foreland and rift basins, where the cover is thick enough to have buried and kept the seams but not so deep
# that they cannot be mined. Coal swamps were patchy: a noise field picks the basins.
sw=fbm([140,55],[1.0,0.4],77)
host=LANDF&u('Pzs','Mzs','Ns')&(SED>0.6)&(SED<9)
fav=host*(0.55+0.45*(pv('BA','PL')|pv('CO')&u('Ns')))*np.clip(sw+0.25,0,None)
COAL=g(fav,3)>0.42
# foothills of old fold belts: thrust-folded coal measures (anthracite), like the Appalachians or Donbas
near_orog=ndi.distance_transform_edt(~u('Pzo','Mzo','Czo'))<45
COAL|=g(LANDF&u('Pzs','Mzs')&near_orog&(sw>0.15),3)>0.5
# lore basins (requests of the community, Dec 2026), on sedimentary cover only
LORE_COAL=[('Poja',(1517,455),32,'foreland basin of its Cenozoic fold belt (Donbas / Ruhr type)'),
           ('Tagmatium',None,0,'Siberian-type basins (Kuznetsk type) on its sedimentary cover'),
           ('Aurora',(926,668),15,'Sequoyah basin, interior of the plate'),
           ('Aurora',(913,684),14,'northern Cashari mountains: coal measures folded into the Mesozoic belt (Appalachian type)'),
           ('Garindina',(1396,295),18,'front of the Black Mountains: coal measures folded into the Mesozoic belt of the mountains and in its foreland (Appalachian / Ruhr type)')]
for nm,c,r,why in LORE_COAL:
    m=(NAT==NI(nm))&LANDF&(u('Pzs','Mzs','Ns','Qa')&(SED>0.4)|(u('Mzo','Czo')&('mountains' in why)))
    if c is not None and nm=='Garindina':                         # irregular outline (noise from geo_model)
        _yy,_xx=np.mgrid[0:H,0:W]; m&=np.hypot(_xx-c[0],_yy-c[1])*(1+0.3*n2)<r
    elif c is not None:
        d=np.zeros((H,W),bool); cv2.circle(d.view(np.uint8),c,r,1,-1); m&=d.view(bool)
    else:
        m&=(sw>-0.1)
    COAL|=m
COAL=ndi.binary_opening(COAL,iterations=2)
lab,nb=ndi.label(COAL,structure=np.ones((3,3)))
sz=ndi.sum(np.ones((H,W)),lab,range(1,nb+1))
keep=np.where(sz>=60)[0]+1
COAL=np.isin(lab,keep); lab=np.where(COAL,lab,0)
# a lore coalfield that the mask joins to a larger basin of a neighbour is kept apart as the nation's own coalfield
for nm,c,r,why in LORE_COAL:
    if c is None or nm not in ('Garindina',): continue
    d=np.zeros((H,W),np.uint8); cv2.circle(d,c,r,1,-1)
    part=(lab>0)&(NAT==NI(nm))&(d>0)
    if part.sum()<60: continue
    k0=np.bincount(lab[part]).argmax()
    if part.sum()<0.4*(lab==k0).sum():
        nk=int(lab.max())+1; lab[part]=nk; keep=np.append(keep,nk)
# rank: older and deeper is higher rank
RANK=np.zeros((H,W),np.uint8)                      # 1 lignite, 2 sub-bituminous, 3 bituminous, 4 anthracite
RANK[COAL&u('Ns','Qa')]=np.where(SED[COAL&u('Ns','Qa')]<2.5,1,2)
RANK[COAL&u('Mzs')]=np.where(SED[COAL&u('Mzs')]<2.0,2,3)
RANK[COAL&u('Pzs')]=3
RANK[COAL&u('Pzs','Mzs')&near_orog&(SED>2.5)]=4
RANK[COAL&u('Pzs')&(SED>5.5)]=4
RANK[COAL&u('Mzo','Pzo')]=3                                    # coal measures folded into mountain belts
RANK[COAL&u('Czo')]=np.where(SED[COAL&u('Czo')]>4,3,2)        # review P5: young coal folded in Cenozoic belts is mostly sub-bituminous to bituminous
RANK=np.where(COAL,np.maximum(RANK,1),0).astype(np.uint8)
# the owner, 24 December 2026 (review C2, path B): Poja's coal basins are those first published on 18 December, the
# Zelemkhovo Coal Basin and the Gorlenje Coalfield, whose outlines and ranks the geology of later runs no longer gives
# (its lore circle now lies mostly on the Cenozoic fold belt). They are a record (coal_poja_2026.npz), read off the
# overlays published on 18 and 19 December, with the areas of the basins as published; they take the place of the
# model's coal in Poja, before the peat, which stays clear of them (review D4)
if os.path.exists('coal_poja_2026.npz'):
    _z=np.load('coal_poja_2026.npz'); _x0,_y0=int(_z['x0']),int(_z['y0']); _r=_z['rank']
    _P=(NAT==NI('Poja')); RANK[_P]=0; _sl=(slice(_y0,_y0+_r.shape[0]),slice(_x0,_x0+_r.shape[1]))
    _m=(_r>0)&(_P&LANDF)[_sl]; _w=RANK[_sl]; _w[_m]=_r[_m]
    if (_m.sum()<(_r>0).sum()): print('coal_model: warning, %d cells of the Poja record are not on its land today' % ((_r>0).sum()-_m.sum()))
    COAL=RANK>0
elif not FRESH:
    raise SystemExit('coal_model: coal_poja_2026.npz is missing (review C2); set IGS_NEW_RECORD=1 to draw Poja from the model')
# review Z2: the outlines and ranks of all the basins are a record as their figures are (coal_rank_2026.npy, those published
# on 26 December 2026, Poja's among them), so the overlay does not follow small changes of the geology
if not FRESH:
    if not os.path.exists('coal_rank_2026.npy'): raise SystemExit('coal_model: coal_rank_2026.npy is missing (review Z2); set IGS_NEW_RECORD=1 to draw the basins from the model')
    RANK=np.load('coal_rank_2026.npy').astype(np.uint8); COAL=RANK>0
# climate of Plates 1 and 2 (review A27, A28: the rules read the climate, not the latitude)
_AI=cv2.resize(np.nan_to_num(np.load('clim/ioaa_prec.npz')['ai'].astype(np.float32),nan=1.0),(W,H),interpolation=cv2.INTER_LINEAR)
_TA=cv2.resize(np.nan_to_num(np.load('clim/ioaa_t.npz')['ann'].astype(np.float32),nan=10.0),(W,H),interpolation=cv2.INTER_LINEAR)
# peat: wet, flat, young lowlands: cool and humid (boreal mires) or very wet and hot (tropical peat swamps); shown, not counted
LO=ndi.gaussian_filter((LV<=1).astype(np.float32),3.0)
PEAT=LANDF&u('Qa','Qg')&(((_AI>1.0+0.25*n2)&(_TA<6))|((_AI>1.8+0.25*n2)&(_TA>23)))&(LO>0.6)&(n3>0.05)&~COAL
PEAT=ndi.binary_opening(g(PEAT,2)>0.5,iterations=2)
_l,_n=ndi.label(PEAT)
if _n:
    _s=ndi.sum(np.ones((H,W)),_l,range(1,_n+1)); PEAT[np.isin(_l,1+np.where(_s<80)[0])]=False
# ---------------------------------------------------------------- basins: names, reserves
places=[(s['x'],s['y'],s['name'].replace('- ','-')) for s in LBL['places']]
_known=list(LBL['places'])
for _q in json.load(open('map_places_2026.json'))['places']:
    if any((_q['x']-k['x'])**2+(_q['y']-k['y'])**2<12**2 for k in _known): continue
    if _q['name'] in ('Mountai','Mouniuins','Black'): continue          # pieces of the label "Black Mountains" (OCR), not towns
    places.append((_q['x'],_q['y'],_q['name']))
def nearest(lst,x,y):
    d=[(((x-a+W/2)%W-W/2)**2+(y-b)**2,nm) for a,b,nm in lst]; return min(d)
RN={1:'Lignite',2:'Sub-bituminous',3:'Bituminous',4:'Anthracite'}
DENS={1:0.55,2:0.85,3:1.25,4:1.1}                     # relative tonnes in place per km2 by rank (seam thickness, density)
BAS=[]; used={}
for k in keep:
    m=lab==k; ys,xs=np.nonzero(m)
    area=float((cosl[m]*100).sum())
    cy,cx=int(np.median(ys)),int(np.median(xs))
    if not m[cy,cx]: i=np.argmin((ys-cy)**2+(xs-cx)**2); cy,cx=int(ys[i]),int(xs[i])
    rk=np.bincount(RANK[m],minlength=5); main=int(rk[1:].argmax()+1)
    d3,pn=nearest(places,cx,cy)
    nm=f"{pn} Coalfield" if area<40000 else f"{pn} Coal Basin"
    if m[684,913]: nm='Northern Cashari Coalfield'                 # Aurora's name for its mountain coalfield
    if m[295,1396]: nm='Black Mountains Coalfield'                 # Garindina's coalfield at the front of the Black Mountains
    if nm in used: used[nm]+=1; nm=nm+' '+['','II','III','IV','V','VI','VII'][min(used[nm],6)]
    else: used[nm]=1
    q=float(np.exp(rng.normal(0,0.55)))*(0.6+0.4*np.clip(SED[m].mean()/4,0,1.5))
    _own={n:int(((NAT==NI(n))&m).sum()) for n in set(n for n,_,_,_ in LORE_COAL)}
    if max(_own.values())>0.4*m.sum(): q*=3.0                      # lore coal basins are major producers
    rel={r:float((cosl[m&(RANK==r)]*100).sum())*DENS[r]*q for r in range(1,5)}
    nats={}
    for r in range(1,5):
        mm=m&(RANK==r)
        for kk,c in zip(*np.unique(NAT[mm],return_counts=True)):
            w_=float(c)/max(mm.sum(),1)*rel[r]; key=NATN[kk-1] if kk else 'Unattributed'
            nats[key]=nats.get(key,0)+w_
    BAS.append(dict(id=int(k),name=nm,area=area,cx=cx,cy=cy,rank=main,rel=rel,nats=nats,
                    lore=next((n for n,c,r,_ in LORE_COAL if nats and max(nats,key=nats.get)==n),None)))
# calibration: proved (1P) 1 074 Gt, of which 753 Gt hard coal (bituminous and anthracite) and 321 Gt lignite and sub-bit.
hard=sum(b['rel'][3]+b['rel'][4] for b in BAS); soft=sum(b['rel'][1]+b['rel'][2] for b in BAS)
kh,ks=753.0/hard,321.0/soft
for b in BAS:
    f2=float(rng.uniform(1.5,1.9)); f3=float(rng.uniform(3.0,4.2))
    b['p1']={RN[r]:b['rel'][r]*(kh if r>=3 else ks) for r in range(1,5)}
    b['P1']=sum(b['p1'].values()); b['P2']=b['P1']*f2; b['P3']=b['P1']*f3
    tot=sum(b['nats'].values()) or 1
    b['nat_share']={n:v/tot for n,v in b['nats'].items()}
    b['nation']=max(b['nat_share'],key=b['nat_share'].get) if b['nat_share'] else None
    if b['nation']=='Unattributed': b['nation']=None
    del b['rel'],b['nats']
# ---------------------------------------------------------------- uranium deposits
U_T={'UNC':'Unconformity-related (Athabasca type)','SST':'Sandstone-hosted, roll-front (Kazakhstan, Wyoming)',
     'GRN':'Granite-related and intrusive (Rössing type)','CAL':'Calcrete, surficial (Yeelirrie type)',
     'IOC':'Iron oxide-copper-gold by-product (Olympic Dam type)'}
TH_T={'PLC':'Monazite placers (beach and river sands)','CRB':'Carbonatites and alkaline complexes','VEN':'Veins and granites in old orogenic belts'}
dPt=ndi.distance_transform_edt(~u('Pt','Ar'))
dCov=ndi.distance_transform_edt(~u('Pzs','Mzs'))
dSrc=ndi.distance_transform_edt(~u('Mzi','Czv','Pt','Ar'))*KM
dQe=ndi.distance_transform_edt(~u('Qe'))*KM
DEPU=[]; DEPT=[]
def F(m,s=3): f=g(m,s); return f/max(f.max(),1e-6)
def sample(code,fav,n,sp,out,cls_p=(0.62,0.30,0.08)):
    f=(fav*cosl*LANDF).ravel().astype(np.float64); s=f.sum()
    if s<=0: return
    occ=[(d['x'],d['y']) for d in DEPU+DEPT]+[(d['x'],d['y']) for d in M13['DEPS']]
    got=0
    for i in rng.choice(f.size,size=n*80,replace=True,p=f/s):
        y,x=divmod(int(i),W)
        if not LANDF[y,x] or any((x-d['x'])**2+(y-d['y'])**2<sp**2 for d in out if d['type']==code): continue
        if any((x-a)**2+(y-b)**2<6**2 for a,b in occ): continue
        r=rng.random(); cls=1 if r<cls_p[0] else (2 if r<cls_p[0]+cls_p[1] else 3)
        out.append(dict(x=x,y=y,type=code,cls=cls,lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180))); occ.append((x,y)); got+=1
        if got>=n: break
# unconformity: basement just below the edge of old sedimentary basins
sample('UNC',F(u('Pt','Ar')&(dCov<14)&(dCov>0))+0.6*F(u('Pzs','Mzs')&(dPt<12)),14,45,DEPU,(0.45,0.35,0.20))
# sandstone roll-front: young basin sandstones fed by granite or volcanic source areas
sample('SST',F(u('Ns','Mzs')&(SED>0.5)&(SED<4)&(dSrc<450)&(_AI<0.65)),34,35,DEPU,(0.55,0.33,0.12))   # semi-arid basins (oxidising groundwater)
sample('GRN',F(u('Mzi')|(u('Pt','Ar')&(n2>0.6)))*(0.5+0.5*np.clip((_TA-5)/10,0,1)),16,45,DEPU,(0.6,0.3,0.1))
sample('CAL',F(u('Pt','Ar','Qe')&(dQe<250)&(_AI<0.2)&(_TA>15)),11,45,DEPU,(0.6,0.32,0.08))           # calcrete: hot arid land
for d in M13['DEPS']:
    if d['type']=='IOC': DEPU.append(dict(x=d['x'],y=d['y'],type='IOC',cls=d['cls'],lat=d['lat'],lon=d['lon'],by=True))
# lore uranium (requests of the community, Dec 2026)
LORE_U=[dict(x=3600,y=558,type='CAL',cls=2,note='Sunseong, Gimyong desert valleys: calcrete uranium (Yeelirrie type)'),
        dict(x=1564,y=472,type='SST',cls=2,note='Poja, Cenozoic sandstones on the Kezanoi basin margin: roll-front uranium'),   # in Poja (24 Dec 2026; was on the Baltica side)
        dict(x=1498,y=446,type='SST',cls=1,note='Poja, Mediargic basin margin: roll-front uranium'),
        dict(x=866,y=1214,type='UNC',cls=3,note='Ionio, Proterozoic basement below the edge of its platform basin: unconformity uranium (Athabasca type)'),
        dict(x=850,y=1229,type='SST',cls=2,note='Ionio, Cenozoic sandstones of the platform basin: roll-front uranium (South Texas type)'),
        # Pentium: Proterozoic basement just north of its foreland basin and oil sands, like Saskatchewan's Athabasca basin
        dict(x=2352,y=312,type='UNC',cls=3,note='Pentium, basement edge north of the foreland basin: unconformity uranium (Athabasca type)'),
        dict(x=2324,y=318,type='UNC',cls=2,note='Pentium, basement edge: unconformity uranium'),
        dict(x=2339,y=360,type='SST',cls=2,note='Pentium, Cenozoic sandstones of the foreland basin: roll-front uranium'),
        # Tagmatium: smaller deposits in the granites of the Ourano-distrision Mountains, between Kalamanon and Myzithras
        dict(x=2970,y=416,type='GRN',cls=1,note='Tagmatium, Ourano-distrision Mountains: granite-related uranium'),
        dict(x=2964,y=440,type='GRN',cls=1,note='Tagmatium, Ourano-distrision Mountains: granite-related uranium'),
        # Tazuaq (prospective NPC, no outline yet): calcrete uranium in the Adjalay and Kheyako desert on the shield, and
        # granite-related uranium in the intrusions by its volcanic belt
        dict(x=1030,y=770,type='CAL',cls=2,nation='Tazuaq',note='Tazuaq, Adjalay and Kheyako desert: calcrete uranium (Yeelirrie type)'),
        dict(x=1002,y=805,type='GRN',cls=2,nation='Tazuaq',note='Tazuaq, granites by the volcanic belt: granite-related uranium'),
        dict(x=962,y=790,type='SST',cls=1,nation='Tazuaq',note='Tazuaq, Cenozoic sandstones of the west: roll-front uranium')]
def _snap(q,others):
    x,y=q['x'],q['y']
    c=[(abs(dx)+abs(dy),x+dx,y+dy) for dy in range(-8,9) for dx in range(-8,9) if LANDF[y+dy,x+dx]
       and all((x+dx-d['x'])**2+(y+dy-d['y'])**2>=6**2 for d in others)]
    _,q['x'],q['y']=min(c); q['lat']=float(lat[q['y'],q['x']]); q['lon']=float((q['x']+0.5)/W*360-180); q['lore']=True
for q in LORE_U:
    x,y=q['x'],q['y']
    c=[(abs(dx)+abs(dy),x+dx,y+dy) for dy in range(-8,9) for dx in range(-8,9) if LANDF[y+dy,x+dx]
       and all((x+dx-d['x'])**2+(y+dy-d['y'])**2>=6**2 for d in DEPU+M13['DEPS'])]
    _,q['x'],q['y']=min(c); q['lat']=float(lat[q['y'],q['x']]); q['lon']=float((q['x']+0.5)/W*360-180); q['lore']=True
    DEPU.append(q)
# ---------------------------------------------------------------- thorium deposits
for d in M13['DEPS']:
    if d['type']=='HMS' and (d['cls']>=2 or dPt[d['y'],d['x']]<60): DEPT.append(dict(x=d['x'],y=d['y'],type='PLC',cls=d['cls'],lat=d['lat'],lon=d['lon'],by=True))
    if d['type']=='CRB': DEPT.append(dict(x=d['x'],y=d['y'],type='CRB',cls=d['cls'],lat=d['lat'],lon=d['lon'],by=True))
sample('VEN',F(u('Pzo','Mzo')&(ndi.distance_transform_edt(~u('Mzi','Pt'))<25)),12,50,DEPT,(0.55,0.35,0.10))
# river placers below granitic shields
sample('PLC',F(u('Qa')&(dPt<40)&(LV<=1)),10,50,DEPT,(0.7,0.25,0.05))
# lore thorium (requests of the community, Dec 2026)
LORE_TH=[dict(x=846,y=1244,type='PLC',cls=2,note='Ionio, coastal monazite sands below the Proterozoic basement'),
         dict(x=920,y=1175,type='VEN',cls=2,note='Ionio, thorium veins in the Paleozoic belt by the basement')]
for q in LORE_TH:
    _snap(q,DEPU+DEPT+M13['DEPS']); DEPT.append(q)
# ---------------------------------------------------------------- resources (thousand tonnes), calibrated on the Earth
UW={'UNC':5.0,'SST':1.6,'GRN':1.2,'CAL':0.9,'IOC':6.0}; CW={1:1.0,2:5.5,3:28.0}
for d in DEPU: d['w']=UW[d['type']]*CW[d['cls']]*float(np.exp(rng.normal(0,0.35)))
k=6080.0/sum(d['w'] for d in DEPU)                       # 2P = identified resources < 130 USD/kg U, 6.08 Mt
for d in DEPU:
    d['t2']=d['w']*k; d['t1']=d['t2']*float(rng.uniform(0.55,0.70)); d['t3']=d['t2']*float(rng.uniform(1.25,1.45))
    d['nation']=d.get('nation') or nation(d['x'],d['y']); del d['w']
TW={'PLC':1.0,'CRB':1.8,'VEN':0.8}
for d in DEPT: d['w']=TW[d['type']]*CW[d['cls']]*float(np.exp(rng.normal(0,0.35)))
k=6400.0/sum(d['w'] for d in DEPT)
for d in DEPT:
    d['t2']=d['w']*k; d['t1']=d['t2']*float(rng.uniform(0.45,0.6)); d['t3']=d['t2']*float(rng.uniform(1.4,1.8))
    d['nation']=nation(d['x'],d['y']); del d['w']
# fifth review Y3: the uranium and thorium deposits are a record, as the oil fields are: those published on 24 December
# 2026 are read back (coalu_record_2026.json), so a change of the climate or the geology does not redraw them from the
# shared random stream; the national figures are summed from them
if os.path.exists('coalu_record_2026.json'):
    _rc=json.load(open('coalu_record_2026.json')); DEPU=_rc['U']; DEPT=_rc['TH']
    # review Z8, Z14: a by-product stands where its deposit of the mineral catalogue (SIM 2026-13) stands. If that deposit is no
    # longer there (a lore request moved or taken back) the copy goes with it, and a lore deposit without a copy gets one, with
    # the tonnage of the copy that lost its source, else the median of its type and class in the record
    _med=lambda D,t,c: sorted([d for d in D if d['type']==t and d['cls']==c] or [d for d in D if d['type']==t],key=lambda d:d['t2'])
    def _byprod(D,src,t):
        at={(q['x'],q['y']):q for q in M13['DEPS'] if q['type']==src}
        lost=[d for d in D if d.get('by') and d['type']==t and (d['x'],d['y']) not in at]
        have={(d['x'],d['y']) for d in D if d.get('by') and d['type']==t}
        new=[q for k_,q in at.items() if q.get('lore') and k_ not in have and (src!='HMS' or q['cls']>=2 or dPt[q['y'],q['x']]<60)]
        ref=lambda q: next((d for d in lost if d['cls']==q['cls']),None) or (lambda s: s[len(s)//2])(_med(D,t,q['cls']))
        add=[dict(ref(q),x=q['x'],y=q['y'],cls=q['cls'],lat=q['lat'],lon=q['lon'],by=True) for q in new]
        if lost or add: print('coal_model: by-products of',src,'without their deposit:',len(lost),'; new:',len(add))
        return [d for d in D if d not in lost]+add
    DEPU=_byprod(DEPU,'IOC','IOC'); DEPT=_byprod(_byprod(DEPT,'HMS','PLC'),'CRB','CRB')
    for d in DEPU+DEPT:
        if not d.get('note'): d['nation']=nation(d['x'],d['y'])   # review Z6: the nation from today's borders (lore ones keep theirs)
    BAS=_rc['BASINS']                                           # review Z2: the coal basins' figures too
    # review Z13: the nations of a basin follow today's borders. SHARE_REF of the record holds the shares counted on the recorded
    # outline with the borders of 26 December 2026; what the count of today adds to or takes from them moves the recorded
    # shares by as much, so with the same borders the published figures stay
    _l,_=ndi.label(RANK>0,structure=np.ones((3,3))); _mv=[]
    def share(b):
        m_=_l==_l[b['cy'],b['cx']]; sh={}
        if not _l[b['cy'],b['cx']]: return sh
        for r in range(1,5):
            mm=m_&(RANK==r); p_=b['p1'][RN[r]]
            if not mm.any() or p_<=0: continue
            for kk,c in zip(*np.unique(NAT[mm],return_counts=True)):
                n_=NATN[kk-1] if kk else 'Unattributed'; sh[n_]=sh.get(n_,0)+float(c)/mm.sum()*p_
        t_=sum(sh.values()); return {n:v/t_ for n,v in sh.items()} if t_>0 else {}
    for b in BAS:
        ref=b.pop('share_ref',None)
        if FRESH or b.get('lore') or not ref: continue                   # a lore basin answers the request of its nation
        now=share(b); d_={n:now.get(n,0)-ref.get(n,0) for n in set(now)|set(ref)}
        if max(abs(v) for v in d_.values())<0.005: continue
        sh={n:max(b['nat_share'].get(n,0)+d_.get(n,0),0) for n in set(b['nat_share'])|set(d_)}; t_=sum(sh.values())
        b['nat_share']={n:v/t_ for n,v in sh.items() if v>1e-6}; n_=max(b['nat_share'],key=b['nat_share'].get)
        b['nation']=None if n_=='Unattributed' else n_; _mv.append(b['name'])
    if _mv: print('coal_model: basins with new shares from today\'s borders:',_mv)
elif not FRESH:
    raise SystemExit('coal_model: coalu_record_2026.json is missing (review Z4); set IGS_NEW_RECORD=1 to draw new deposits')
# lore rule (AGENTS.md rule 4), the owner, 24 December 2026: Poja's coal is the 12.5 Gt proved (1P) of its request (as
# first published, 18 December, on the Zelemkhovo and Gorlenje basins); the basins of the record that answer it are scaled to it.
# The other nations keep their figures, so the world's 1P is the Earth's 1,074 Gt plus Poja's difference, less Kalei's
# (its coal in the record is the lore figure of 1 January 2027).
LORE_COAL_P1={'Poja':12.5}
for _n,_t in LORE_COAL_P1.items():
    _bs=[b for b in BAS if b.get('lore')==_n]; _s=sum(b['P1']*b['nat_share'].get(_n,0) for b in _bs)   # review C4: the nation's share
    if _bs and _s>0:
        for b in _bs:                                             # review C9: only the nation's own part of a shared basin is scaled
            _sh=b['nat_share'].get(_n,0); _f=1+_sh*(_t/_s-1)
            if _sh<0.999: print('coal_model: %s of %s is shared; its neighbours keep their coal' % (b['name'],_n)); b['nat_share']={n:v*(_t/_s if n==_n else 1)/_f for n,v in b['nat_share'].items()}
            for k_ in ('P1','P2','P3'): b[k_]*=_f
            b['p1']={r:v*_f for r,v in b['p1'].items()}
# ---------------------------------------------------------------- statistics by nation
NS={}
def acc(n,key,v):
    n=n or 'Unattributed'; NS.setdefault(n,dict(c1=0,c2=0,c3=0,hard=0,u2=0,th2=0,nb=0)); NS[n][key]+=v
for b in BAS:
    for n,sh in b['nat_share'].items():
        n=None if n=='Unattributed' else n
        acc(n,'c1',b['P1']*sh); acc(n,'c2',b['P2']*sh); acc(n,'c3',b['P3']*sh)
        acc(n,'hard',(b['p1']['Bituminous']+b['p1']['Anthracite'])*sh)
    if b['nation']: acc(b['nation'],'nb',1)
for d in DEPU: acc(d['nation'],'u2',d['t2'])
for d in DEPT: acc(d['nation'],'th2',d['t2'])
ST=dict(coal=dict(p1=sum(b['P1'] for b in BAS),p2=sum(b['P2'] for b in BAS),p3=sum(b['P3'] for b in BAS),
                  rank={RN[r]:sum(b['p1'][RN[r]] for b in BAS) for r in range(1,5)}),
        u=dict(t1=sum(d['t1'] for d in DEPU),t2=sum(d['t2'] for d in DEPU),t3=sum(d['t3'] for d in DEPU),
               types={t:sum(d['t2'] for d in DEPU if d['type']==t) for t in U_T}),
        th=dict(t1=sum(d['t1'] for d in DEPT),t2=sum(d['t2'] for d in DEPT),t3=sum(d['t3'] for d in DEPT),
                types={t:sum(d['t2'] for d in DEPT if d['type']==t) for t in TH_T}),
        nations=NS,peat_km2=float((cosl[PEAT]*100).sum()),nbasins=len(BAS),U_T=U_T,TH_T=TH_T,
        lore=dict(coal=[(n,w) for n,_,_,w in LORE_COAL],uranium=[q['note'] for q in LORE_U]))
json.dump(dict(BASINS=BAS,U=DEPU,TH=DEPT,ST=ST),open('coalu.json','w'),default=lambda o:o.item() if hasattr(o,'item') else str(o))
np.save('coal_rank.npy',RANK); np.save('peat.npy',PEAT)
print(len(BAS),'coal basins; coal 1P',round(ST['coal']['p1']),'Gt',{k:round(v) for k,v in ST['coal']['rank'].items()})
print('uranium deposits',len(DEPU),'2P',round(ST['u']['t2']),'kt; thorium',len(DEPT),'2P',round(ST['th']['t2']),'kt; peat km2',round(ST['peat_km2']))
for n in ['Poja','Tagmatium','Aurora','Sunseong','Ionio','Kalei','Pentium','Charkov']:
    v=NS.get(n); print(f"{n:12s}",v and {k:round(x,1) for k,x in v.items()})
for n,v in sorted(NS.items(),key=lambda kv:-kv[1]['c1'])[:15]: print(f"  {n:20s} coal 1P {v['c1']:7.1f} Gt  U {v['u2']:6.0f} kt  Th {v['th2']:6.0f} kt")
