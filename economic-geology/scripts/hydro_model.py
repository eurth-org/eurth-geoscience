# Hydrogeology of Eurth (IGS SIM 2026-16): the geological part, after the international legend of the
# International Association of Hydrogeologists and UNESCO (IAH/UNESCO, 1995) used by geological surveys.
# Aquifer classes from the geologic map (SIM 2026-8), provinces (SIM 2026-9) and sediment thickness (SIM 2026-12);
# brackish groundwater and seawater intrusion from the climate (Köppen map). Groundwater recharge belongs to the
# IOAA climate atlas (Plate 2c). Stored groundwater calibrated on the Earth: about 22.6 million km3 in the upper 2 km.
import numpy as np, json, cv2
exec(open('geo_model.py').read())
from scipy import ndimage as ndi
rng=np.random.default_rng(1616)
SED=np.load('sediment.npy')
LBL=json.load(open('map_labels.json'))
u=lambda *c:np.isin(U,[UI[k] for k in c])
g=lambda m,s:ndi.gaussian_filter(m.astype(np.float32),s,mode=['nearest','wrap'])
LANDF=LAND&~ICE&~u('ICE','LK')
cosl=np.cos(np.radians(lat))
NAT=np.load('nations.npy'); NATN=json.load(open('nations_oil.json'))['names']
def nation(x,y):
    k=NAT[y,x]; return NATN[k-1] if k else None
KC=cv2.resize(np.load('clim/cls3.npy').astype(np.int16),(W,H),interpolation=cv2.INTER_NEAREST)
ARID=np.isin(KC,[3,5]); SEMI=np.isin(KC,[4,6]); MED=np.isin(KC,[10,11,12]); COLD=np.isin(KC,[28,29])
GEO=json.load(open('geothermal.json'))
# ---------------------------------------------------------------- aquifer classes (IAH/UNESCO)
# 1-3 porous (intergranular) aquifers of high, moderate, low productivity; 4-5 fractured and karst aquifers of high and
# moderate productivity; 6 minor aquifers with local and limited resources; 7 strata essentially without groundwater
CLS=np.zeros((H,W),np.uint8)
carb=n3>0.0                                              # carbonate share of the platform cover: karst
sand=u('Mzs','Pzs')&~carb
CLS[LANDF&u('Pt','Ar','Mzi','Pzo','Mzo')]=6
CLS[LANDF&u('Czo')]=5
CLS[LANDF&u('Mzb')]=5
CLS[LANDF&u('Czv')]=4
CLS[LANDF&u('Mzs','Pzs')&carb]=np.where(SED[LANDF&u('Mzs','Pzs')&carb]>1.0,4,5)
def porous(m,hi,mid):
    s=SED[m]; CLS[m]=np.where(s>hi,1,np.where(s>mid,2,3))
porous(LANDF&u('Qa'),1.5,0.5)
porous(LANDF&u('Ns'),2.5,1.0)
porous(LANDF&sand,2.0,0.8)
porous(LANDF&u('Qg'),2.5,0.6)
porous(LANDF&u('Qe'),2.0,1.0)                            # desert sands: water only where they top a deep basin
CLS[LANDF&(CLS==3)&ARID&(SED<0.8)]=6
# essentially without groundwater: crystalline rock under permafrost and ice-cap climates, and the driest shields
CLS[LANDF&(CLS==6)&(COLD|(ARID&(n2>0.35)))]=7
CLS[ICE]=0
CLS=cv2.medianBlur(CLS,3)
CLS[~LANDF]=0
# ---------------------------------------------------------------- brackish groundwater, seawater intrusion
BRACK=LANDF&(ARID|SEMI&(n1>0.3))&np.isin(CLS,[1,2,3])&(SED<3.5)&(n4>-0.2)
BRACK=ndi.binary_opening(g(BRACK,2)>0.5,iterations=2)
_l,_n=ndi.label(BRACK)
if _n:
    _s=ndi.sum(np.ones((H,W)),_l,range(1,_n+1)); BRACK[np.isin(_l,1+np.where(_s<80)[0])]=False
coast=LANDF&ndi.binary_dilation(~(LAND|ICE),iterations=1)
cand=coast&np.isin(CLS,[1,2])&(ARID|SEMI|MED)&(NAT>0)
ys,xs=np.nonzero(cand); INTR=[]
for i in rng.permutation(len(ys)):
    x,y=int(xs[i]),int(ys[i])
    if any((x-q['x'])**2+(y-q['y'])**2<40**2 for q in INTR): continue
    INTR.append(dict(x=x,y=y,nation=nation(x,y)))
    if len(INTR)>=70: break
# ---------------------------------------------------------------- springs
SPR=[]
edge=(CLS==4)&ndi.binary_dilation(np.isin(CLS,[1,2,3,6]),iterations=2)
f=(edge.astype(np.float64)*cosl).ravel()
for i in rng.choice(f.size,size=3000,replace=True,p=f/f.sum()):
    y,x=divmod(int(i),W)
    if any((x-q['x'])**2+(y-q['y'])**2<35**2 for q in SPR): continue
    SPR.append(dict(x=x,y=y,type='karst'))
    if len(SPR)>=45: break
for m in GEO['MANI']:
    if m['type']=='spring': SPR.append(dict(x=m['x'],y=m['y'],type='thermal'))
f=(LANDF&u('Czv','Mzb')).astype(np.float64).ravel()*cosl.ravel(); nmin=0
for i in rng.choice(f.size,size=2000,replace=True,p=f/f.sum()):
    y,x=divmod(int(i),W)
    if any((x-q['x'])**2+(y-q['y'])**2<25**2 for q in SPR): continue
    SPR.append(dict(x=x,y=y,type='mineral')); nmin+=1
    if nmin>=30: break
# ---------------------------------------------------------------- lore karst (requests of the community, Dec 2026)
# Esonice: limestone in its fold belt, like Japan's Akiyoshidai; a karst aquifer of high productivity and three large
# karst springs at its margins. Done after the springs of the model, with no random draws, so nothing else moves.
_ES=NATN.index('Esonice')+1
_d=np.zeros((H,W),np.uint8); cv2.ellipse(_d,(678,872),(15,9),-20,0,360,1,-1)
_k=(_d>0)&(CLS==5)&(NAT==_ES)
CLS[_k]=4
_e=_k&ndi.binary_dilation(np.isin(CLS,[1,2,3]),iterations=1)
_ys,_xs=np.nonzero(_e); _pts=[]
for x,y in sorted(zip(_xs.tolist(),_ys.tolist()),key=lambda t:(t[1],t[0])):
    if all((x-a)**2+(y-b)**2>=11**2 for a,b in _pts): _pts.append((x,y))
for x,y in _pts[:3]: SPR.append(dict(x=int(x),y=int(y),type='karst',lore='Esonice'))
# review E2 (25 December 2026): the intrusion sites and the springs are those first published, kept in
# hydro_record_2026.json; the nation of a site follows today's borders. The draws above only make a new record.
import os
if (os.environ.get('IGS_NEW_RECORD','0') not in ('','0')): pass
elif os.path.exists('hydro_record_2026.json'):
    _rc=json.load(open('hydro_record_2026.json')); INTR=_rc['INTR']; SPR=_rc['SPR']
    for q in INTR: q['nation']=nation(q['x'],q['y'])
else: raise SystemExit('hydro_model: hydro_record_2026.json is missing; set IGS_NEW_RECORD=1 to draw the sites again')
# ---------------------------------------------------------------- stored groundwater (upper 2 km)
PHI={1:0.15,2:0.10,3:0.06,4:0.05,5:0.03,6:0.01,7:0.003}
B=np.clip(SED,0.05,2.0)
B=np.where(np.isin(CLS,[4,5]),np.clip(B,0.3,1.0),B); B=np.where(np.isin(CLS,[6,7]),0.1,B)
VOL=np.zeros((H,W),np.float32)
for c,p in PHI.items(): VOL[CLS==c]=p
VOL=VOL*B*cosl*100                                        # km3 per cell (10 km cells at the equator)
kv=22.6e6/VOL.sum(); VOL*=kv
# ---------------------------------------------------------------- major aquifer systems
places=[(s['x'],s['y'],s['name'].replace('- ','-')) for s in LBL['places']]
for _q in json.load(open('map_places_2026.json'))['places']:
    if not any((_q['x']-a)**2+(_q['y']-b)**2<12**2 for a,b,_ in places): places.append((_q['x'],_q['y'],_q['name']))
def nearest(lst,x,y):
    d=[(((x-a+W/2)%W-W/2)**2+(y-b)**2,nm) for a,b,nm in lst]; return min(d)
SYSM=ndi.binary_closing(np.isin(CLS,[1,2]),iterations=2)&LANDF
lab,nb=ndi.label(SYSM,structure=np.ones((3,3)))
areas=ndi.sum(cosl*100,lab,range(1,nb+1))
SYS=[]; used={}; SYSL=np.zeros((H,W),np.int16)
for k in np.argsort(-areas):
    if areas[k]<120000: break
    m=lab==k+1; ys,xs=np.nonzero(m)
    cy,cx=int(np.median(ys)),int(np.median(xs))
    if not m[cy,cx]: i=np.argmin((ys-cy)**2+(xs-cx)**2); cy,cx=int(ys[i]),int(xs[i])
    _,pn=nearest(places,cx,cy); nm=f"{pn} Aquifer System"
    if nm in used: used[nm]+=1; nm=nm.replace(' Aquifer System',f" {['','II','III','IV','V'][min(used[nm],4)]} Aquifer System")
    else: used[nm]=1
    nats={}
    for kk,c in zip(*np.unique(NAT[m],return_counts=True)): nats[NATN[kk-1] if kk else 'Unclaimed']=int(c)
    tot=sum(nats.values()); share=sorted(((n,c/tot) for n,c in nats.items()),key=lambda t:-t[1])
    main=[n for n,s in share if s>0.15 and n!='Unclaimed'][:3]
    SYS.append(dict(id=len(SYS)+1,name=nm,cx=cx,cy=cy,area=float(areas[k]),vol=float(VOL[m].sum()),
                    nations=main,unclaimed=float(dict(share).get('Unclaimed',0)),brack=float(BRACK[m].mean()),
                    hi=float((CLS[m]==1).mean())))
    SYSL[m]=len(SYS)
# ---------------------------------------------------------------- statistics by nation
NS={}
for kk in np.unique(NAT[LANDF]):
    m=LANDF&(NAT==kk); n=NATN[kk-1] if kk else 'Unattributed'; a=float((cosl[m]*100).sum())
    NS[n]=dict(area=a,porous=float((np.isin(CLS[m],[1,2,3])*cosl[m]).sum()*1e4/a),karst=float((np.isin(CLS[m],[4,5])*cosl[m]).sum()*1e4/a),
               minor=float((np.isin(CLS[m],[6,7])*cosl[m]).sum()*1e4/a),vol=float(VOL[m].sum()),intr=sum(q['nation']==n for q in INTR))
area=lambda m:float((cosl[m]*100).sum())
ST=dict(vol=float(VOL.sum()),cls={int(c):area(CLS==c) for c in range(1,8)},brack=area(BRACK),nsys=len(SYS),
        nintr=len(INTR),nspr={t:sum(s['type']==t for s in SPR) for t in ('karst','thermal','mineral')},nations=NS)
json.dump(dict(SYS=SYS,INTR=INTR,SPR=SPR,ST=ST),open('hydro.json','w'),default=lambda o:o.item() if hasattr(o,'item') else str(o))
np.save('hydro_cls.npy',CLS); np.save('hydro_brack.npy',BRACK); np.save('hydro_sys.npy',SYSL)
print(len(SYS),'aquifer systems; stored',round(ST['vol']/1e6,1),'million km3; classes (thousand km2)',{k:round(v/1e3) for k,v in ST['cls'].items()})
print('brackish',round(ST['brack']/1e3),'intrusion',len(INTR),'springs',ST['nspr'])
for s_ in SYS[:16]: print(f"  {s_['name']:34s} {s_['area']/1e3:7.0f}k km2 {s_['vol']/1e3:7.0f}k km3 {s_['nations']} uncl {s_['unclaimed']:.2f}")
for n in ('Ionio','Kalei','Aurora','Tazuaq','Sunseong'):
    print(n,{k:round(v,1) for k,v in NS.get(n,{}).items()})
