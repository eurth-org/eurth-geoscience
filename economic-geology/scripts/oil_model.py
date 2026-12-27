# Oil and gas of Eurth (IGS SIM 2026-14a): petroleum basins, fields, reserves (PRMS 1P/2P/3P), crude quality,
# unconventional plays and benchmark crudes. Basins come from the sediment thickness model (SIM 2026-12).
import numpy as np, os, json, cv2
exec(open('geo_model.py').read())
from scipy import ndimage as ndi
from PIL import Image
from skimage.graph import MCP_Geometric
rng=np.random.default_rng(14)
SED=np.load('sediment.npy')
HF=cv2.resize(np.nan_to_num(np.load('heatflow.npy'),nan=60).astype(np.float32),(W,H),interpolation=cv2.INTER_LINEAR)
P=np.load('provinces.npy'); PDEF=json.load(open('provinces_def.json')); PI={p[0]:i+1 for i,p in enumerate(PDEF)}
PLT=np.load('F.npy'); LBL=json.load(open('map_labels.json'))
u=lambda *c:np.isin(U,[UI[k] for k in c])
pv=lambda *c:np.isin(P,[PI[k] for k in c])
g=lambda m,s:ndi.gaussian_filter(m.astype(np.float32),s,mode=['nearest','wrap'])
LANDF=LAND&~ICE&~u('ICE','LK')
OC=~(LAND|ICE)&~u('LK')
dOff=ndi.distance_transform_edt(~(LAND|ICE))*KM            # km offshore
cosl=np.cos(np.radians(lat))
# ---------------------------------------------------------------- nations, with their offshore areas
# Land: nation outlines (GeoJSON of the interactive map), plus the territories traced from
# screenshots (Ionio, its RP expansion, Aldace's expansion). Sea: each nation gets the waters closer to its coast than
# to any other coast, out to 200 nautical miles (370 km), like an exclusive economic zone.
# Nation outlines: the GeoJSON of the interactive map (eurth-map/public/nations.geojson, 125 nations of 26-12-2026 traced from the
# borders layer, longitude/latitude). Larger nations are drawn first so enclaves stay on top. Coastal land the tracing
# just misses (< 3 cells from a nation) goes to the nearest one.
_GJ=json.load(open('nations.geojson'))['features']
_KEEP_HYPHEN={'Ymutz-Mizlan','Flaca-Vul','Damak-Var','Sa-Ma-Khom','Centennia-Cardina','Ide-Jima'}
_ACC={'Cruciastada':'Cruciastâda','Kiziauke':'Kíziáuke','Niederoestereich':'Niederöstereich',
      'Eemsmerschen':'Rutenland','Lenelia':'Mejilia','Irivet':'Īrīvet'}   # renamed in Dec 2026; the GeoJSON keeps the old id
def _disp(i): return _ACC.get(i,i if i in _KEEP_HYPHEN else i.replace('-',' '))
NATN=[_disp(f['properties']['id']) for f in _GJ]
NATL=np.zeros((H,W),np.int16)
for _i in sorted(range(len(_GJ)),key=lambda i:-_GJ[i]['properties']['tracedAreaKm2']):
    _g=_GJ[_i]['geometry']; _m=np.zeros((H,W),np.uint8)
    for _p in (_g['coordinates'] if _g['type']=='MultiPolygon' else [_g['coordinates']]):
        _rr=[np.round(np.array([[(c[0]+180)/360*W*16,(90-c[1])/180*H*16] for c in r])).astype(np.int32).reshape(-1,1,2) for r in _p]
        cv2.fillPoly(_m,_rr[:1],1,shift=4)
        for _h in _rr[1:]: cv2.fillPoly(_m,[_h],0,shift=4)
    NATL[_m>0]=_i+1
NATP=NATL.copy()                          # the polygons as drawn, islands the base map lacks included (F138, F139)
# nations missing from the GeoJSON: the land mass at a seed point, plus unclaimed islets within 10 cells
_EXTRA=[(n,p) for n,p in [('Sonnenland',(1973,586))] if n not in NATN]   # island of Sonnenburg and Kronenburg (in the GeoJSON since 20-12-2026)
_ll,_=ndi.label(LAND)
for _nm,(_sx,_sy) in _EXTRA:
    _isl=(_ll==_ll[_sy,_sx])&(NATL==0)
    _isl|=ndi.binary_dilation(_isl,iterations=10)&LAND&(NATL==0)
    NATN.append(_nm); NATL[_isl]=len(NATN)
_d,(_iy,_ix)=ndi.distance_transform_edt(NATL==0,return_indices=True)
NATL=np.where((NATL==0)&(_d<3),NATL[_iy,_ix],NATL).astype(np.int16)
TER=json.load(open('territories.json'))
def polymask(polys):
    m=np.zeros((H,W),np.uint8)
    for pl in polys: cv2.fillPoly(m,[np.round(np.array(pl)).astype(np.int32).reshape(-1,1,2)],1)
    return m>0
iI=NATN.index('Ionio')+1; iA=NATN.index('Aldace')+1
ION=polymask([TER['ionio']])&LANDF
IONX=polymask([TER['ionio_expansion']])&LANDF&~ION
ALD=polymask(TER['aldace_expansion'])&LANDF
# the expansion of Aldace gives way to Halare, drawn there in the GeoJSON of 26-12-2026 (its polygon alone, F139)
if 'Halare' in NATN: ALD&=NATP!=NATN.index('Halare')+1
NATL[NATL==iI]=0; NATL[ION|IONX]=iI; NATL[ALD]=iA
NATL[~(LAND|ICE)]=0
_lab=NATL>0
# review D: the 370 km zone on the sphere, as wide east-west as north-south and across the date line. The published
# fields keep their nations (the record, below), so the oil figures do not move with it.
import sys as _sys; _sys.path.insert(0,'clim')
from geodist import geodist
# F138 (27 December 2026): Cascadia, the capital of Galahinda, stands on an island that the base map draws as sea; since Bovad
# is beside it, Galahinda's islands count as its land and have their zone (its sea grows from 502 to 864 thousand km2). Other nations have such islands too: giving all of them
# their zone would move the waters of some fifty nations (Orioni 2.6 million km2), so that is left to the owner.
_isl=OC&~_lab&np.isin(NATP,[NATN.index(n)+1 for n in ('Galahinda',) if n in NATN])
NATL[_isl]=NATP[_isl]; _lab=NATL>0
dkm_,(iy_,ix_)=geodist(_lab,400.0,indices=True)
NAT=np.where(_lab,NATL,np.where((dkm_<=370)&OC,NATL[iy_,ix_],0)).astype(np.int16)
NATW=np.where(_lab,NATL,np.where(dkm_<=370,NATL[iy_,ix_],0)).astype(np.int16)   # also unclaimed land within 370 km (staff, Dec 2026)
LBL['places']+= [dict(name=k,x=v[0],y=v[1]) for k,v in TER['ionio_cities'].items()]
_known=list(LBL['places'])
for _q in json.load(open('map_places_2026.json'))['places']:         # towns read from the political map of 14-12-2026
    if any((_q['x']-k['x'])**2+(_q['y']-k['y'])**2<45**2 and (_q['name'] in k['name'] or k['name'] in _q['name']) for k in _known): continue
    if any((_q['x']-k['x'])**2+(_q['y']-k['y'])**2<12**2 for k in _known): continue
    LBL['places'].append(_q)
CANON={}; DROP=set()
def nation(x,y,r=0):
    k=NAT[y,x]
    if not k: return None                                  # unclaimed land and waters
    nm=NATN[k-1]
    if nm in DROP: return None
    if nm in CANON: return CANON[nm]
    return nm.title() if nm.isupper() else nm
REP=json.load(open('oil_reported_2026.json'))
# ---------------------------------------------------------------- petroleum basins
src=np.clip(0.45+0.75*fbm([110,45],[1.0,0.4],31),0,1.2)          # source-rock richness, patchy
onq=LANDF*(1.0*pv('BA')+0.9*pv('RF')+0.55*pv('PL')+0.35*(pv('CO','MO')&(SED>3)))*np.clip((SED-0.8)/3.5,0,1)
offq=(OC&(dOff<380)).astype(np.float32)*np.clip((SED-3.0)/6.0,0,1)*(0.55+0.6*np.clip((SED-8)/4,0,1))
charge=(g(onq,5)+offq)*src
charge=np.maximum(charge,0.9*np.clip(LORE_DEPTH/5,0,1))       # lore basins are proven petroleum provinces
charge[ICE]=0
# Ionio: an intracratonic platform basin with a prolific petroleum system (like the Permian Basin)
CH=g(charge,3)
BAS=CH>0.20
BAS=ndi.binary_opening(BAS,iterations=2)
lab,nb=ndi.label(BAS,structure=np.ones((3,3)))
sz=ndi.sum(np.ones((H,W)),lab,range(1,nb+1))
keep=np.where(sz>=350)[0]+1
BAS=np.isin(lab,keep); lab=np.where(BAS,lab,0)
# third review W10: the basins are part of the record, as the fields are: the label map of the first run that writes it
# (oil_basins_2026.npy, kept in data/) is read back, so a small change of the ice or the climate does not split, merge or
# renumber them
if os.path.exists('oil_basins_2026.npy'):
    lab=np.load('oil_basins_2026.npy').astype(np.int32); BAS=lab>0
    keep=np.unique(lab[lab>0])          # fourth review X5: the frozen basins' own ids, not this run's fresh labelling
elif os.environ.get('IGS_NEW_RECORD','0') in ('','0'): raise SystemExit('oil_model: oil_basins_2026.npy is missing (review Z12); set IGS_NEW_RECORD=1 to draw new basins')
else:
    np.save('oil_basins_2026.npy',lab.astype(np.int16))
alat=np.abs(lat)
DEPTH=np.abs(np.load('bathy.npz')['depth'].astype(np.float32)) if os.path.exists('bathy.npz') else dOff*5.0
deep=OC&(dOff>220)                                  # the zone used to make the fields (it sets their fluid and names, and so the published figures)
DEEPW=OC&(DEPTH>=400)                               # review P2: deep water by the water depth (SIM 2026-25, 400 m and more): basin status and the fields' flag
polar=(alat>70+4*n2)|(ndi.distance_transform_edt(~ICE)*KM<150)
# basin status per pixel: producing (onshore and shelf), prospective (deep water, frontier), unexplored (polar)
STAT=np.zeros((H,W),np.uint8)
bscore=ndi.maximum(CH,lab,keep) if len(keep) else []
bmax=dict(zip(keep,bscore))
for k in keep:
    m=lab==k
    prod=bmax[k]>0.32
    STAT[m&~DEEPW&~polar]=1 if prod else 2
    STAT[m&DEEPW&~polar]=2
    STAT[m&polar]=3
# ---------------------------------------------------------------- basin names (nearest sea, else nearest place)
seas=[(s['x'],s['y'],s['name'].replace('- ','-')) for s in LBL['seas'] if 'Unnamed' not in s['name'] and 'Sanctuary' not in s['name'] and 'Lake' not in s['name']]
places=[(s['x'],s['y'],s['name'].replace('- ','-')) for s in LBL['places']]
def nearest(lst,x,y):
    d=[(((x-a+W/2)%W-W/2)**2+(y-b)**2,nm) for a,b,nm in lst]; return min(d)
BASINS=[]; used={}
for k in keep:
    m=lab==k; ys,xs=np.nonzero(m)
    w_=cosl[m]; area=float((w_*100).sum())                       # km2 (10 km cells at the equator)
    cy,cx=int(np.median(ys)),int(np.median(xs))
    on=float(LANDF[m].mean())
    d2,sn=nearest(seas,cx,cy); d3,pn=nearest(places,cx,cy)
    base=(sn.replace(' Sea','').replace('Gulf of ','').replace(' Bay','').replace(' Bight','') if (on<0.55 or d2<d3*1.5) else pn)
    nm=f"{base} Basin"
    if nm in used:
        used[nm]+=1; nm=f"{base} Basin {['','II','III','IV','V','VI'][min(used[nm],5)]}"
    else: used[nm]=1
    BASINS.append(dict(id=int(k),name=nm,area=area,cx=cx,cy=cy,onshore=on,score=float(bmax[k]),
                       status=int(np.bincount(STAT[m],minlength=4)[1:].argmax()+1)))
BASIN_LORE={'Manamana Basin':'Midsomer Basin'}       # Dec 2026, staff: Ionio's basin is the Midsomer Basin
for b in BASINS: b['name']=BASIN_LORE.get(b['name'],b['name'])
BI={b['id']:b for b in BASINS}
# ---------------------------------------------------------------- unconventional plays
fore=pv('BA')&(dConv<900)
SANDS=LANDF&(pv('BA','PL')&(dConv<1100))&(SED>0.8)&(SED<5)&(g(BAS&LANDF,10)>0.08)&(n2>0.15)&~polar
SANDS=ndi.binary_opening(g(SANDS,3)>0.5,iterations=2)
# Pentium: oil sands on the shallow flank of its foreland basin (like Alberta), home of the WCS-type heavy benchmark
PEN=(NAT==NATN.index('Pentium')+1)&LANDF
_ps=PEN&(LORE_RING|(LORE_DEPTH>0.3)&(LORE_DEPTH<3.5))&(n1>-0.3)
_ps=ndi.binary_opening(g(_ps,3)>0.5,iterations=2)
SANDS|=_ps
SHALE=LANDF&u('Pzs','Mzs','Ns')&(SED>1.5)&(SED<8)&(n3>0.15)&(g(lab>0,12)>0.1)&~polar&~SANDS
SHALE=ndi.binary_opening(g(SHALE,3)>0.5,iterations=2)
for M_ in (SANDS,SHALE):
    l_,n_=ndi.label(M_)
    if n_:
        s_=ndi.sum(np.ones((H,W)),l_,range(1,n_+1)); M_[np.isin(l_,1+np.where(s_<250)[0])]=False
# fourth review X5: the oil-sand and shale plays are part of the record too (oil_plays_2026.npy: 1 sands, 2 shale, 3 both)
if os.path.exists('oil_plays_2026.npy'):
    _pl=np.load('oil_plays_2026.npy'); SANDS=(_pl&1)>0; SHALE=(_pl&2)>0          # fifth review Y6: 3 is both (11 cells)
elif os.environ.get('IGS_NEW_RECORD','0') in ('','0'): raise SystemExit('oil_model: oil_plays_2026.npy is missing (review Z12); set IGS_NEW_RECORD=1 to draw new plays')
else:
    np.save('oil_plays_2026.npy',(SANDS*1+SHALE*2).astype(np.uint8))
# ---------------------------------------------------------------- fields
gasp=np.clip(0.18+0.35*np.clip((SED-6)/6,0,1)+0.25*np.clip((HF-75)/40,0,1)+0.25*u('Pzs','Pzo')+0.15*deep,0,0.9)
sour=np.clip(0.05+0.7*g(u('Mzs','Pzs')&(n1>0.0),4)+0.3*g(pv('BA')&(dConv<700),6),0,0.95)
heavy=np.clip(0.1+0.6*g(fore,6)*np.clip((4-SED)/3,0,1),0,0.9)
w_samp=np.where(STAT==1,CH,0)+np.where(STAT==2,0.25*CH,0)
w_samp=(w_samp*cosl)**1.4
flat=w_samp.ravel(); flat=flat/flat.sum()
FIELDS=[]; occ=np.zeros((H,W),np.uint8)
NF=820
for c in rng.choice(flat.size,size=NF*40,p=flat):
    y,x=divmod(int(c),W)
    if occ[y,x]: continue
    r=rng.random(); pg=gasp[y,x]
    fluid='gas' if r<pg*0.75 else ('mixed' if r<pg*0.75+0.18 else 'oil')
    size=float(min(100*rng.random()**(-1/1.05),60000))*(0.6+0.8*CH[y,x])   # 2P, MMboe: Pareto tail of the largest fields
    api=float(np.clip(rng.normal(35-16*heavy[y,x]+5*(fluid!='oil'),4.5),8,55)); S_=float(np.clip(rng.lognormal(np.log(0.18+2.6*sour[y,x]**1.4),0.5),0.03,5.5))
    FIELDS.append(dict(x=x,y=y,fluid=fluid,p2=size,api=api,s=S_,basin=int(lab[y,x]),off=bool(OC[y,x]),deep=bool(deep[y,x])))
    cv2.circle(occ,(x,y),7,1,-1)
    if len(FIELDS)>=NF: break
# ---------------------------------------------------------------- calibration to Earth (scaled to Eurth's land area)
SCALE=1.0                                          # base calibration: the Earth's reserves (Dec 2026); since Dec 2026 lore
                                                   # discoveries are added on top, so Eurth's total may exceed the Earth's
OIL1P=1730*SCALE; GAS1P_TCM=188*SCALE              # Earth proved reserves ~1 730 Gbbl oil, ~188 Tcm gas
SHOWN=0.65                                         # share of reserves in the giant fields drawn (the rest: smaller fields)
def split(f):
    if f['fluid']=='oil': return 0.88,0.12
    if f['fluid']=='gas': return 0.06,0.94
    return 0.5,0.5
# sizes by rank (Zipf law of field sizes): the largest field ~75 Gboe, all drawn fields are giants (> 0.5 Gboe)
TOT=SHOWN*(OIL1P*1.47+GAS1P_TCM*6.29*1.42)*1000      # MMboe, 2P
fr=FIELDS
N_=len(fr); S1=75000.0; rk=np.arange(1,N_+1)
lo,hi=0.05,2.0
for _ in range(60):
    bb=(lo+hi)/2
    if (S1*rk**-bb).sum()>TOT: lo=bb
    else: hi=bb
SIZES=S1*rk**-bb
key=np.array([CH[f['y'],f['x']] for f in fr])*rng.lognormal(0,0.6,N_)
for f,sz_ in zip([fr[i] for i in np.argsort(-key)],SIZES): f['p2']=float(sz_)
k_oil=k_gas=1.0
r12=lambda: float(rng.uniform(1.35,1.6)); r23=lambda: float(rng.uniform(1.2,1.45))
for f in FIELDS:
    o,gs=split(f)
    f['oil2']=f['p2']*o*k_oil; f['gas2']=f['p2']*gs*k_gas
    a=r12(); b=r23()
    f['p2']=f['oil2']+f['gas2']; f['p1']=f['p2']/a; f['p3']=f['p2']*b
    f['cls']=3 if f['p2']>=10000 else (2 if f['p2']>=2000 else 1)     # supergiant, major giant, giant
    f['nation']=nation(f['x'],f['y'])
    f['lat']=float(lat[f['y'],f['x']]); f['lon']=float((f['x']+0.5)/W*360-180)
    f['grade']=('Extra-heavy' if f['api']<10 else 'Heavy' if f['api']<22.3 else 'Medium' if f['api']<31.1 else 'Light')+(' sweet' if f['s']<0.5 else ' sour')
    f['basin_name']=BI[f['basin']]['name'] if f['basin'] in BI else 'Frontier'
# ---------------------------------------------------------------- lore basin extensions (requests of the community)
# Ayubi (Dec 2026): the Rivdon basin continues through the Saeida Strait trough (5-7 km of sediments) onto the northern
# shelf and coast of Ayubi island, where the cover thins to 2-3 km: a modest extension with one small field.
def _lobe(p0,p1,r):
    _y,_x=np.ogrid[min(p0[1],p1[1])-r-8:max(p0[1],p1[1])+r+9, min(p0[0],p1[0])-r-8:max(p0[0],p1[0])+r+9]
    vx,vy=p1[0]-p0[0],p1[1]-p0[1]; t=np.clip(((_x-p0[0])*vx+(_y-p0[1])*vy)/(vx*vx+vy*vy),0,1)
    d=np.hypot(_x-(p0[0]+t*vx),_y-(p0[1]+t*vy)); m=np.zeros((H,W),bool)
    m[_y.min():_y.max()+1,_x.min():_x.max()+1]=d<r*(1+0.25*n2[_y.min():_y.max()+1,_x.min():_x.max()+1])
    return m
_rid=int(lab[1030,3040])
if _rid:
    _ext=_lobe((3078,1042),(3116,1078),11)&~ICE&(STAT==0)
    lab[_ext]=_rid; STAT[_ext]=1
# Kezanoi Sea (Dec 2026): a marginal sea between Poja, Baltica, Ulfheimr and Neusrya with 3-10 km of sediments, thickest
# (7-10 km) along its western and northern margins; high heat flow. A new producing basin, like the North Sea.
_box=np.zeros((H,W),bool); _box[455:545,1568:1660]=True
_kz=OC&_box&(SED>3.0)&(STAT==0)&~ICE
_kz=ndi.binary_opening(_kz,iterations=1)
# the basin reaches onto Poja's coastal plain around Prokupcevo, where the cover is still 2.5-8 km thick (Rugi, inland, has < 2 km)
_kz|=LANDF&_box&(SED>2.5)&(NAT==NATN.index('Poja')+1)&(STAT==0)&(ndi.distance_transform_edt(~OC)<10)
if _kz.any():
    _kid=int(lab.max())+1; lab[_kz]=_kid; STAT[_kz]=1
    _ys,_xs=np.nonzero(_kz)
    BASINS.append(dict(id=_kid,name='Kezanoi Basin',area=float((cosl[_kz]*100).sum()),cx=int(np.median(_xs)),cy=int(np.median(_ys)),
                       onshore=0.0,score=float(CH[_kz].max()),status=1))
    BI[_kid]=BASINS[-1]
# Tagmatium (Dec 2026): its waters south of the Kosscow Sea (Ranke Sea, 4-7 km of sediments) and the northern Kosscow
# trough (3.5-4.2 km) are offshore basins, like the North Sea; the centre of the Kosscow Sea (< 2 km) stays barren.
_TG=NATN.index('Tagmatium')+1
for _bx,_nm in [((slice(236,300),slice(3040,3080)),'Kosscow Basin'),((slice(360,410),slice(2925,3005)),'Ranke Basin')]:
    _b=np.zeros((H,W),bool); _b[_bx]=True
    _m=OC&_b&(NAT==_TG)&(SED>3.2)&(STAT==0)&~ICE
    if _m.sum()<10: continue
    _kid=int(lab.max())+1; lab[_m]=_kid; STAT[_m]=1; _ys,_xs=np.nonzero(_m)
    BASINS.append(dict(id=_kid,name=_nm,area=float((cosl[_m]*100).sum()),cx=int(np.median(_xs)),cy=int(np.median(_ys)),onshore=0.0,score=0.5,status=1))
    BI[_kid]=BASINS[-1]
# Sunseong (26 Dec 2026, the owner): the Paraia Basin goes on eastward through the strait between Sunseong and Ide-Jima and down
# the channel west of Sunseong, over 4-9 km of sediments in less than 220 m of water. Its fields Gwaseong and Gwaseong North,
# until then on the unclaimed mainland, lie in the strait (their places are in the record, oil_record_2026.json); the island
# itself is crystalline basement with under 1 km of cover and stays barren.
_pid=int(lab[508,3502])
if _pid:
    _ext=(_lobe((3538,518),(3592,517),12)|_lobe((3538,518),(3536,551),10))&OC&(SED>3.8)&~ICE&(STAT==0)
    _ext=ndi.binary_opening(_ext,iterations=1)
    lab[_ext]=_pid; STAT[_ext]=1; _m=lab==_pid
    BI[_pid].update(area=float((cosl[_m]*100).sum()),onshore=float(LANDF[_m].mean()))
# Marchyydion (Dec 2026): the bay on its northern coast holds 5-10 km of sediments, an Arctic gas province like the
# Barents and Kara seas; the shield inland has none. The eastern end of the Amber Lake (1-2 km, lacustrine) gets a small field.
_MY=NATN.index('Marchyydion')+1
_b=np.zeros((H,W),bool); _b[165:195,1930:2025]=True
_m=~LANDF&~ICE&_b&(NAT==_MY)&(SED>3.0)
_b2=np.zeros((H,W),bool); _b2[326:350,1782:1812]=True
_m2=~LANDF&~ICE&_b2
for _mm,_nm in ((_m,'Marchyydion Bay Basin'),(_m2,'Amber Lake Basin')):
    _mm&=(STAT!=1)
    if _mm.sum()<10: continue
    _kid=int(lab.max())+1; lab[_mm]=_kid; STAT[_mm]=1; _ys,_xs=np.nonzero(_mm)
    BASINS.append(dict(id=_kid,name=_nm,area=float((cosl[_mm]*100).sum()),cx=int(np.median(_xs)),cy=int(np.median(_ys)),onshore=0.0,score=0.5,status=1))
    BI[_kid]=BASINS[-1]
# Sonnenland (Dec 2026): moderate oil and gas in the 4-7 km of sediments off the island's west coast
_SO=NATN.index('Sonnenland')+1
_b=np.zeros((H,W),bool); _b[540:585,1918:1950]=True
_m=~LANDF&~ICE&_b&(NAT==_SO)&(SED>3.8)&(STAT!=1)
if _m.sum()>=10:
    _kid=int(lab.max())+1; lab[_m]=_kid; STAT[_m]=1; _ys,_xs=np.nonzero(_m)
    BASINS.append(dict(id=_kid,name='Sonnenland Basin',area=float((cosl[_m]*100).sum()),cx=int(np.median(_xs)),cy=int(np.median(_ys)),onshore=0.0,score=0.5,status=1))
    BI[_kid]=BASINS[-1]
# Aurora (Dec 2026): the rift-shoulder sea between Tavares, Catalina and St. John's (3-7 km of sediments) is a rift
# basin like the Gulf of Suez; Aurora's oil is meant to be mainly offshore
_AU=NATN.index('Aurora')+1
_b=np.zeros((H,W),bool); _b[650:712,940:1005]=True
_m=~LANDF&~ICE&_b&(NAT==_AU)&(SED>3.0)&(STAT!=1)
if _m.sum()>=10:
    _kid=int(lab.max())+1; lab[_m]=_kid; STAT[_m]=1; _ys,_xs=np.nonzero(_m)
    BASINS.append(dict(id=_kid,name='Tavares Basin',area=float((cosl[_m]*100).sum()),cx=int(np.median(_xs)),cy=int(np.median(_ys)),onshore=0.0,score=0.5,status=1))
    BI[_kid]=BASINS[-1]
# Baltica (Dec 2026): the shallow platforms of the Gulf of Kauni and Havenburg and the Keelpijp Strait side of its
# waters (3-8 km of sediments along the Argic-Herenthem transform, like the Los Angeles or Vienna basins)
_BA=NATN.index('Baltica')+1
_b=np.zeros((H,W),bool); _b[520:590,1430:1545]=True
_m=~LANDF&~ICE&_b&(NAT==_BA)&(SED>3.0)&(STAT!=1)
if _m.sum()>=10:
    _kid=int(lab.max())+1; lab[_m]=_kid; STAT[_m]=1; _ys,_xs=np.nonzero(_m)
    BASINS.append(dict(id=_kid,name='Kauni-Havenburg Basin',area=float((cosl[_m]*100).sum()),cx=int(np.median(_xs)),cy=int(np.median(_ys)),onshore=0.0,score=0.5,status=1))
    BI[_kid]=BASINS[-1]
# Garindina (Dec 2026): the foreland of the Black Mountains (Mesozoic fold belt) holds 1.3-5 km of folded Paleozoic and
# Mesozoic strata under the thrust front, a gas-prone foothills basin like the Alberta Foothills or the Appalachian
# basin; mature, deeply buried source rocks give dry gas.
_GA=NATN.index('Garindina')+1
_yy,_xx=np.mgrid[0:H,0:W]
_b=np.hypot((_xx-1398)/30.0,(_yy-300)/17.0)*(1+0.3*n2)<1                      # irregular outline (noise from geo_model)
_m=LANDF&_b&(NAT==_GA)&(SED>1.2)&(STAT!=1)&u('Mzo','Mzs','Ns','Qg','Pzs','Qa')
_m=ndi.binary_opening(_m,iterations=1)
if _m.sum()>=10:
    _kid=int(lab.max())+1; lab[_m]=_kid; STAT[_m]=1; _ys,_xs=np.nonzero(_m)
    BASINS.append(dict(id=_kid,name='Black Mountains Foothills Basin',area=float((cosl[_m]*100).sum()),cx=int(np.median(_xs)),cy=int(np.median(_ys)),
                       onshore=1.0,score=0.5,status=1))
    BI[_kid]=BASINS[-1]
# ---------------------------------------------------------------- lore fields (requests of the community)
_rl=np.random.default_rng(2612)   # own random stream: the lore fields do not shift the others
# Chidama Sea (Esonice, Dec 2026): only its western half, the shelf off eastern Esonice, has 3-4.7 km of sediments
# (an offshore extension of the Hasakyo basin); the eastern half (< 2 km) is too thin to generate oil. Three gas-prone fields.
_ES=NATN.index('Esonice')+1
_box=np.zeros((H,W),bool); _box[825:886,718:746]=True
_cw=OC&(NAT==_ES)&(SED>3.0)&_box
_ys,_xs=np.nonzero(_cw); _ord=np.argsort(-SED[_ys,_xs]); CHID=[]
for i in _ord:
    y,x=int(_ys[i]),int(_xs[i])
    if any((y-q[0])**2+(x-q[1])**2<10**2 for q in CHID) or any((y-f['y'])**2+(x-f['x'])**2<8**2 for f in FIELDS): continue
    CHID.append((y,x))
    if len(CHID)==3: break
for j,(y,x) in enumerate(CHID):
    fl=['gas','mixed','gas'][j]; p2=[1500.0,1000.0,800.0][j]; o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=float(_rl.normal(40,3)),s=float(_rl.uniform(0.08,0.4)),basin=int(lab[y,x]),off=True,
        deep=bool(deep[y,x]),oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Esonice',lat=float(lat[y,x]),
        lon=float((x+0.5)/W*360-180),grade='Light sweet',basin_name='Chidama Basin',lore='Chidama'))
print('Chidama fields:',CHID)
# Kezanoi Sea: seven fields, gas where the sediments are thickest (deep, hot), oil on the flanks
for (x,y,fl,p2) in [(1582,490,'oil',1500.0),(1583,470,'gas',1100.0),(1580,512,'gas',900.0),(1641,486,'oil',700.0),
                    (1579,532,'oil',700.0),(1602,470,'mixed',550.0),(1634,505,'mixed',420.0),
                    (1572,494,'oil',500.0)]:                     # the last one onshore, on the Prokupcevo coastal plain
    if (x,y)==(1572,494):                                       # onshore: snap to the nearest coastal-plain cell of the basin
        _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-8,y+9) for xx in range(x-8,x+9)
            if LANDF[yy,xx] and lab[yy,xx] and all((xx-f['x'])**2+(yy-f['y'])**2>=13**2 for f in FIELDS)]
        _,x,y=min(_c)
    assert lab[y,x], (x,y)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45))
    api=float(_rl.normal(37,3)) if fl!='gas' else 50.0
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.1,0.6)),basin=int(lab[y,x]),off=True,deep=bool(deep[y,x]),
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation=nation(x,y),lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade=('Light sweet' if api>=31.1 else 'Medium sweet'),basin_name='Kezanoi Basin',lore='Kezanoi'))
    FIELDS[-1]['off']=bool(OC[y,x])
# Kalei (Dec 2026): its offshore basin is gas-prone, like Australia's North West Shelf: the larger oil fields are gas
for f in FIELDS:
    if (f['x'],f['y']) in [(1016,693),(1027,711),(1079,688),(1033,694)] and not f.get('lore'):
        f['fluid']='gas'; o,gs=split(f); f['oil2']=f['p2']*o; f['gas2']=f['p2']*gs; f['api']=52.0; f['lore']='Kalei-gas'
# Tagmatium offshore: three Ranke Sea fields (gas in the deepest trough) and one in the northern Kosscow trough
for (x,y,fl,p2,nm) in [(2963,390,'gas',1600.0,'Ranke'),(2945,378,'oil',1200.0,'Ranke West'),(2985,396,'oil',900.0,'Ranke East'),
                       (3059,266,'oil',600.0,'Kosscow Trough')]:
    _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-12,y+13) for xx in range(x-12,x+13)       # nearest free basin cell
        if OC[yy,xx] and lab[yy,xx] and NAT[yy,xx]==_TG and all((xx-f['x'])**2+(yy-f['y'])**2>=9**2 for f in FIELDS)]
    _,x,y=min(_c)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45)); api=50.0 if fl=='gas' else float(_rl.normal(36,3))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.1,0.7)),basin=int(lab[y,x]),off=True,deep=bool(deep[y,x]),
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Tagmatium',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade=('Light sweet' if api>=31.1 else 'Medium sweet'),basin_name=BI[int(lab[y,x])]['name'],lore='Tagmatium',lname=nm))
# Marchyydion: mainly gas in the northern bay, a little oil; one small oil field in the Amber Lake
for (x,y,fl,p2,nm) in [(1985,184,'gas',2000.0,'Marchyydion Bay'),(1960,180,'gas',1400.0,'Marchyydion Bay West'),
                       (2011,182,'gas',900.0,'Marchyydion Bay East'),(1945,176,'oil',700.0,'Marchyydion Bay Northwest'),
                       (1798,338,'oil',350.0,'Amber Lake')]:
    _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-10,y+11) for xx in range(x-10,x+11)
        if not LANDF[yy,xx] and lab[yy,xx] and all((xx-f['x'])**2+(yy-f['y'])**2>=9**2 for f in FIELDS)]
    _,x,y=min(_c)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45)); api=50.0 if fl=='gas' else float(_rl.normal(35,3))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.1,0.6)),basin=int(lab[y,x]),off=True,deep=False,
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Marchyydion',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade=('Light sweet' if api>=31.1 else 'Medium sweet'),basin_name=BI[int(lab[y,x])]['name'],lore='Marchyydion',lname=nm))
# Sonnenland: three moderate fields off the west coast
for (x,y,fl,p2,nm) in [(1930,553,'oil',800.0,'Kronenburg West'),(1928,568,'gas',700.0,'Sonnenland West'),(1934,545,'mixed',450.0,'Kronenburg North')]:
    _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-10,y+11) for xx in range(x-10,x+11)
        if not LANDF[yy,xx] and lab[yy,xx] and NAT[yy,xx]==_SO and all((xx-f['x'])**2+(yy-f['y'])**2>=9**2 for f in FIELDS)]
    _,x,y=min(_c)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45)); api=50.0 if fl=='gas' else float(_rl.normal(37,3))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.1,0.5)),basin=int(lab[y,x]),off=True,deep=False,
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Sonnenland',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade=('Light sweet' if api>=31.1 else 'Medium sweet'),basin_name=BI[int(lab[y,x])]['name'],lore='Sonnenland',lname=nm))
# Aurora offshore: three fields in the Tavares Basin
for (x,y,fl,p2,nm) in [(962,690,'oil',1300.0,'Catalina Strait'),(955,660,'mixed',1000.0,'Tavares Offshore'),(968,705,'gas',900.0,'St. John’s North')]:
    _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-12,y+13) for xx in range(x-12,x+13)
        if not LANDF[yy,xx] and lab[yy,xx] and NAT[yy,xx]==_AU and all((xx-f['x'])**2+(yy-f['y'])**2>=9**2 for f in FIELDS)]
    _,x,y=min(_c)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45)); api=50.0 if fl=='gas' else float(_rl.normal(36,3))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.1,0.6)),basin=int(lab[y,x]),off=True,deep=False,
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Aurora',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade=('Light sweet' if api>=31.1 else 'Medium sweet'),basin_name=BI[int(lab[y,x])]['name'],lore='Aurora',lname=nm))
# Baltica offshore: the Gulf of Kauni and Havenburg and the Keelpijp side
for (x,y,fl,p2,nm) in [(1527,558,'oil',1400.0,'Havenburg Gulf'),(1530,572,'mixed',900.0,'Havenburg Gulf South'),
                       (1455,556,'gas',1300.0,'Kauni West'),(1452,544,'oil',800.0,'Kauni Northwest')]:
    _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-12,y+13) for xx in range(x-12,x+13)
        if not LANDF[yy,xx] and lab[yy,xx] and NAT[yy,xx]==_BA and all((xx-f['x'])**2+(yy-f['y'])**2>=9**2 for f in FIELDS)]
    if not _c: print('Baltica: no cell for',nm); continue
    _,x,y=min(_c)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45)); api=50.0 if fl=='gas' else float(_rl.normal(35,3))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.1,0.6)),basin=int(lab[y,x]),off=True,deep=False,
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Baltica',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade=('Light sweet' if api>=31.1 else 'Medium sweet'),basin_name=BI[int(lab[y,x])]['name'],lore='Baltica',lname=nm))
# Tazuaq (prospective NPC, Dec 2026): its interior is shield (< 1 km of sediments), but the bay and shelf off its western
# coast belong to a basin with 5-9 km of sediments. Four offshore fields, given to Tazuaq by hand until it has an outline.
for (x,y,fl,p2,nm) in [(951,765,'oil',1500.0,'Bulan Bay'),(930,790,'gas',1100.0,'Bulan Shelf'),(948,798,'mixed',900.0,'Bulan Shelf South'),
                       (926,770,'oil',700.0,'Bulan Shelf North')]:
    _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-8,y+9) for xx in range(x-8,x+9)
        if not LANDF[yy,xx] and lab[yy,xx] and all((xx-f['x'])**2+(yy-f['y'])**2>=9**2 for f in FIELDS)]
    if not _c: print('Tazuaq: no cell for',nm); continue
    _,x,y=min(_c)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45)); api=50.0 if fl=='gas' else float(_rl.normal(35,3))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.1,0.6)),basin=int(lab[y,x]),off=True,deep=False,
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Tazuaq',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade=('Light sweet' if api>=31.1 else 'Medium sweet'),basin_name=BI[int(lab[y,x])]['name'] if int(lab[y,x]) in BI else 'Bulan Basin',lore='Tazuaq',lname=nm))
# Garindina: four onshore gas fields along the front of the Black Mountains
for (x,y,fl,p2,nm) in [(1396,297,'gas',1800.0,'Black Mountains Front'),(1410,291,'gas',1300.0,'Black Mountains Front East'),
                       (1383,301,'gas',1000.0,'Black Mountains Front West'),(1401,309,'mixed',600.0,'Garindina Foreland')]:
    _c=[(abs(xx-x)+abs(yy-y),xx,yy) for yy in range(y-10,y+11) for xx in range(x-10,x+11)
        if LANDF[yy,xx] and lab[yy,xx] and NAT[yy,xx]==_GA and all((xx-f['x'])**2+(yy-f['y'])**2>=8**2 for f in FIELDS)]
    if not _c: print('Garindina: no cell for',nm); continue
    _,x,y=min(_c)
    o,gs=split(dict(fluid=fl)); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45)); api=52.0 if fl=='gas' else float(_rl.normal(40,3))
    FIELDS.append(dict(x=x,y=y,fluid=fl,api=api,s=float(_rl.uniform(0.05,0.3)),basin=int(lab[y,x]),off=False,deep=False,
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Garindina',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade='Light sweet',basin_name=BI[int(lab[y,x])]['name'],lore='Garindina',lname=nm))
# Ayubi: one small field on the northern shelf of the island (the lore: not known for significant oil reserves)
for (x,y) in [(3108,1062)]:
    p2=380.0; o,gs=split(dict(fluid='mixed')); a=float(_rl.uniform(1.35,1.6)); b=float(_rl.uniform(1.2,1.45))
    FIELDS.append(dict(x=x,y=y,fluid='mixed',api=38.0,s=0.3,basin=int(lab[y,x]),off=bool(OC[y,x]),deep=bool(deep[y,x]),
        oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,cls=1,nation='Ayubi',lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),
        grade='Light sweet',basin_name=BI[int(lab[y,x])]['name'] if int(lab[y,x]) in BI else 'Frontier',lore='Ayubi'))
# ---------------------------------------------------------------- calibration to the IGS estimates per nation
# Reported (lore) reserves are adopted where the geology allows them; where it does not, the IGS target is the
# geologically plausible value (oil_reported_2026.json). Fields of the nation and its offshore zone are rescaled; a
# nation with no giant field gets new ones in its most favourable basin cells, onshore or offshore.
def oil1p(sel): return sum(f['p1']*f['oil2']/max(f['p2'],1e-9) for f in sel)/SHOWN/1000
def rescale(f,k):
    # review P1: the oil target moves the oil alone; the gas of the field stays as the geology gives it (it was
    # multiplied by the same factor, so a small oil figure could make a giant gas field)
    old=f['p2']; f['oil2']*=k; f['p2']=f['oil2']+f['gas2']; r_=f['p2']/max(old,1e-9); f['p1']*=r_; f['p3']*=r_
# gas 2P (Tcm) that the lore states, kept as the requests set it (lore_requests.json)
GAS_LORE={'Garindina': 1.5071, 'Kalei': 4.2672}        # Cherkessk's fields are set after this, with their own figures
TGT={n:t for n,t in REP['igs_target'].items() if t is not None}
def add_fields(n,count,tot2):
    idx=NATN.index(n)+1; m=(NAT==idx)
    wgt=np.where(m,CH+0.25*np.clip((SED-2.0)/6,0,1)*OC,0)*(~polar)
    if wgt.max()<=0: wgt=m*np.clip(SED,0.1,None)
    ys,xs=np.nonzero(wgt>0.4*wgt.max()); order=rng.permutation(len(ys))
    made=[(f['y'],f['x']) for f in FIELDS if f['nation']==n]; new=[]
    for i in order:
        y,x=int(ys[i]),int(xs[i])
        if any((y-q[0])**2+(x-q[1])**2<8**2 for q in made): continue
        made.append((y,x)); new.append((y,x))
        if len(new)==count: break
    for (y,x) in new:
        p2=tot2/max(count,1)*float(rng.lognormal(0,0.25 if n in FIELD_COUNT else 0.5)); a=r12(); b=r23()
        fl='oil' if rng.random()<0.75 else 'mixed'; o,gs=split(dict(fluid=fl))
        f=dict(x=x,y=y,fluid=fl,api=float(np.clip(rng.normal(36,4),20,48)),s=float(np.clip(rng.lognormal(np.log(0.15+1.8*sour[y,x]**1.4),0.5),0.05,3)),
               basin=int(lab[y,x]),off=bool(OC[y,x]),deep=bool(deep[y,x]),oil2=p2*o,gas2=p2*gs,p2=p2,p1=p2/a,p3=p2*b,added=True)
        f['nation']=n; f['lat']=float(lat[y,x]); f['lon']=float((x+0.5)/W*360-180)
        f['grade']=('Heavy' if f['api']<22.3 else 'Medium' if f['api']<31.1 else 'Light')+(' sweet' if f['s']<0.5 else ' sour')
        f['basin_name']=BI[f['basin']]['name'] if f['basin'] in BI else 'Frontier'
        FIELDS.append(f)
FIELD_COUNT={'Ionio':16}                           # more, smaller fields where the lore asks for them
for n,t in TGT.items():
    tot2=t*SHOWN*1000*1.47; want=FIELD_COUNT.get(n,int(np.clip(round(tot2/2000),1,10)))
    have=len([f for f in FIELDS if f['nation']==n and f['p2']*t/max(oil1p([f]),1e-9)>=0])
    if have<want: add_fields(n,want-have,tot2)
    sel=[f for f in FIELDS if f['nation']==n]; k=t/max(oil1p(sel),1e-9)
    for f in sel: rescale(f,k)
# the rest of the world keeps Eurth's total (scaled from the Earth's proved reserves)
rest=[f for f in FIELDS if f['nation'] not in TGT]
k=(OIL1P-sum(TGT.values()))/max(oil1p(rest),1e-9)
for f in rest: rescale(f,k)
for f in FIELDS: f['cls']=3 if f['p2']>=10000 else (2 if f['p2']>=2000 else 1)
gas1p=lambda sel: sum(f['p1']*f['gas2']/max(f['p2'],1e-9) for f in sel)/SHOWN/1000/6.29
def regas(f,k):
    old=f['p2']; f['gas2']*=k; f['p2']=f['oil2']+f['gas2']; r_=f['p2']/max(old,1e-9); f['p1']*=r_; f['p3']*=r_
for n,g in GAS_LORE.items():                        # the lore's gas first, nation by nation
    sel=[f for f in FIELDS if f['nation']==n]; g0=sum(f['gas2'] for f in sel)/SHOWN/1000/6.29
    for f in sel: regas(f,g/max(g0,1e-9))
# review P1: every other field (the oil-target nations included) is scaled to Eurth's total, so that world gas 1P is the
# calibrated figure and not the oil targets' by-product
free=[f for f in FIELDS if f['nation'] not in GAS_LORE]
kg=(GAS1P_TCM-gas1p([f for f in FIELDS if f['nation'] in GAS_LORE]))/max(gas1p(free),1e-9)
for f in free: regas(f,kg)
for f in FIELDS: f['cls']=3 if f['p2']>=10000 else (2 if f['p2']>=2000 else 1)
# Nations without a report (staff, Dec 2026): calibrated to the wiki's 1P together with the unclaimed fields within
# 370 km that will be assigned to them after the naming (the solution of Ymutz-Mizlan). The rest of the world keeps its
# scale: Eurth's total may grow.
WIKI=json.load(open('oil_wiki_1p_2026.json'))['wiki_1p']
def _wn(f):
    if f['basin_name']=='Bahia del Trébol Basin': return 'Ymutz-Mizlan'
    k=NATW[f['y'],f['x']]; return NATN[k-1] if k else None
_un=[f for f in FIELDS if f['nation'] is None]
for n,t in WIKI.items():
    if n in TGT or n not in NATN or t<=0: continue
    a_=oil1p([f for f in _un if _wn(f)==n]); want_=t-a_
    sel=[f for f in FIELDS if f['nation']==n]; own=oil1p(sel)
    if want_<=0.05 or abs(own-want_)<=0.01*t: continue
    if own<0.05:
        tot2=want_*SHOWN*1000*1.47; add_fields(n,int(np.clip(round(tot2/2000),1,10)),tot2)
        sel=[f for f in FIELDS if f['nation']==n]; own=oil1p(sel)
    for f in sel: rescale(f,want_/max(own,1e-9))
for f in FIELDS: f['cls']=3 if f['p2']>=10000 else (2 if f['p2']>=2000 else 1)
for f in FIELDS: f['hidden']=f['p2']<500       # only giants are drawn; smaller ones still count in the totals
# Ionio (Dec 2026, lore): a world-class mixed oil and gas field in the Midsomer Basin, like the giants of the Permian
# Basin's best plays: 25 Gboe 2P, half oil, half gas, light sweet. Added after the calibration, so it raises Eurth's
# total instead of displacing other nations' reserves (with its satellite fields, the 35 % not drawn).
_bl=lab[(NAT==iI)&(lab>0)]; _man=int(np.bincount(_bl).argmax())          # the main basin of Ionio (Midsomer)
_ys,_xs=np.nonzero(LANDF&(NAT==iI)&(lab==_man))
_ok=[(float(SED[y,x]),int(x),int(y)) for y,x in zip(_ys,_xs) if all(((x-f['x'])**2+(y-f['y'])**2)>=16**2 for f in FIELDS)]
_,_wx,_wy=max(_ok)
_p2=25000.0; _a=1.45; _b=1.35
FIELDS.append(dict(x=_wx,y=_wy,fluid='mixed',api=42.0,s=0.21,basin=int(lab[_wy,_wx]),off=False,deep=False,oil2=_p2*0.5,gas2=_p2*0.5,
    p2=_p2,p1=_p2/_a,p3=_p2*_b,cls=3,nation='Ionio',lat=float(lat[_wy,_wx]),lon=float((_wx+0.5)/W*360-180),grade='Light sweet',
    basin_name=BI[int(lab[_wy,_wx])]['name'],lore='Ionio-WC',lname="Badger's Drift",hidden=False))
print("Badger's Drift field at", _wx, _wy, FIELDS[-1]['basin_name'], 'sediments km', round(float(SED[_wy,_wx]),1))
# Cherkessk (Dec 2026, staff): the lore makes oil and natural gas the base of its exports, CARBA's Xishxue complex refining
# about 328,000 barrels a day of domestic crude and processing domestic gas. Its west lies on the eastern margin of the
# Eebay Basin (5-7 km of sediments, onshore and in its waters), beside Ealis's Kymitzos fields; the rest of the country is
# basement (< 1 km); the basin reaches its land only in a narrow coastal strip. Three fields there, added after the calibration like Ionio's: about 4.9 Gbbl of oil and 1 trillion m3
# of gas (1P), so Cherkessk produces about 0.6 million barrels a day and exports what the refinery does not take.
iC=NATN.index('Cherkessk')+1
for (fl,p2,osh,nm,onl) in [('oil',3400.0,0.85,'Xishxue',True),('mixed',2600.0,0.5,'Xishxue West',None),('gas',4500.0,0.1,'Xishxue Offshore',False)]:
    _m=(NAT==iC)&(lab>0)&(SED>2.5)&(LANDF if onl else (OC if onl is False else (LANDF|OC)))
    _ys,_xs=np.nonzero(_m)
    _ok=[(float(SED[y,x]),int(x),int(y)) for y,x in zip(_ys,_xs) if all(((x-f['x'])**2+(y-f['y'])**2)>=6**2 for f in FIELDS)]
    if not _ok: print('Cherkessk: no cell for',nm); continue
    _,_cx,_cy=max(_ok); _a=1.45; _b=1.33; api=52.0 if fl=='gas' else (38.0 if fl=='oil' else 41.0)
    FIELDS.append(dict(x=_cx,y=_cy,fluid=fl,api=api,s=0.25 if fl!='gas' else 0.1,basin=int(lab[_cy,_cx]),off=bool(OC[_cy,_cx]),deep=False,
        oil2=p2*osh,gas2=p2*(1-osh),p2=p2,p1=p2/_a,p3=p2*_b,cls=2,nation='Cherkessk',lat=float(lat[_cy,_cx]),lon=float((_cx+0.5)/W*360-180),
        grade='Light sweet',basin_name=BI[int(lab[_cy,_cx])]['name'],lore='Cherkessk',lname=nm,hidden=False))
    print('Cherkessk field', nm, _cx, _cy, FIELDS[-1]['basin_name'], 'sediments km', round(float(SED[_cy,_cx]),1))
# field names: nearest place (or sea offshore, or the nation when no town is near), unique. The field nearest the
# place keeps its bare name; the others get the direction in which they lie from that field (North, Northeast...), so the
# endings match the map. "Deep" is used only for deep-water fields, then "Outer"/"Inner" by distance, then numbers.
DIRS8=['East','Northeast','North','Northwest','West','Southwest','South','Southeast']
def _dir(dx,dy,n):
    a=np.degrees(np.arctan2(-dy,dx))%360
    if n==4: return ['East','North','West','South'][int(((a+45)%360)//90)]
    return DIRS8[int(((a+22.5)%360)//45)]
groups={}
for f in FIELDS:
    d3,pn=nearest(places,f['x'],f['y']); d2,sn=nearest(seas,f['x'],f['y'])
    if d3<40**2 and not (f['off'] and d2<d3): base,anc=pn,next((a,b) for a,b,nm in places if nm==pn and ((f['x']-a+W/2)%W-W/2)**2+(f['y']-b)**2==d3)
    elif f['off'] and d2<90**2: base,anc=sn,next((a,b) for a,b,nm in seas if nm==sn and ((f['x']-a+W/2)%W-W/2)**2+(f['y']-b)**2==d2)
    else: base,anc=(f['nation'] or f['basin_name'].replace(' Basin','')),None
    base=base.replace(' Sea','').replace('Gulf of ','')
    groups.setdefault(base,[]).append([f,anc])
for base,mem in groups.items():
    if any(a is None for _,a in mem):                                     # no place: the centre of the fields
        cx=float(np.mean([m[0]['x'] for m in mem])); cy=float(np.mean([m[0]['y'] for m in mem]))
        for m in mem: m[1]=(cx,cy)
    ax_,ay_=mem[0][1]
    dist=lambda f:(((f['x']-ax_+W/2)%W-W/2)**2+(f['y']-ay_)**2)**0.5
    mem=sorted(mem,key=lambda m:dist(m[0])); used=set()
    bx_,by_=mem[0][0]['x'],mem[0][0]['y']                                   # directions from the bare-named field
    for k,(f,_) in enumerate(mem):
        if k==0: f['name']=base; used.add(''); continue
        dx=(f['x']-bx_+W/2)%W-W/2; dy=f['y']-by_
        c4,c8=_dir(dx,dy,4),_dir(dx,dy,8)
        opts=[c4,c8]+(['Deep '+c4,'Deep '+c8] if f.get('deep') else [])+['Outer '+c4,'Outer '+c8]
        suf=next((o for o in opts if o not in used),None)
        if suf is None:
            n_=2
            while f"{c8} {n_}" in used: n_+=1
            suf=f"{c8} {n_}"
        used.add(suf); f['name']=base+' '+suf
for f,_nm in zip(sorted([f for f in FIELDS if f.get('lore')=='Chidama'],key=lambda f:f['y']),['Chidama North','Chidama','Chidama South']):
    f['name']=_nm; f['hidden']=False                  # named north to south
for f in FIELDS:
    if f.get('lore')=='Ayubi': f['name']='Alhafa North'; f['hidden']=False
    if f.get('lore') in ('Tagmatium','Marchyydion','Sonnenland','Aurora','Baltica','Tazuaq','Garindina','Ionio-WC','Cherkessk'): f['name']=f['lname']; f['hidden']=False
    if f.get('lore')=='Kezanoi' and not f['off']: f['name']='Prokupcevo Plain'; f['hidden']=False
# Ymutz-Mizlan (Dec 2026, staff): the unclaimed land and waters of the Bahia del Trébol Basin belong to Ymutz-Mizlan,
# with its giant fields. Assigned after the calibration and the naming, so the fields keep their size and name, and
# Ymutz-Mizlan's reserves become its old report plus these fields.
for f in FIELDS:
    if f['nation'] is None and f['basin_name']=='Bahia del Trébol Basin': f['nation']='Ymutz-Mizlan'
# the same for every other unclaimed field: the nation within 370 km, on land or at sea (staff, Dec 2026)
for f in FIELDS:
    if f['nation'] is None: f['nation']=_wn(f)
# ---------------------------------------------------------------- benchmarks
def bm(sel,nm_fn,api,s,hub):
    return dict(name=nm_fn,api=api,s=s,hub=hub)
# Ionian Light Sweet: like WTI, a blend of light sweet crudes delivered by pipeline to the inland storage hub of
# Nuova Fortuna (Ionio) and traded on the Ionian Mercantile Exchange in San Foca
ion_f=sorted([f for f in FIELDS if f['nation']=='Ionio'],key=lambda f:-f['p2'])
for f in ion_f: f['ionio']=True
ix,iy=[int(round(v)) for v in TER['ionio_cities']['Nuova Fortuna']]
BEN=[dict(name='Ionian Light Sweet (ILS)',like='WTI',api=40.2,s=0.24,where='Ionio (Nuova Fortuna hub)',hub='Nuova Fortuna',
          fields=[f['name'] for f in ion_f],x=ix,y=iy)]
for f in FIELDS: f['deep']=bool(DEEPW[f['y'],f['x']]); f['depth_m']=float(DEPTH[f['y'],f['x']]) if f['off'] else 0.0   # review P2
off=[f for f in FIELDS if f['off'] and not f['deep'] and f['fluid']!='gas' and f['s']<0.6 and f.get('nation')!='Ionio']
byb={}
for f in off:
    if f['basin'] in BI: byb[f['basin']]=byb.get(f['basin'],0)+f['oil2']
bb=max(byb,key=byb.get)
_bd=[k for k in byb if BI[k]['name']=="Baie d'Ailénor Basin"]           # the Brent-type benchmark stays in its basin (Dec 2026)
if _bd: bb=_bd[0]
BRENT_B=bb; b0=BI[bb]; _,sea=nearest(seas,b0['cx'],b0['cy'])
fb=[f for f in FIELDS if f['basin']==bb]; xb=int(np.mean([f['x'] for f in fb])); yb=int(np.mean([f['y'] for f in fb]))
BEN.append(dict(name=f"{sea.replace(' Sea','').replace('Gulf of ','').replace(' Bay','')} Blend",like='Brent',api=38.1,s=0.40,where=nation(xb,yb) or b0['name'],hub=b0['name'],x=xb,y=yb))
# Dubai-type medium sour benchmark: Iverica (foreland basin with carbonate reservoirs, like the Zagros and the Gulf)
ivf=[f for f in FIELDS if f['nation']=='Iverica' and f['fluid']!='gas']
for f in ivf:                                          # medium sour crude from carbonate reservoirs
    if f['s']>=0.5 or rng.random()<0.5:
        f['api']=float(rng.uniform(28,34)); f['s']=float(rng.uniform(1.5,2.6)); f['grade']=('Light' if f['api']>31.1 else 'Medium')+' sour'
big=max(ivf,key=lambda f:f['p2']); xb,yb=big['x'],big['y']
d_,pl=nearest(places,xb,yb); pl=pl if d_<40**2 else 'Iverican'
BEN.append(dict(name=f"{pl} Sour",like='Dubai',api=31.0,s=2.05,where='Iverica',hub=pl,x=xb,y=yb))
ls,ns=ndi.label(SANDS&PEN)
if ns:
    s_=ndi.sum(np.ones((H,W)),ls,range(1,ns+1)); k=int(np.argmax(s_))+1; ys,xs=np.nonzero(ls==k); xb,yb=int(np.median(xs)),int(np.median(ys))
    d_,pl=nearest(places,xb,yb); pl=pl if d_<40**2 else 'Pentian'
    BEN.append(dict(name=f"{pl} Heavy",like='Western Canadian Select',api=20.5,s=3.5,where='Pentium',hub=pl,x=xb,y=yb))
    for f in FIELDS:                                   # heavy, sour crude in Pentium's basin next to the oil sands
        if f['nation']=='Pentium' and f['fluid']!='gas' and rng.random()<0.6:
            f['api']=float(rng.uniform(15,22)); f['s']=float(rng.uniform(2.5,4.2)); f['grade']='Heavy sour'
# ---------------------------------------------------------------- the record (review of 22 December 2026)
# The fields of the published sheet are the record: their places, names and oil stay (the 'Oil on Eurth' figures,
# Basahlan's 63 Gbbl), whatever later changes to the geology or the climate would do to a fresh draw. The model above
# is run for its gas alone (review P1: gas from the geology, not scaled with the oil targets): each nation's gas 2P is
# set to the model's, field by field in proportion, but for the nations whose gas the lore states.
if os.path.exists('oil_record_2026.json'):
    _R=json.load(open('oil_record_2026.json'))
    _g=lambda sel: sum(f['gas2'] for f in sel)
    _lorexy={(f['x'],f['y']) for f in FIELDS if f.get('lore')}           # the lore's own fields keep their gas too
    _loren={f['lname'] for f in FIELDS if f.get('lore') and f.get('lname')}
    _model={}
    for f in FIELDS:
        if not f.get('lore'): _model[f['nation']]=_model.get(f['nation'],0)+f['gas2']
    _rec=[dict(f) for f in _R['FIELDS']]
    _keep=set(GAS_LORE)|{'Cherkessk'}
    for n in set(f['nation'] for f in _rec):
        if n in _keep or _R.get('gas_fixed'): continue   # third check T1: the record keeps the gas too (23 Dec 2026)
        sel=[f for f in _rec if f['nation']==n and (f['x'],f['y']) not in _lorexy and f.get('name') not in _loren]; g0=_g(sel)
        if g0>0 and _model.get(n,0)>0:
            for f in sel: regas(f,_model[n]/g0)
    for f in _rec:
        # second check S13: the basin of each field from this run's basins (numbered and named anew at each run)
        f['basin']=int(lab[f['y'],f['x']]); f['basin_name']=BI[f['basin']]['name'] if f['basin'] in BI else 'Frontier'
        f['cls']=3 if f['p2']>=10000 else (2 if f['p2']>=2000 else 1)
        f['deep']=bool(DEEPW[f['y'],f['x']]); f['depth_m']=float(DEPTH[f['y'],f['x']]) if f['off'] else 0.0
    FIELDS=_rec; BEN=_R['BEN']
    print('record kept:', len(FIELDS), 'fields; deep water', sum(f['deep'] for f in FIELDS))
elif os.environ.get('IGS_NEW_RECORD','0') in ('','0'): raise SystemExit('oil_model: oil_record_2026.json is missing (review Z12); set IGS_NEW_RECORD=1 to draw new fields')
# ---------------------------------------------------------------- the names of Ionio's fields
# rule of the owner (27 December 2026): they all come from Midsomer Murders. The record's names stay; a field of Ionio with
# any other name (a new field, or fields drawn again without the record) takes the first free one, the largest field first
_MN=json.load(open('ionio_field_names.json')); _MN=_MN['places']+_MN['characters']+_MN['episodes']
_ionf=sorted([f for f in FIELDS if f['nation']=='Ionio'],key=lambda f:-f['p2'])
_seen=set(); _renam={}
for f in _ionf:                                                          # a name of the list is kept once
    f['_ok']=f['name'] in _MN and f['name'] not in _seen
    if f['_ok']: _seen.add(f['name'])
_taken={f['name'] for f in FIELDS}; _free=[n for n in _MN if n not in _taken]
for f in _ionf:
    if f.pop('_ok'): continue
    if not _free: raise SystemExit('oil_model: no names left for the fields of Ionio; add some to ionio_field_names.json')
    _renam[f['name']]=_free.pop(0); f['name']=_renam[f['name']]
for b in BEN:
    if 'fields' in b and b['name'].startswith('Ionian'): b['fields']=[_renam.get(n,n) for n in b['fields']]
if _renam: print("Ionio's fields named after Midsomer Murders:",_renam)
# ---------------------------------------------------------------- totals
tot=lambda key,fl: sum(f[key] for f in FIELDS if fl(f))
oil=lambda k: sum(f[k]*(f['oil2']/max(f['p2'],1e-9)) for f in FIELDS)/SHOWN/1000     # Gbbl
gas=lambda k: sum(f[k]*(f['gas2']/max(f['p2'],1e-9)) for f in FIELDS)/SHOWN/1000/6.29 # Tcm
VIS=[f for f in FIELDS if not f['hidden']]
ST=dict(oil={k:oil(k) for k in ('p1','p2','p3')},gas={k:gas(k) for k in ('p1','p2','p3')},nfields=len(VIS),
        giants=sum(f['cls']>=2 for f in VIS),super=sum(f['cls']==3 for f in VIS),large=sum(f['cls']==1 for f in VIS))
nat={}
for f in FIELDS:
    n_=f['nation'] or 'Unattributed'
    d=nat.setdefault(n_,dict(o1=0,o2=0,o3=0,g2=0,n=0))
    fr=f['oil2']/max(f['p2'],1e-9)
    d['o1']+=f['p1']*fr/SHOWN/1000; d['o2']+=f['p2']*fr/SHOWN/1000; d['o3']+=f['p3']*fr/SHOWN/1000
    d['g2']+=f['gas2']/SHOWN/1000/6.29; d['n']+=1
ST['nations']=nat
bas={}
for f in FIELDS:
    d=bas.setdefault(f['basin_name'],dict(o2=0,g2=0,n=0)); d['o2']+=f['oil2']/SHOWN/1000; d['g2']+=f['gas2']/SHOWN/1000/6.29; d['n']+=1
ST['basins']=bas
ST['c2']=dict(sands=float((SANDS*cosl).sum()*100),shale=float((SHALE*cosl).sum()*100),sands_gbbl=470*SCALE,shale_gbbl=345*SCALE,shale_tcm=214*SCALE)
ST['reported']=REP['reported']; ST['target']=REP['igs_target']
ST['ionio_share']=nat.get('Ionio',{}).get('o2',0)/ST['oil']['p2']*100
json.dump(dict(FIELDS=FIELDS,BASINS=BASINS,BEN=BEN,ST=ST),open('oilgas.json','w'),default=lambda o:o.item() if hasattr(o,'item') else str(o))
np.save('oil_basins.npy',STAT); np.save('oil_sands.npy',SANDS); np.save('oil_shale.npy',SHALE); np.save('nations.npy',NAT)
json.dump(dict(names=NATN,note='index k in nations.npy is names[k-1]; land plus 370 km offshore zones'),open('nations_oil.json','w'))
print('fields',len(FIELDS),'super',ST['super'],'giants',ST['giants'],'large',ST['large'],'basins',len(BASINS))
print('oil Gbbl',{k:round(v) for k,v in ST['oil'].items()},'gas Tcm',{k:round(v) for k,v in ST['gas'].items()})
print('sands px',int(SANDS.sum()),'shale px',int(SHALE.sum()),'land',int(LANDF.sum()))
print('Ionio share of 2P oil %',round(ST['ionio_share'],1))
for b in BEN: print(b)
for k in REP['reported']: v=nat.get(k,dict(o1=0,o2=0,g2=0,n=0)); print(f"{k:20s} reported {REP['reported'][k][0]}  IGS 1P {v['o1']:.1f}  2P {v['o2']:.1f} fields {v['n']}")
pal=np.array([[255,255,255],[214,170,110],[240,215,170],[225,225,225]],np.uint8)
im=pal[STAT]; im[~(LAND|ICE)&(STAT==0)]=(205,225,240); im[SANDS]=(120,80,40); im[SHALE]=(90,120,60); im[ION&(STAT==0)]=(250,200,200)
for f in FIELDS:
    cv2.circle(im,(f['x'],f['y']),2+f['cls'],{'oil':(30,130,40),'gas':(210,40,40),'mixed':(240,140,0)}[f['fluid']],-1)
cv2.imwrite('oil_prev.png',cv2.cvtColor(im[::2,::2],cv2.COLOR_RGB2BGR))
