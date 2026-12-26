# Mineral resources of Eurth (IGS SIM 2026-13): metallogenic provinces and mineral deposits.
# Deposit models follow the USGS descriptive deposit models; each deposit type is placed where the
# geology of Eurth favours it (geologic units, provinces, plate setting, volcanoes, climate, sediments).
import numpy as np, json, cv2, os
exec(open('geo_model.py').read())
from scipy import ndimage as ndi
rng=np.random.default_rng(2026)
P=np.load('provinces.npy'); PDEF=json.load(open('provinces_def.json')); PI={p[0]:i+1 for i,p in enumerate(PDEF)}
PN=json.load(open('provinces_named.json'))
SED=np.load('sediment.npy')
u=lambda *c:np.isin(U,[UI[k] for k in c])
pv=lambda *c:np.isin(P,[PI[k] for k in c])
K=lambda *c:np.isin(CL,[kidx[k] for k in c if k in kidx])
LANDF=LAND&~ICE&~u('ICE','LK')
g=lambda m,s:ndi.gaussian_filter(m.astype(np.float32),s,mode=['nearest','wrap'])
tropic=K('Af','Am','Aw/As')
arid=K('BWh','BWk','BSh','BSk')
hyper=K('BWh','BWk')
ophi=LANDF&u('Mzo','Pzo','Czo')&(dConv<900)&(n3>0.6)                      # ophiolites along old sutures
green=LANDF&u('Ar')&(n1>0.25)                                              # greenstone belts in cratons
gran=LANDF&(u('Mzi')|(u('Pzo')&(n1>0.7))|(u('Pt')&(n2>1.0)))               # granites
# ---------------------------------------------------------------- commodities
# code: (name, group)
COM={
 'Fe':('Iron','fer'),'Mn':('Manganese','fer'),'Cr':('Chromium','fer'),'Ni':('Nickel','fer'),'Co':('Cobalt','fer'),
 'Mo':('Molybdenum','fer'),'W':('Tungsten','fer'),'V':('Vanadium','fer'),'Ti':('Titanium','fer'),
 'Cu':('Copper','base'),'Pb':('Lead','base'),'Zn':('Zinc','base'),'Sn':('Tin','base'),'Al':('Aluminium (bauxite)','base'),
 'Au':('Gold','prec'),'Ag':('Silver','prec'),'PGE':('Platinum and palladium','prec'),
 'Li':('Lithium','crit'),'REE':('Rare earths','crit'),'Gr':('Graphite','crit'),'Nb':('Niobium','crit'),'Ta':('Tantalum','crit'),
 'Ga':('Gallium','crit'),'Ge':('Germanium','crit'),'Sb':('Antimony','crit'),'Be':('Beryllium','crit'),
 'P':('Phosphate','fert'),'K':('Potash','fert'),'S':('Sulphur','fert'),
 'F':('Fluorite','ind'),'Ba':('Barite','ind'),'B':('Borates','ind'),'Tc':('Talc','ind'),'Kln':('Kaolin','ind'),
 'Fsp':('Feldspar','ind'),'Si':('Silica sand','ind'),'Mgs':('Magnesite','ind'),'Dt':('Diatomite','ind'),
 'NaCl':('Rock salt','salt'),'Gy':('Gypsum','salt'),'LiB':('Lithium brine','salt'),
 'Dia':('Diamonds','gem'),'Em':('Emeralds','gem'),'Rb':('Rubies and sapphires','gem'),'Jd':('Jade','gem'),
 'Ls':('Cement limestone','con'),'Mb':('Marble','con'),'Gn':('Granite (dimension stone)','con'),'Cl':('Clays','con'),
 'Hg':('Mercury','base'),'Bs':('Construction basalt and crushed stone','con'),'Pm':('Pumice, perlite and tuff','con'),
}
GROUPS=[('fer','Ferrous and alloy metals'),('base','Base metals'),('prec','Precious metals'),('crit','Critical and battery metals'),
        ('fert','Fertilisers'),('ind','Industrial minerals'),('salt','Salts and evaporites'),('gem','Gemstones'),('con','Construction materials')]
# ---------------------------------------------------------------- deposit types
# name, favourability, number, min spacing (px), main commodities [(code, probability)]
def F(m,s=3): f=g(m,s); return (f/max(f.max(),1e-6)).astype(np.float32)
T=[]
def typ(code,name,fav,n,sp,coms,prov=None):
    T.append(dict(code=code,name=name,fav=(np.clip(fav,0,None)*LANDF).astype(np.float32),n=n,sp=sp,coms=coms,prov=prov))
arcband=np.exp(-((dArc-130)/110)**2)
typ('PCD','Porphyry copper-molybdenum-gold',F(LANDF&(dConv<700))*(0.25+arcband)*(1+u('Mzi','Czv','Czo')),70,28,
    [('Cu',1),('Mo',.6),('Au',.5),('Ag',.2)],'Porphyry copper belts')
typ('EPI','Epithermal gold-silver',F(u('Czv'))*np.exp(-dArc/180)+0.3*F(u('Czv'))*np.exp(-dRiftV/120),45,22,
    [('Au',1),('Ag',.8),('Sb',.15)],'Porphyry copper belts')
typ('OGD','Orogenic and greenstone gold',F(green,4)+0.6*F(u('Pzo')&(n2>0.3),4),55,26,[('Au',1),('Ag',.15),('Sb',.2)],'Greenstone gold belts')
typ('VMS','Volcanogenic massive sulphide',0.8*F(green,4)+F(u('Pzo','Mzo')&(n1>0.2),4),40,26,[('Cu',1),('Zn',.9),('Pb',.4),('Ag',.5),('Au',.3)],'Greenstone gold belts')
typ('BIF','Banded iron formation',F(u('Pt','Ar')&(n4>0.3)&(n2>-0.2),5),40,34,[('Fe',1),('Mn',.15)],'Iron-ore shields')
typ('MNS','Sedimentary manganese',F(u('Pzs','Mzs')&(dAny>900)&(n3>0.4),5)*(0.5+F(u('Pt','Ar'),25)),14,40,[('Mn',1),('Fe',.3)],'Iron-ore shields')
typ('MVT','Sediment-hosted lead-zinc',F(u('Pzs','Mzs')&(dConv>500)&(n1>0.3),4)+0.5*F(pv('BA')&(n1>0.5),4),45,26,
    [('Zn',1),('Pb',.9),('Ag',.4),('Ba',.3),('F',.2),('Ga',.15),('Ge',.15)],'Sediment-hosted base metals')
typ('SCU','Sediment-hosted copper',F(pv('RF','BA')&(dD<500)&(n2>0.2),4)+0.6*F(u('Pzs')&(n3>0.8),4),24,30,[('Cu',1),('Co',.5),('Ag',.3)],'Sediment-hosted base metals')
lipf=F((LIPm>0)|u('Mzb'),4)
typ('NPG','Magmatic nickel-copper-PGE',lipf+0.7*F(green&(n2>0.6),4)+0.5*F(u('Ar','Pt')&(n3>1.1),4),24,34,
    [('Ni',1),('Cu',.7),('PGE',.6),('Co',.4),('Cr',.15),('V',.15)],'Magmatic nickel and PGE')
typ('CHR','Chromite (ophiolites and layered intrusions)',F(ophi,3)+0.4*F(u('Ar')&(n3>1.2),4),24,30,[('Cr',1),('PGE',.2)],'Magmatic nickel and PGE')
typ('LAT','Lateritic nickel-cobalt',F(ophi,4)*F(tropic|K('Cwa','Cfa'),6),14,26,[('Ni',1),('Co',.7)],'Tropical weathering (bauxite, laterite)')
typ('BAU','Bauxite',F(tropic&(pv('SH','PL')|u('Mzb'))&(LV<=3),6)*(0.4+F(LV==2,6)),30,30,[('Al',1),('Ga',.25)],'Tropical weathering (bauxite, laterite)')
typ('SNW','Tin-tungsten granites',F(gran,4)*(0.4+F(u('Pzo','Mzo','Mzi'),8)),36,26,[('Sn',.8),('W',.8),('Mo',.2),('Be',.2),('F',.25)],'Tin-tungsten granite belts')
typ('PEG','Rare-metal pegmatites',F(gran&u('Pt','Ar','Pzo'),5)+0.6*F(u('Pt')&(n2>0.9),5),30,28,[('Li',1),('Ta',.6),('Be',.4),('Fsp',.3),('Nb',.25)],'Tin-tungsten granite belts')
cfav=F((dD<350)&LANDF,6)*F(u('Pt','Ar','Pzs')|(dD<150),8)+0.5*F((dHot<250)&u('Pt','Ar','Pzs'),6)
typ('CRB','Carbonatite and alkaline complexes',cfav,16,50,[('REE',1),('Nb',.7),('P',.3),('F',.3),('Ti',.2)],'Rift alkaline and carbonatite')
typ('KIM','Kimberlite diamonds',F(u('Ar')&(dAny>1600)&(n2>-0.4),8),26,30,[('Dia',1)],'Diamond cratons')
typ('TIV','Titanium-vanadium magnetite',F(u('Pt','Ar')&(n1>0.9),4)+0.4*lipf,14,40,[('Ti',1),('V',.8),('Fe',.6)],'Iron-ore shields')
typ('HMS','Heavy-mineral sands',F(u('Qa')&(dCoast<40)&(F(u('Pt','Ar','Mzi','Pzo'),40)>0.15),3)*(0.3+F(tropic|K('Cfa','Cfb','Csa','BSh'),6)),18,40,
    [('Ti',1),('REE',.3),('Sn',.15),('Au',.1)],None)
typ('GRA','Graphite (high-grade metamorphic rocks)',F(u('Pt')&(n3>0.6),4)+0.3*F(u('Pzo')&(n3>1.0),4),20,34,[('Gr',1)],None)
evap=F(u('Pzs','Mzs','Ns')&(n2>0.1),5)*(0.35+F(arid,8))+0.6*F(pv('BA','RF')&arid,6)
typ('EVP','Marine evaporites (salt and potash)',evap,30,34,[('NaCl',1),('K',.5),('Gy',.6),('S',.15)],'Evaporite and brine basins')
salar=F(hyper&(LV>=3)&(dArc<700),4)+0.5*F(hyper&pv('RF','BA'),5)
typ('SAL','Salt-lake brines (salars)',salar,16,30,[('LiB',1),('B',.6),('K',.4),('NaCl',.3)],'Evaporite and brine basins')
typ('PHO','Sedimentary phosphate',F(u('Mzs','Ns','Pzs')&(dCoast<700),5)*np.clip((48-np.abs(lat))/20,0.2,1)*(0.3+F(arid,8)),18,36,[('P',1),('V',.1),('REE',.1)],'Phosphate basins')
typ('SKN','Skarn deposits (iron, tungsten, copper)',F(gran&(dConv<1300),3)*F(u('Mzs','Pzs','Czo','Mzo'),10),20,30,[('W',.7),('Fe',.6),('Cu',.5),('Zn',.3),('Mo',.2)],None)
typ('EPF','Fluorite-barite veins',F((dD<500)|u('Pzs','Mzs'),6)*F(n1>0.8,3),18,34,[('F',1),('Ba',.7),('Pb',.2)],None)
typ('SBX','Antimony veins',F(u('Pzo','Mzo','Czo')&(n3>0.9),3),12,36,[('Sb',1),('Au',.3),('W',.2)],None)
typ('ULT','Magnesite and talc (ultramafic rocks)',F(ophi,3)+0.3*F(u('Pzo')&(n2>1.0),3),16,32,[('Mgs',.8),('Tc',.7),('Jd',.15)],None)
typ('KAO','Kaolin (weathered granite)',F(gran,4)*(0.3+F(tropic|K('Cfa','Cfb','Cwa'),6)),14,36,[('Kln',1),('Fsp',.3)],None)
typ('BOR','Borates (volcanic lake basins)',F(arid&(dArc<500)&pv('BA','RF','CO'),4)+0.4*F(arid&(dRiftV<300),4),10,40,[('B',1),('LiB',.3)],'Evaporite and brine basins')
typ('DIA','Diatomite (volcanic lakes)',F(u('Czv')&(n2>0.3),3),10,40,[('Dt',1)],None)
typ('SIS','Silica sand',F(u('Qa','Qe','Pzs')&(n3>0.5),4),12,46,[('Si',1)],None)
typ('EME','Emerald (black shale and schist)',F(u('Pzo','Mzo','Czo')&(n4>0.6)&(n1>0.6),3),9,50,[('Em',1),('Be',.4)],None)
typ('RUB','Ruby and sapphire (marble and basalt fields)',F(u('Pzo','Czo')&(n2>0.9),3)+0.5*F(u('Czv','Mzb')&(n3>0.9),3),12,44,[('Rb',1)],None)
typ('JAD','Jade (serpentinite in subduction belts)',F(ophi&(dConv<450),3),8,50,[('Jd',1)],None)
typ('ALD','Alluvial diamonds',F(u('Qa')&(F(u('Ar'),60)>0.2),3),10,40,[('Dia',1),('Au',.2)],'Diamond cratons')
typ('LST','Cement limestone',F(u('Mzs','Pzs')&(n1>0.2),4),18,46,[('Ls',1),('Cl',.4),('Gy',.2)],None)
typ('MAR','Marble',F(u('Pzo','Mzo')&(n4>0.2),3),10,50,[('Mb',1)],None)
typ('GNS','Granite (dimension stone)',F(gran|(u('Pt','Ar')&(n2>0.8)),4),10,50,[('Gn',1),('Fsp',.3)],None)
typ('CLY','Brick and ceramic clays',F(u('Qa','Ns')&(LV<=2),4),10,50,[('Cl',1)],None)
# ---------------------------------------------------------------- sampling
OCC=np.zeros((H,W),np.uint8)
DEPS=[]
yy,xx=np.mgrid[0:H,0:W]
cosl=np.cos(np.radians(lat))
# richer endowment on the Argis (Argic plate) and Aurelia (Aurelian plate) continents
PLT=np.load('F.npy')                                # plate ids (F is reused above for favourability)
REG={'Argis':LANDF&(PLT==1),'Aurelia':LANDF&(PLT==48)}
GLOBAL_X=1.8; REG_X={'Argis':0.4,'Aurelia':0.3}        # extra deposits, as a share of each type's global number
# North Aurelian Bauxite Province: lateritic bauxite on savanna plains and plateaus of the stable shield and platform
# (like Guinea and Weipa), and karst bauxite on limestone in the Mediterranean belt (like Jamaica)
NAUR=LANDF&(PLT==48)&(lat>-20)
stable=u('Pt','Ar','Pzs','Mzs','Mzb','Ns','Qa')|pv('SH','PL','LP','BA')
typ('BAN','Lateritic bauxite (North Aurelian province)',F(NAUR&K('Aw/As','Am','Af')&(LV>=1)&(LV<=3)&stable,4)*(0.5+F(LV==2,5)),8,16,
    [('Al',1),('Ga',.45),('Fe',.1)],'Tropical weathering (bauxite, laterite)')
T[-1]['wc']=0.22; T[-1]['md']=0.45
typ('BAK','Karst bauxite on limestone',F(NAUR&K('Csa','Csb','Cwa','Aw/As')&(u('Mzs','Pzs','Czo')|(n1>0.6))&(LV<=3),4),3,24,
    [('Al',1),('Ga',.3)],'Tropical weathering (bauxite, laterite)')
T[-1]['wc']=0.15; T[-1]['md']=0.45
def sample(t,f,n,mine):
    f=np.where(f>0.12*f.max(),f,0)**1.6
    flat=f.ravel(); s_=flat.sum()
    if s_<=0 or n<=0: return 0
    cand=rng.choice(flat.size,size=n*60,replace=True,p=flat/s_); got=0
    for c in cand:
        y,x=divmod(int(c),W)
        if mine[y,x] or OCC[y,x]: continue
        fv=t['fav'][y,x]
        r=rng.random(); wc=t.get('wc',0.07)+0.10*fv; md=t.get('md',0.30)
        cls=3 if r<wc else (2 if r<wc+md else 1)
        coms=[k for k,pr in t['coms'] if rng.random()<pr] or [t['coms'][0][0]]
        if t['coms'][0][0] not in coms: coms=[t['coms'][0][0]]+coms
        DEPS.append(dict(x=x,y=y,type=t['code'],cls=cls,coms=coms,lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180)))
        cv2.circle(mine,(x,y),int(t['sp']*0.8),1,-1); cv2.circle(OCC,(x,y),5,1,-1)
        got+=1
        if got>=n: break
    return got
for t in T:
    mine=np.zeros((H,W),np.uint8)
    f=t['fav']*cosl                                   # equal-area sampling
    sample(t,f,int(round(t['n']*GLOBAL_X)),mine)
    for rn,m in REG.items():
        fr=f*m
        if fr.max()<=0.12*f.max(): fr=f*m*0+t['fav']*cosl*g(m,2)*0.5+fr   # keep weak but plausible sites
        sample(t,fr,int(round(t['n']*REG_X[rn])),mine)
# ---------------------------------------------------------------- fill empty land
# Large stretches of land without any known deposit look unexplored: add the deposit type best suited to the local
# geology wherever a point of a large landmass lies more than ~450 km from the nearest deposit.
UNITTYPE={'Pt':'BIF','Ar':'OGD','Pzs':'MVT','Mzs':'LST','Ns':'EVP','Qa':'CLY','Qe':'SIS','Qg':'SIS','Czv':'EPI','Mzb':'NPG',
          'Mzi':'SNW','Czo':'PCD','Mzo':'VMS','Pzo':'OGD'}
TI={t['code']:t for t in T}
_ll,_n=ndi.label(LANDF,structure=np.ones((3,3))); _sz=np.r_[0,ndi.sum(np.ones((H,W)),_ll,range(1,_n+1))]
BIG=LANDF&(_sz[_ll]>3000)
q=4; Hq,Wq=H//q,W//q
bigq=cv2.resize(BIG.astype(np.uint8),(Wq,Hq),interpolation=cv2.INTER_NEAREST)>0
depq=np.zeros((Hq,Wq),np.uint8)
for d in DEPS: depq[d['y']//q,d['x']//q]=1
added=0
while True:
    dist_=ndi.distance_transform_edt(depq==0)*q
    dist_[~bigq]=0
    k=int(np.argmax(dist_)); yq,xq=divmod(k,Wq)
    if dist_[yq,xq]<45: break
    # best spot nearby: highest summed relative favourability within the gap
    y,x=yq*q+q//2,xq*q+q//2
    rel={t['code']:t['fav'][y,x]/max(t['fav'].max(),1e-6) for t in T if t['code'] not in ('BAN','BAK')}
    code=max(rel,key=rel.get)
    if rel[code]<0.05:
        uc=next((c for c,i in UI.items() if i==U[y,x]),'Pt'); code=UNITTYPE.get(uc,'OGD')
    t=TI[code]; fv=t['fav'][y,x]
    r=rng.random(); cls=3 if r<0.04 else (2 if r<0.30 else 1)
    coms=[c for c,pr in t['coms'] if rng.random()<pr] or [t['coms'][0][0]]
    if t['coms'][0][0] not in coms: coms=[t['coms'][0][0]]+coms
    DEPS.append(dict(x=x,y=y,type=code,cls=cls,coms=coms,lat=float(lat[y,x]),lon=float((x+0.5)/W*360-180),fill=True))
    depq[yq,xq]=1; added+=1
print('gap-fill deposits',added)
# ---------------------------------------------------------------- manual adjustments (lore requests)
# (from (x, y), deposit type, to (x, y)) on the 4000 x 2000 grid
MOVES=[((1172,1345),'BIF',(1201,1347)),   # Nova Occidentalis: iron deposit moved to its new province (Dec 2026)
      ]
for (fx,fy),tc,(tx,ty) in MOVES:
    # the deposit of that type nearest to the old position (within ~800 km); if none, a world-class one is created
    c=sorted([d for d in DEPS if d['type']==tc and (d['x']-fx)**2+(d['y']-fy)**2<80**2],key=lambda d:(-d['cls'],(d['x']-fx)**2+(d['y']-fy)**2))
    if c: d=c[0]
    else:
        t=next(q for q in T if q['code']==tc); d=dict(type=tc,coms=[t['coms'][0][0]]); DEPS.append(d)
    d['cls']=3; d['x'],d['y']=tx,ty; d['lat']=float(lat[ty,tx]); d['lon']=float((tx+0.5)/W*360-180); d['moved']=True
# ---------------------------------------------------------------- approved catalogue
# The catalogue approved before the lore basins (minerals_base.json) is kept everywhere except Ionio, where the
# deposits of this run (on the Texas-type basin) are added to the earlier ones.
import os as _os
if _os.path.exists('minerals_base.json'):
    _TER=json.load(open('territories.json')); _m=np.zeros((H,W),np.uint8)
    cv2.fillPoly(_m,[np.round(np.array(_TER['ionio'])).astype(np.int32).reshape(-1,1,2)],1)
    _ION=cv2.dilate(_m,np.ones((7,7),np.uint8))>0
    _base=json.load(open('minerals_base.json'))['DEPS']
    _new=[d for d in DEPS if _ION[d['y'],d['x']]]
    _old=[d for d in _base if _ION[d['y'],d['x']]]                       # all approved deposits of Ionio are kept
    for d in _new:                                                       # a new deposit too close to an approved one is nudged
        for q in _old:
            dx,dy=d['x']-q['x'],d['y']-q['y']; r=(dx*dx+dy*dy)**0.5
            if r<7:
                ux,uy=(dx/r,dy/r) if r>0 else (1.0,0.0)
                nx,ny=int(round(q['x']+ux*8)),int(round(q['y']+uy*8))
                if LANDF[ny,nx]: d['x'],d['y']=nx,ny; d['lat']=float(lat[ny,nx]); d['lon']=float((nx+0.5)/W*360-180)
    DEPS=[d for d in _base if not _ION[d['y'],d['x']]]+_old+_new
    print('approved catalogue kept; Ionio deposits from this run:',sum(_ION[d['y'],d['x']] for d in DEPS))
# ---------------------------------------------------------------- volcanogenic beryllium (Spor Mountain type)
# Bertrandite in fluorine-rich rhyolitic tuffs of extensional volcanic fields (like Spor Mountain, Utah): beryllium is
# the main commodity. Added after the approved catalogue with its own random stream, so nothing else moves.
_r2=np.random.default_rng(1777)
bet=F(u('Czv','Czo','Mzi')&((dRiftV<600)|((dArc>150)&(dArc<1000))),10)*(0.5+F(u('Czv'),12))*(0.45+F(arid,8))*LANDF*cosl
_flat=np.where(bet>0.12*bet.max(),bet,0).ravel()**1.5
if _flat.sum()>0:
    _bet=[]
    for c in _r2.choice(_flat.size,size=4000,p=_flat/_flat.sum()):
        y,x=divmod(int(c),W)
        if any((y-q['y'])**2+(x-q['x'])**2<45**2 for q in _bet): continue
        if any((y-q['y'])**2+(x-q['x'])**2<5**2 for q in DEPS): continue
        _bet.append(dict(x=x,y=y,fv=float(bet[y,x])))
        if len(_bet)==10: break
    _bet.sort(key=lambda q:-q['fv'])
    for i,q in enumerate(_bet):
        cls=3 if i<2 else (2 if i<5 else 1)
        coms=['Be']+(['F'] if _r2.random()<0.7 else [])+(['Li'] if _r2.random()<0.2 else [])
        DEPS.append(dict(x=q['x'],y=q['y'],type='BET',cls=cls,coms=coms,lat=float(lat[q['y'],q['x']]),lon=float((q['x']+0.5)/W*360-180)))
    T.append(dict(code='BET',name='Volcanogenic beryllium (bertrandite in rhyolitic tuff)',fav=bet.astype(np.float32),n=0,sp=60,coms=[('Be',1),('F',.7),('Li',.2)],prov=None))
    print('beryllium deposits (Spor Mountain type):',len(_bet))
# ---------------------------------------------------------------- lore deposits (requests of the community)
# Deposits added at a nation's request where the geology allows them. Umikyo (Mikochi) stands on an island of
# Proterozoic crystalline basement: native-silver veins in gneiss, like Kongsberg (Norway), are a fair fit there.
# Sunseong: its eastern desert (Gimyong) is aeolian sand over Proterozoic basement and felsic volcanics, the setting of
# Olympic Dam (Australia): an iron oxide-copper-gold breccia (uranium is a by-product, mapped on SIM 2026-14b), plus dune silica sand.
LORE_ADD=[dict(x=817,y=1027,type='AGV',cls=2,coms=['Ag','Cu'],note='Umikyo silver veins (Mikochi, Dec 2026)'),
          dict(x=3608,y=551,type='IOC',cls=2,coms=['Cu','Fe','Au','Ag'],note='Gimyong desert IOCG-U (Sunseong, Dec 2026)'),
          dict(x=3594,y=546,type='SIS',cls=1,coms=['Si'],note='Gimyong dune sand (Sunseong, Dec 2026)'),
          # Sunseong's basement keeps old (Proterozoic) volcanic belts and intrusions: volcanogenic massive sulphides
          # (Cu-Zn-Ag-Au with sulphur, like Flin Flon), magmatic Ni-Cu (like Thompson/Voisey's Bay) and lithium pegmatites
          dict(x=3582,y=540,type='VMS',cls=2,coms=['Cu','Zn','Ag','Au','S'],note='Sunseong volcanogenic massive sulphide (Dec 2026)'),
          dict(x=3583,y=558,type='NPG',cls=2,coms=['Ni','Cu','Co','S'],note='Sunseong magmatic nickel-copper (Dec 2026)'),
          dict(x=3563,y=552,type='PEG',cls=2,coms=['Li','Ta','Be'],note='Sunseong lithium pegmatite (Dec 2026)'),
          # Esonice: above an active subduction zone (earthquakes to ~550 km) with ophiolites and granites, like Myanmar/Japan
          dict(x=683,y=879,type='JAD',cls=3,coms=['Jd'],note='Esonice jadeite, Hpakant type (Dec 2026)'),
          dict(x=692,y=893,type='JAD',cls=2,coms=['Jd'],note='Esonice jadeite (Dec 2026)'),
          dict(x=706,y=870,type='EPI',cls=3,coms=['Au','Ag'],note='Esonice epithermal gold, Hishikari type (Dec 2026)'),
          dict(x=673,y=882,type='OGD',cls=2,coms=['Au','Ag'],note='Esonice orogenic gold (Dec 2026)'),
          # Orioni: Paleozoic orogenic belt against Proterozoic basement between O'polis and the Kojoyi Canyon massif
          dict(x=3585,y=790,type='OGD',cls=3,coms=['Au','Ag'],note="Kojoyi Canyon orogenic gold, near O'polis (Orioni, Dec 2026)"),
          dict(x=3603,y=770,type='OGD',cls=2,coms=['Au'],note='Kojoyi massif orogenic gold (Orioni, Dec 2026)'),
          # Kalei: two Proterozoic shields in a dry climate, like Western Australia's Pilbara and Yilgarn
          dict(x=1030,y=645,type='BIF',cls=3,coms=['Fe'],note='Kalei western shield iron, Hamersley type (Dec 2026)'),
          dict(x=1062,y=641,type='BIF',cls=2,coms=['Fe','Mn'],note='Kalei western shield iron (Dec 2026)'),
          dict(x=1112,y=686,type='BIF',cls=3,coms=['Fe'],note='Kalei eastern shield iron (Dec 2026)'),
          dict(x=1104,y=730,type='PEG',cls=3,coms=['Li','Ta','Sn'],note='Kalei southeast lithium pegmatite, Greenbushes type (Dec 2026)'),
          dict(x=1094,y=719,type='CRB',cls=2,coms=['REE','Nb','P'],note='Kalei southeast rare-earth carbonatite, Mount Weld type (Dec 2026)'),
          # Marchyydion: a Paleozoic orogenic belt against Proterozoic basement (copper already in its massive sulphides)
          dict(x=1904,y=239,type='OGD',cls=3,coms=['Au','Ag'],note='Marchyydion orogenic gold, Sukhoi Log type (Dec 2026)'),
          dict(x=1822,y=275,type='OGD',cls=2,coms=['Au','Sb'],note='Marchyydion orogenic gold (Dec 2026)'),
          # Sonnenland: a flood-basalt island over Proterozoic basement; native copper in the basalt lavas, like Keweenaw (Michigan)
          dict(x=1960,y=575,type='BCU',cls=3,coms=['Cu','Ag'],note='Sonnenland native copper in flood basalts, Keweenaw type (Dec 2026)'),
          # Kíziáuke: mainland above a subduction zone (earthquakes to ~500 km); oceanic-plateau islands; a Bermuda-type islet
          dict(x=1405,y=1424,type='EPI',cls=2,coms=['Au','Ag','S'],note='Kíziáuke epithermal gold-silver with sulphur, near the volcanic islet (Dec 2026)'),
          dict(x=1368,y=1452,type='SNW',cls=2,coms=['Sn','W','Ag','Zn'],note='Kíziáuke back-arc tin-tungsten-silver, Bolivian type (Dec 2026)'),
          dict(x=1573,y=1497,type='BAS',cls=2,coms=['Bs'],note='Kíziáuke plateau basalt for construction (Dec 2026)'),
          dict(x=1553,y=1490,type='BAS',cls=1,coms=['Bs'],note='Kíziáuke plateau basalt for construction (Dec 2026)'),
          dict(x=1709,y=1341,type='PHO',cls=1,coms=['P','Ls'],note='Kíziáuke northeastern islet: guano phosphate and reef limestone (Dec 2026)'),
          # Aurora: the eastern coast on the shoulder of the Hei Sea rift; a Proterozoic basement inland
          dict(x=958,y=705,type='EVP',cls=2,coms=['NaCl','K','Gy'],note='Aurora rift evaporites, Red Sea type (Dec 2026)'),
          dict(x=944,y=681,type='SCU',cls=2,coms=['Cu','Ag'],note='Aurora red-bed copper, Kupferschiefer type (Dec 2026)'),
          dict(x=956,y=713,type='MVT',cls=2,coms=['Zn','Pb','Ag'],note='Aurora SEDEX lead-zinc-silver in rift sediments (Dec 2026)'),
          dict(x=927,y=702,type='BIF',cls=2,coms=['Fe'],note='Aurora interior iron on the Proterozoic basement (Dec 2026)'),
          dict(x=916,y=694,type='OGD',cls=2,coms=['Au','Ag'],note='Aurora interior gold on the Proterozoic basement (Dec 2026)'),
          # Tazuaq (prospective NPC, unclaimed land south of Kalei): salt flats in the Adjalay and Kheyako desert, clays in the east
          dict(x=1020,y=786,type='SAL',cls=2,coms=['NaCl','LiB','B'],note='Tazuaq desert salt flats (Dec 2026)'),
          dict(x=1035,y=805,type='KAO',cls=2,coms=['Kln','Cl'],note='Tazuaq kaolin and clays (Dec 2026)'),
          # Baltica: volcanic arc of the Visagris peninsula (south) and back-arc of the north
          dict(x=1558,y=573,type='PUM',cls=2,coms=['Pm'],note='Baltica Visagris volcano: pumice, perlite and tuff (Dec 2026)'),
          dict(x=1532,y=530,type='SKN',cls=2,coms=['Fe','Cu'],note='Baltica northern iron-copper skarn (Dec 2026)'),
          # Tagmatium: subduction-related mountains in the west (copper, mercury, iron oxides, silver, pyrite), iron in the
          # northern basement, karst bauxite on the Mesozoic limestones by Adramittion, Europatorion and Tagmatka
          dict(x=2934,y=430,type='HGE',cls=2,coms=['Hg','Sb'],note='Tagmatium western mountains: hot-spring mercury (Dec 2026)'),
          dict(x=2928,y=402,type='SKN',cls=2,coms=['Fe','Cu'],note='Tagmatium western mountains: magnetite-copper skarn (Dec 2026)'),
          dict(x=2974,y=406,type='BIF',cls=2,coms=['Fe'],note='Tagmatium northern basement: iron ore (Dec 2026)'),
          dict(x=2982,y=468,type='BAK',cls=2,coms=['Al'],note='Tagmatium, Adramittion: karst bauxite (Dec 2026)'),
          dict(x=3025,y=515,type='BAK',cls=2,coms=['Al'],note='Tagmatium, Europatorion: karst bauxite (Dec 2026)'),
          dict(x=3070,y=528,type='BAK',cls=1,coms=['Al'],note='Tagmatium, Tagmatka: karst bauxite (Dec 2026)')]
# changes to existing deposits: (x, y, type) -> new fields
LORE_MOD=[((698,875,'PCD'),dict(coms=['Cu','Au','Mo'],note='Esonice porphyry: gold raised (Dec 2026)')),
          ((1092,656,'MNS'),dict(cls=2,coms=['Mn','Fe','P'],note='Kalei river-basin sedimentary Mn with iron and phosphate (Dec 2026)')),
          ((1401,1433,'PCD'),dict(cls=2,coms=['Cu','Mo','Au'],note='Kíziáuke porphyry raised to Cu-Mo-Au (Dec 2026)')),
          ((1545,577,'PCD'),dict(cls=2,coms=['Cu','Mo','Au'],note='Baltica Visagris porphyry raised (Dec 2026)')),
          ((1550,574,'EPI'),dict(coms=['Au','Ag','S'],note='Baltica Visagris epithermal with sulphur (Dec 2026)')),
          ((1552,545,'SNW'),dict(coms=['Sn','W','Ag','Be'],note='Baltica back-arc tin-tungsten with silver (Dec 2026)')),
          ((1470,588,'PCD'),dict(cls=3,coms=['Cu','Au','Mo'],note='Baltica Ferrefaalerhafen porphyry, fastest subduction on Eurth (Dec 2026)')),
          ((1463,593,'EPI'),dict(cls=2,coms=['Au','Ag','S'],note='Baltica Ferrefaalerhafen epithermal (Dec 2026)')),
          ((2956,413,'VMS'),dict(coms=['Cu','Ag','S'],note='Tagmatium massive sulphide with pyrite (Dec 2026)')),
          ((2921,464,'EPI'),dict(cls=2,coms=['Ag','Au','Hg'],note='Tagmatium western mountains: silver-gold-mercury veins (Dec 2026)'))]
_bsm=(F(u('Pt','Ar'),4)*LANDF).astype(np.float32)
T.append(dict(code='AGV',name='Silver veins in crystalline basement (Kongsberg type)',fav=_bsm,
              n=0,sp=40,coms=[('Ag',1),('Cu',.3)],prov=None))
T.append(dict(code='BCU',name='Native copper in flood basalts (Keweenaw type)',fav=_bsm,n=0,sp=40,coms=[('Cu',1),('Ag',.4)],prov=None))
T.append(dict(code='BAS',name='Construction basalt and crushed stone',fav=_bsm,n=0,sp=40,coms=[('Bs',1)],prov=None))
T.append(dict(code='PUM',name='Pumice, perlite and tuff (volcanic arcs)',fav=_bsm,n=0,sp=40,coms=[('Pm',1)],prov=None))
T.append(dict(code='HGE',name='Mercury (hot-spring and Almadén type)',fav=_bsm,n=0,sp=40,coms=[('Hg',1),('Sb',.4)],prov=None))
T.append(dict(code='IOC',name='Iron oxide-copper-gold (Olympic Dam type; uranium by-product)',fav=_bsm,
              n=0,sp=40,coms=[('Cu',1),('Fe',.8),('Au',.6),('Ag',.4)],prov=None))
for q in LORE_ADD:
    if not LANDF[q['y'],q['x']]:                                         # tiny islands: snap to the nearest land cell
        _c=[(abs(dx)+abs(dy),q['x']+dx,q['y']+dy) for dy in range(-4,5) for dx in range(-4,5) if LANDF[q['y']+dy,q['x']+dx]]
        if _c: _,q['x'],q['y']=min(_c)                                    # islets below the model's resolution stay as mapped
    DEPS.append(dict(q,lat=float(lat[q['y'],q['x']]),lon=float((q['x']+0.5)/W*360-180),lore=True))
for (mx,my,mt),ch in LORE_MOD:
    _d=[d for d in DEPS if (d['x'],d['y'],d['type'])==(mx,my,mt)]
    if len(_d)!=1 and os.path.exists('min_record_2026.json'): continue   # review Z5: the record holds them
    assert len(_d)==1,(mx,my,mt)
    _d[0].update(ch); _d[0]['lore']=True
# ---------------------------------------------------------------- metallogenic provinces (background)
PROVS=['Porphyry copper belts','Greenstone gold belts','Iron-ore shields','Sediment-hosted base metals','Magmatic nickel and PGE',
       'Tin-tungsten granite belts','Rift alkaline and carbonatite','Diamond cratons','Tropical weathering (bauxite, laterite)',
       'Evaporite and brine basins','Phosphate basins']
PCOL=['#f0a88f','#f3d46b','#c99aa8','#a8cc9c','#9fb8e0','#c9a8dd','#ec9ec8','#bdbdbd','#e8b98a','#b9d7ea','#cfdc8e']
score=np.zeros((len(PROVS),H,W),np.float32)
for t in T:                                           # provinces follow the favourable geology of their deposit types
    if t['prov'] is None: continue
    k=PROVS.index(t['prov']); f=t['fav']/max(t['fav'].max(),1e-6)
    score[k]=np.maximum(score[k],f)
for k in range(len(PROVS)):
    sk=g(score[k],7); dens=np.zeros((H,W),np.float32)
    for d in DEPS:                                    # and are confirmed by known deposits
        t=next(q for q in T if q['code']==d['type'])
        if t['prov']==PROVS[k]: cv2.circle(dens,(d['x'],d['y']),3,float(d['cls']),-1)
    dens=g(dens,22); dens/=max(dens.max(),1e-6)
    score[k]=sk*np.clip(dens*4,0,1)
MP=np.where(score.max(0)>0.12,score.argmax(0)+1,0).astype(np.uint8)
best=np.zeros((H,W),np.float32); arg=MP.copy()
for k in range(0,len(PROVS)+1):
    c=cv2.boxFilter((MP==k).astype(np.float32),-1,(21,21),normalize=False); upd=c>best; best[upd]=c[upd]; arg[upd]=k
MP=arg
MP[~LANDF]=0
for k in range(1,len(PROVS)+1):                       # drop specks
    lab,n=ndi.label(MP==k)
    if n:
        sz=ndi.sum(np.ones((H,W)),lab,range(1,n+1)); MP[np.isin(lab,1+np.where(sz<900)[0])]=0
# review Z1: the metallogenic provinces are part of the record (min_provinces_2026.npy, those published on 24 December
# 2026), since they follow the geology and the deposits of the run
if os.path.exists('min_provinces_2026.npy'): MP=np.load('min_provinces_2026.npy').astype(np.uint8)
elif os.environ.get('IGS_NEW_RECORD','0') in ('','0'):
    raise SystemExit('min_model: min_provinces_2026.npy is missing (review Z12); set IGS_NEW_RECORD=1 to draw new provinces')
# ---------------------------------------------------------------- marine minerals
oc=~(LAND|ICE)&~u('LK')
NOD=oc&OMf&(AGEf>35)&(SED<0.6)&(np.abs(lat)<38+8*n2)&(ndi.distance_transform_edt(~(LAND|ICE))*KM>1000)&(n4+0.5*n1>0.75)
NOD=g(NOD,6)>0.5
NOD=ndi.binary_opening(NOD,iterations=6)
lab,n=ndi.label(NOD); sz=ndi.sum(np.ones((H,W)),lab,range(1,n+1)) if n else []
NOD=np.isin(lab,1+np.where(np.array(sz)>4000)[0]) if n else NOD
SMS=[]
ridge=np.zeros((H,W),np.uint8)
for r_ in D['RIDGE']:
    pp=np.array(r_['xy'],float).reshape(-1,2)
    if len(pp)==1: cv2.circle(ridge,(int(pp[0,0]),int(pp[0,1])),1,1,-1)
    else: cv2.polylines(ridge,[np.round(pp).astype(np.int32).reshape(-1,1,2)],False,1,2)
if ridge.sum()==0: ridge=(BM['D']>0)&oc
ys,xs=np.nonzero(ridge&oc)
if len(ys):
    occ=np.zeros((H,W),np.uint8)
    for i in rng.permutation(len(ys))[:4000]:
        y,x=ys[i],xs[i]
        if occ[y,x]: continue
        SMS.append(dict(x=int(x),y=int(y))); cv2.circle(occ,(int(x),int(y)),120,1,-1)
        if len(SMS)>=26: break
CRU=[]
for h_ in D['HOT']:
    pts=[q for q in h_['track'] if q[0]>20]
    for q in pts[::max(1,len(pts)//2)][:2]:
        x,y=int(q[1]+rng.normal(0,14)),int(q[2]+rng.normal(0,14))
        if 0<=x<W and 0<=y<H and oc[y,x]: CRU.append(dict(x=x,y=y))
# ---------------------------------------------------------------- lore seafloor resources (requests of the community)
# Kíziáuke: cobalt-rich Fe-Mn crusts on the flanks of the plateau islands and of the northeastern islet, seafloor massive
# sulphides at the southern islets (a leaky transform), and a polymetallic-nodule field on the abyssal plain south of them.
for x,y in [(1538,1501),(1588,1481),(1718,1350)]: CRU.append(dict(x=x,y=y,lore=True))
for x,y in [(1511,1629),(1528,1603)]: SMS.append(dict(x=x,y=y,lore=True))
# Aurora: metal-bearing brines and sediments in the deepest trough of the Hei Sea rift (Atlantis II Deep type) and
# hydrothermal sulphides farther out along the rift axis
for x,y in [(995,707),(1012,722)]: SMS.append(dict(x=x,y=y,lore=True))
_yy,_xx=np.mgrid[1630:1750,1470:1630]; _t=np.radians(-15)
_u=((_xx-1545)*np.cos(_t)+(_yy-1690)*np.sin(_t))/48; _v=(-(_xx-1545)*np.sin(_t)+(_yy-1690)*np.cos(_t))/26
_nz=ndi.gaussian_filter(np.random.default_rng(1855).normal(size=(120,160)),6); _nz/=np.abs(_nz).max()
_nd=np.zeros((H,W),bool); _nd[1630:1750,1470:1630]=np.hypot(_u,_v)<0.9+0.35*_nz
_nd=ndi.binary_opening(_nd,iterations=2)
NOD|=_nd&oc&(ndi.distance_transform_edt(~(LAND|ICE))>25)
# fifth review Y4: the deposits, the seafloor sulphides and the cobalt crusts are a record: those published on 24 December
# 2026 are read back (min_record_2026.json), so a change of the climate or the geology does not redraw them
if os.path.exists('min_record_2026.json'):
    _rm=json.load(open('min_record_2026.json'))
    # review Z5: the lore deposits come from this run's lore lists, so a new or changed request takes effect; the rest is
    # the record
    # review Z9: each lore entry takes its place in the record's order (so the drawing order, and the picture, stay), new
    # lore entries go at the end
    def _merge(rec, run):
        key=lambda d:(d['x'],d['y'],d.get('type'))
        lr={key(d):d for d in run if d.get('lore')}; out=[]
        for d in rec:
            if d.get('lore'):
                if key(d) in lr: out.append(lr.pop(key(d)))
            else: out.append(d)
        return out+list(lr.values())
    DEPS=_merge(_rm['DEPS'],DEPS); SMS=_merge(_rm['SMS'],SMS); CRU=_merge(_rm['CRU'],CRU)
elif os.environ.get('IGS_NEW_RECORD','0') in ('','0'):
    raise SystemExit('min_model: min_record_2026.json is missing (review Z4); set IGS_NEW_RECORD=1 to draw a new catalogue')
# ---------------------------------------------------------------- names & stats
pcent=[(q['x'],q['y'],q['name']) for q in PN]
def near_prov(x,y):
    d=[((x-a)**2+(y-b)**2,nm) for a,b,nm in pcent]; return min(d)[1]
WC=[d for d in DEPS if d['cls']==3]
for d in WC: d['prov']=near_prov(d['x'],d['y'])
tn={t['code']:t['name'] for t in T}
cnt={gk:[0,0,0] for gk,_ in GROUPS}
for d in DEPS: cnt[COM[d['coms'][0]][1]][d['cls']-1]+=1
cc={}
for d in DEPS:
    for c in d['coms']: cc[c]=cc.get(c,0)+1
st=dict(n=len(DEPS),groups=cnt,com=cc,types={t['code']:t['name'] for t in T},nod=float(100*(NOD*cosl).sum()/(oc*cosl).sum()),
        sms=len(SMS),cru=len(CRU))
json.dump(dict(DEPS=DEPS,SMS=SMS,CRU=CRU,COM=COM,GROUPS=GROUPS,PROVS=PROVS,PCOL=PCOL,stats=st),open('minerals.json','w'))
np.save('metprov.npy',MP); np.save('nodules.npy',NOD)
print({rn:int(sum(1 for d in DEPS if m[d['y'],d['x']])) for rn,m in REG.items()})
WT={1:1,2:5,3:25}
bx=[d for d in DEPS if 'Al' in d['coms'][:1]]
tw=sum(WT[d['cls']] for d in bx); aw=sum(WT[d['cls']] for d in bx if NAUR[d['y'],d['x']])
st['bauxite_naur']=100*aw/max(tw,1); st['bauxite_n']=len(bx)
json.dump(dict(DEPS=DEPS,SMS=SMS,CRU=CRU,COM=COM,GROUPS=GROUPS,PROVS=PROVS,PCOL=PCOL,stats=st),open('minerals.json','w'))
print('bauxite deposits',len(bx),'North Aurelia share of resources %',round(st['bauxite_naur'],1))
print(len(DEPS),'deposits; world-class',len(WC),'; SMS',len(SMS),'crusts',len(CRU),'nodule % of ocean',round(st['nod'],1))
print({k:v for k,v in cnt.items()}); print(sorted(cc.items(),key=lambda kv:-kv[1]))
pal=np.array([[255,255,255]]+[[int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)] for c in PCOL],np.uint8)
im=pal[MP]; im[~(LAND|ICE)]=(200,225,240); im[NOD]=(120,140,170)
for d in DEPS: cv2.circle(im,(d['x'],d['y']),2+d['cls'],(30,30,30),-1)
cv2.imwrite('min_prev.png',cv2.cvtColor(im[::2,::2],cv2.COLOR_RGB2BGR))
