import numpy as np, pickle, json
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
CRUST=cls.copy()                    # 0 deep ocean, 1 shelf, 2 land, 3 ice
D=json.load(open('volc.json'))
R_KM=6371.0
# coarse grid (each cell = 4x4 data px)
S=4; gh,gw=H//S,W//S
gy,gx=np.mgrid[0:gh,0:gw]; X=(gx+0.5)*S; Y=(gy+0.5)*S
def xyz(x,y):
    lam=np.radians(np.asarray(x)/W*360-180); phi=np.radians(90-np.asarray(y)/H*180)
    return np.stack([np.cos(phi)*np.cos(lam),np.cos(phi)*np.sin(lam),np.sin(phi)],-1)
G=xyz(X,Y).reshape(-1,3)
PL=F[(Y).astype(int),(X).astype(int)].reshape(-1)
CR=ndi.zoom(CRUST,1/S,order=0)[:gh,:gw].reshape(-1)
def gcd(chord): return 2*R_KM*np.arcsin(np.clip(chord/2,0,1))
def nearest(pts,vals=None,mask=None):
    pts=np.asarray(pts)
    d=np.full(len(G),1e9); v=np.zeros(len(G))
    if len(pts)==0: return d,v
    t=cKDTree(xyz(pts[:,0],pts[:,1]))
    idx=np.where(mask)[0] if mask is not None else np.arange(len(G))
    dd,ii=t.query(G[idx]); d[idx]=gcd(dd)
    if vals is not None:
        if len(pts)>12:
            dk,ik=t.query(G[idx],k=12); w=1/(gcd(dk)+50)**2
            v[idx]=(np.asarray(vals)[ik]*w).sum(1)/w.sum(1)
        else: v[idx]=np.asarray(vals)[ii]
    return d,v
# ---------- boundary point sets ----------
ridge_by_plate={}; arc_over={}; coll=[]; trans=[]; trench_down={}
allb=[]
for s in out:
    a,b=s['a'],s['b']
    for (px,py),c,vn,ca,cb in zip(s['p'],s['cls'],s['vn'],s['ca'],s['cb']):
        allb.append((px,py))
        if c=='D':
            for k in (a,b): ridge_by_plate.setdefault(k,[]).append((px,py,abs(vn)))
        elif c=='C':
            if ca>0.42 and cb>0.42: coll.append((px,py))
            else:
                over=b if cb>=ca else a; down=a if over==b else b
                arc_over.setdefault(over,[]).append((px,py,abs(vn)))
                trench_down.setdefault(down,[]).append((px,py))
        elif c=='T': trans.append((px,py))
# ---------- oceanic heat flow from crustal age ----------
age=np.full(len(G),120.0)
for k,pts in ridge_by_plate.items():
    pts=np.array(pts); m=(PL==k)
    d,rate=nearest(pts[:,:2],pts[:,2],m)
    # review M2: the floor moves away from its ridge at about the plate's own speed; a slow nearby ridge segment does
    # not make the whole plate old (the half-rate of the nearest segment, but at least 0.7 of the plate's mean speed)
    half=np.clip(np.maximum(rate/2,0.7*V[k]),0.4,10)   # cm/yr
    a_=np.clip(d[m]*1e5/half[m]/1e6,0.05,None)        # Myr
    # review M2: no flat cap at 180 Myr (16 % of the ocean floor sat on it): beyond 150 Myr the age grows ever more
    # slowly to about 230 Myr (the Earth's oldest floor in place is about 180-200 Myr, the Ionian Sea's some 280)
    age[m]=np.where(a_<150,a_,150+80*np.tanh((a_-150)/80))
q_ocean=np.where(age<55,510/np.sqrt(age),48+96*np.exp(-0.0278*age))   # Stein & Stein (1992)-type GDH1
q_ocean=np.clip(q_ocean,45,320)
# ---------- continental heat flow ----------
q_cont=np.full(len(G),62.0)
dall,_=nearest(allb)
q_cont+=np.where(dall>900,-12*np.clip((dall-900)/700,0,1),0)            # cold stable interiors (cratons)
for k,pts in arc_over.items():
    pts=np.array(pts); m=(PL==k)
    d,v=nearest(pts[:,:2],pts[:,2],m)
    f=np.clip(v/6,0.5,1.5)
    arc=38*f*np.exp(-((d-260)/120)**2)                                  # volcanic arc
    back=18*f*np.exp(-((d-550)/220)**2)                                 # hot back-arc
    fore=-24*np.exp(-((d-60)/70)**2)                                   # cold forearc
    q_cont[m]+= (arc+back+fore)[m]
# rifts & ridges on continental crust
dr,_=nearest([p[:2] for L in ridge_by_plate.values() for p in L])
q_cont+=55*np.exp(-(dr/170)**2)
irp=[p for r_ in D['IRIFT'] for p in r_['pts']]
di,_=nearest(irp); q_cont+=40*np.exp(-(di/120)**2)
dc,_=nearest(coll); q_cont+=14*np.exp(-(dc/260)**2)
dt,_=nearest(trans); q_cont+=6*np.exp(-(dt/120)**2)
# continental crust = large land+shelf masses; small islands are oceanic (volcanic) crust
cc=(CRUST>=1)
lab_,n_=ndi.label(cc)
wl=np.cos(np.radians(90-(np.arange(H)+.5)/H*180))[:,None]*100.0   # km2 per data px
areas=ndi.sum(np.broadcast_to(wl,cc.shape),lab_,range(1,n_+1))
big=np.zeros(n_+1,bool); big[1:]=areas>150000
contc=big[lab_]
oceanic=~ndi.zoom(contc.astype(np.uint8),1/S,order=0)[:gh,:gw].reshape(-1).astype(bool)
q_ocean=ndi.gaussian_filter(q_ocean.reshape(gh,gw),2.5,mode=('nearest','wrap')).reshape(-1)
huge=np.zeros(n_+1,bool); huge[1:]=areas>1500000
hugec=ndi.zoom(huge[lab_].astype(np.uint8),1/S,order=0)[:gh,:gw].reshape(-1).astype(bool)
q=np.where(oceanic,q_ocean,np.where(hugec,q_cont,np.maximum(q_cont,0.85*q_ocean)))
# forearc cooling also on the oceanic side next to trenches (old, subducting plate) is already old crust
# ---------- hotspots and volcanic centres (all crust types) ----------
for h in D['HOT']:
    big=h['code'] in ('HS8',)
    amp=45 if big else 32; rad=480 if big else 280
    d,_=nearest([(h['x'],h['y'])]); q+=amp*np.exp(-(d/rad)**2)
    tr=np.array([(a,b) for _,a,b in h['track']]) if h['track'] else None
    if tr is not None and len(tr)>1:
        d2,_=nearest(tr); q+=8*np.exp(-(d2/150)**2)
vol=[(v['x'],v['y']) for v in D['V'] if v['setting'] in ('arc','rift','caldera','leaky','plateau')]
dv,_=nearest(vol); q+=12*np.exp(-(dv/90)**2)
q=q.reshape(gh,gw); age=age.reshape(gh,gw)
np.save('oceanmask.npy',oceanic.reshape(gh,gw))
np.save('oceanage_raw.npy',age)
print('plates with ridges',sorted(NAMES[k] for k in ridge_by_plate))
q=ndi.gaussian_filter(q,1.6,mode=('nearest','wrap'))
np.save('heatflow.npy',q); np.save('oceanage.npy',age)
qq=q.reshape(-1)
print('heat flow mW/m2: min %.0f p5 %.0f median %.0f p95 %.0f max %.0f'%(qq.min(),*np.percentile(qq,[5,50,95]),qq.max()))
area=np.cos(np.radians(90-(Y.reshape(-1))/H*180))
print('area-weighted mean ocean %.0f  continent %.0f  global %.0f'%(np.average(qq[oceanic],weights=area[oceanic]),
      np.average(qq[~oceanic],weights=area[~oceanic]),np.average(qq,weights=area)))
stats={}
for k,nm in NAMES.items():
    m=(PL==k); stats[nm]=dict(mean=float(np.average(qq[m],weights=area[m])),
        ocean_frac=float(np.average(oceanic[m],weights=area[m])),max=float(qq[m].max()))
json.dump(stats,open('heatflow_stats.json','w'),indent=1)
# ---------- ocean-floor age statistics (SIM 2026-5: Table 2 and the explanation) ----------
cell=(40030/gw)*(20015/gh)*area/1e3                                  # thousand km2
ag=age.reshape(-1); oc=oceanic
AST={}
for k,nm in NAMES.items():
    m=oc&(PL==k)
    if not m.any(): continue
    AST[nm]=dict(mean=float(np.average(ag[m],weights=cell[m])),oldest=float(ag[m].max()),area=float(cell[m].sum()))
tot=sum(v['area'] for v in AST.values())
for v in AST.values(): v['share']=100*v['area']/tot
json.dump(AST,open('age_stats.json','w'))
edges=[0,10,20,40,60,80,100,120,140,160,1e9]
json.dump([float(100*cell[oc&(ag>=a0)&(ag<a1)].sum()/cell[oc].sum()) for a0,a1 in zip(edges[:-1],edges[1:])],open('age_hist.json','w'))
print('ocean floor: mean age %.0f Myr, oldest %.0f, share over 160 %.1f %%'%(np.average(ag[oc],weights=cell[oc]),ag[oc].max(),100*cell[oc&(ag>=160)].sum()/cell[oc].sum()))
for nm,v in sorted(stats.items(),key=lambda kv:-kv[1]['mean']): print(f"{nm:12s} mean {v['mean']:5.0f}  ocean {v['ocean_frac']:.2f}")
