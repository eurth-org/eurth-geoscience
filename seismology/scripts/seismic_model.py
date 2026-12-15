import numpy as np, pickle, json
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
D=json.load(open('volc.json'))
rng=np.random.default_rng(42)
R_KM=6371.0
def xyz(x,y):
    lam=np.radians(np.asarray(x)/W*360-180); phi=np.radians(90-np.asarray(y)/H*180)
    return np.stack([np.cos(phi)*np.cos(lam),np.cos(phi)*np.sin(lam),np.sin(phi)],-1)
def gcd(ch): return 2*R_KM*np.arcsin(np.clip(ch/2,0,1))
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
LANDICE=(landm|ice)
EV=[]; SRC={'mega':[],'slab':[],'trans':[],'coll':[],'ridge':[],'rift':[]}; ZONES=[]
def gr(mmin,mmax,n):
    b=1.0; u=rng.random(n); beta=b*np.log(10)
    return mmin-np.log(1-u*(1-np.exp(-beta*(mmax-mmin))))/beta
for s in out:
    if s['L']<40: continue
    p,n=s['p'],s['n']
    for i,j,c in runs(s['cls']):
        if j-i<3: continue
        seg=p[i:j]; nn=n[i:j]; vn=np.abs(s['vn'][i:j]); vt=np.abs(s['vt'][i:j]); v=np.hypot(vn,vt)
        lat=90-seg[:,1]/H*180; cl=np.cos(np.radians(lat)).clip(0.1)
        Lkm=(j-i)*3*10*cl.mean()
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        A,B=NAMES[s['a']],NAMES[s['b']]
        if c=='C' and not (ca>0.42 and cb>0.42):
            over=1 if cb>=ca else -1; vm=float(vn.mean())
            mmax=float(min(9.5,7.0+0.9*np.log10(max(Lkm,100)/100)+0.12*vm))
            zmax=float(min(670,180+45*vm))
            ZONES.append(dict(name=f"{B if over>0 else A} / {A if over>0 else B}",type='Subduction megathrust',v=vm,L=Lkm,M=mmax,zmax=zmax))
            for k in range(len(seg)):
                SRC['mega'].append((seg[k,0],seg[k,1],vn[k]))
                nev=rng.poisson(0.10*vn[k])
                for _ in range(nev):
                    x=rng.exponential(110) if rng.random()<0.5 else rng.uniform(0,zmax/np.tan(np.radians(40)))
                    z=x*np.tan(np.radians(18)) if x<200 else 65+(x-200)*np.tan(np.radians(48))
                    if z>zmax: continue
                    z+=rng.normal(0,8); z=max(5,z)
                    dx=nn[k,0]*over*x/(10*cl[k]); dy=nn[k,1]*over*x/10
                    m=gr(5.5,mmax if z<70 else min(mmax,8.2),1)[0]
                    EV.append((seg[k,0]+dx+rng.normal(0,2),seg[k,1]+dy+rng.normal(0,2),z,m))
                for xx in (150,250,350):
                    SRC['slab'].append((seg[k,0]+nn[k,0]*over*xx/(10*cl[k]),seg[k,1]+nn[k,1]*over*xx/10,vn[k]))
        elif c=='C':
            vm=float(vn.mean()); mmax=float(min(8.6,7.6+0.5*np.log10(max(Lkm,100)/100)+0.05*vm))
            ZONES.append(dict(name=f"{A} / {B}",type='Continental collision',v=vm,L=Lkm,M=mmax,zmax=150))
            for k in range(len(seg)):
                SRC['coll'].append((seg[k,0],seg[k,1],vn[k]))
                for _ in range(rng.poisson(0.05*max(vn[k],1))):
                    off=rng.normal(0,25); z=float(np.clip(rng.exponential(25),3,150))
                    EV.append((seg[k,0]+nn[k,0]*off,seg[k,1]+nn[k,1]*off,z,gr(5.5,mmax,1)[0]))
        elif c=='T':
            vm=float(v.mean()); mmax=float(min(8.2,6.8+0.6*np.log10(max(Lkm,100)/100)+0.08*vm))
            ZONES.append(dict(name=f"{A} / {B}",type='Transform fault',v=vm,L=Lkm,M=mmax,zmax=25))
            land=LANDICE[np.clip(seg[:,1].astype(int),0,H-1),seg[:,0].astype(int)%W]
            for k in range(len(seg)):
                SRC['trans'].append((seg[k,0],seg[k,1],v[k]))
                for _ in range(rng.poisson(0.03*v[k])):
                    off=rng.normal(0,4)
                    EV.append((seg[k,0]+nn[k,0]*off,seg[k,1]+nn[k,1]*off,float(np.clip(rng.exponential(10),2,25)),gr(5.5,mmax,1)[0]))
        elif c=='D':
            land=LANDICE[np.clip(seg[:,1].astype(int),0,H-1),seg[:,0].astype(int)%W]
            for k in range(len(seg)):
                key='rift' if land[k] else 'ridge'
                SRC[key].append((seg[k,0],seg[k,1],vn[k]))
                for _ in range(rng.poisson(0.012*max(vn[k],1)*(2.5 if land[k] else 1))):
                    EV.append((seg[k,0]+rng.normal(0,2),seg[k,1]+rng.normal(0,2),float(np.clip(rng.exponential(8),2,20)),
                               gr(5.5,7.2 if land[k] else 6.6,1)[0]))
for r_ in D['IRIFT']:
    for (x,y) in r_['pts']:
        SRC['rift'].append((x,y,1.0))
        for _ in range(rng.poisson(0.6)): EV.append((x+rng.normal(0,6),y+rng.normal(0,4),float(np.clip(rng.exponential(10),2,25)),gr(5.5,6.9,1)[0]))
# volcanic swarms & intraplate background
for vv in D['V']:
    if vv['setting'] in ('rift','caldera','hotspot','leaky','plateau'):
        for _ in range(rng.poisson(0.5)): EV.append((vv['x']+rng.normal(0,4),vv['y']+rng.normal(0,4),float(np.clip(rng.exponential(8),1,20)),gr(5.5,6.5,1)[0]))
for _ in range(120):
    x,y=rng.uniform(0,W),rng.uniform(80,H-80)
    EV.append((x,y,float(np.clip(rng.exponential(15),2,40)),gr(5.5,6.8,1)[0]))
EV=np.array(EV); EV[:,0]%=W; EV=EV[(EV[:,1]>2)&(EV[:,1]<H-2)]
print('events',len(EV),'M>=7',(EV[:,3]>=7).sum(),'M>=8',(EV[:,3]>=8).sum(),'deep>300',(EV[:,2]>300).sum())
np.save('quakes.npy',EV)
# ---------- hazard (PGA, m/s2, 10% in 50 yr) ----------
S=4; gh,gw=H//S,W//S
gy,gx=np.mgrid[0:gh,0:gw]; G=xyz((gx+0.5)*S,(gy+0.5)*S).reshape(-1,3)
def contrib(key,amp_fn,L):
    pts=np.array(SRC[key])
    if len(pts)==0: return np.zeros(len(G))
    t=cKDTree(xyz(pts[:,0],pts[:,1])); dk,ik=t.query(G,k=6); d=gcd(dk); v=pts[ik,2]
    w=1/(d+20)**2; vv=(v*w).sum(1)/w.sum(1)
    return amp_fn(vv)*np.exp(-(d[:,0]/L)**1.3)
H_=np.stack([
    contrib('mega',lambda v:np.clip(1.2+0.55*v,0,5.8),210),
    contrib('slab',lambda v:np.clip(0.6+0.15*v,0,2.0),160),
    contrib('trans',lambda v:np.clip(0.8+0.5*v,0,4.8),110),
    contrib('coll',lambda v:np.full_like(v,3.6),260),
    contrib('rift',lambda v:np.full_like(v,2.4),95),
    contrib('ridge',lambda v:np.full_like(v,0.9),45)],0)
vpts=np.array([(q['x'],q['y']) for q in D['V']]); t=cKDTree(xyz(vpts[:,0],vpts[:,1])); dv,_=t.query(G)
volc=0.8*np.exp(-(gcd(dv)/40)**2)
mx=H_.max(0); haz=mx+0.18*(H_.sum(0)-mx)+volc
LI=ndi.zoom(LANDICE.astype(np.uint8),1/S,order=0)[:gh,:gw].reshape(-1).astype(bool)
haz+=np.where(LI,0.15,0.04)
haz=ndi.gaussian_filter(haz.reshape(gh,gw),1.4,mode=('nearest','wrap'))
np.save('hazard.npy',haz)
print('PGA m/s2: median %.2f p95 %.2f max %.2f'%(np.median(haz),np.percentile(haz,95),haz.max()))
# zone table: merge by name+type, keep max M, total length
Z={}
for z in ZONES:
    k=(z['name'],z['type'])
    if k not in Z: Z[k]=dict(z)
    else:
        Z[k]['L']+=z['L']; Z[k]['M']=max(Z[k]['M'],z['M']); Z[k]['v']=max(Z[k]['v'],z['v']); Z[k]['zmax']=max(Z[k]['zmax'],z['zmax'])
ZL=sorted(Z.values(),key=lambda z:-z['M'])
json.dump(ZL,open('seis_zones.json','w'),indent=1)
for z in ZL[:12]: print(f"{z['name']:28s} {z['type']:22s} v {z['v']:.1f} L {z['L']:.0f} M {z['M']:.1f} zmax {z['zmax']:.0f}")
