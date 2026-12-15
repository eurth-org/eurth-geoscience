import numpy as np, pickle, json
from scipy import ndimage as ndi
segs,junc,NAMES,FAM,VEL=pickle.load(open('raw.pkl','rb'))
F=np.load('F.npy'); land=np.load('land.npy'); H,W=F.shape
KM=40030/W   # km per px at equator (Earth-sized planet assumed)
def lab_at(x,y): return F[min(max(int(round(y)),0),H-1),int(round(x))%W]
# ---- geometry, precomputed once (with cos(lat) correction) ----
geo=[]
for a,b,ln in segs:
    p=ln[:,::-1]
    p=np.stack([ndi.gaussian_filter1d(p[:,0],6,mode='nearest'),ndi.gaussian_filter1d(p[:,1],6,mode='nearest')],1)
    d=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))]
    if d[-1]<40: continue
    s=np.arange(0,d[-1],3.0); p=np.stack([np.interp(s,d,p[:,0]),np.interp(s,d,p[:,1])],1)
    coslat=np.cos(np.radians(90-p[:,1]/H*180)).clip(0.05)
    tm=np.gradient(p,axis=0); tm=ndi.gaussian_filter1d(tm,8,axis=0,mode='nearest')
    tm/=np.linalg.norm(tm,axis=1,keepdims=True)+1e-9          # map tangent (for drawing)
    tt=np.stack([tm[:,0]*coslat,tm[:,1]],1); seglen=np.linalg.norm(tt,axis=1)*3*KM   # true km per sample
    tt/=np.linalg.norm(tt,axis=1,keepdims=True)              # true tangent (E, S components)
    nm=np.stack([-tm[:,1],tm[:,0]],1)
    side=[1 if lab_at(x+14*u,y+14*v)==b else (-1 if lab_at(x+14*u,y+14*v)==a else 0) for (x,y),(u,v) in zip(p,nm)]
    sg=np.sign(np.sum(side)) or 1
    nm*=sg; nt=np.stack([-tt[:,1],tt[:,0]],1)*sg
    def contfrac(sgn):
        v=np.full((len(p),4),np.nan)
        for i,((x,y),nn) in enumerate(zip(p,nm)):
            for k,dd in enumerate((20,40,60,90)):
                xi=int(x+sgn*dd*nn[0])%W; yi=min(max(int(y+sgn*dd*nn[1]),0),H-1)
                if F[yi,xi]==(b if sgn>0 else a): v[i,k]=land[yi,xi]
        with np.errstate(all='ignore'): m=np.nanmean(v,1)
        return ndi.uniform_filter1d(np.nan_to_num(m,nan=0.0),61,mode='nearest')
    geo.append(dict(a=a,b=b,p=p,t=tm,n=nm,tt=tt,nt=nt,len=seglen,ca=contfrac(-1),cb=contfrac(1)))
# plate area & continental fraction (cos-lat weighted)
wlat=np.cos(np.radians(90-(np.arange(H)+.5)/H*180))[:,None]*np.ones((1,W))
AREA={k:(wlat*(F==k)).sum()*KM*KM for k in NAMES}
CF={k:(wlat*((F==k)&(land==1))).sum()/(wlat*(F==k)).sum() for k in NAMES}
R_KM=6371.0
def lonlat(x,y): return np.radians(x/W*360-180), np.radians(90-y/H*180)
def xyz(lam,phi): return np.stack([np.cos(phi)*np.cos(lam),np.cos(phi)*np.sin(lam),np.sin(phi)],-1)
def enu(lam,phi):
    e=np.stack([-np.sin(lam),np.cos(lam),0*lam],-1)
    n=np.stack([-np.sin(phi)*np.cos(lam),-np.sin(phi)*np.sin(lam),np.cos(phi)],-1)
    return e,n
DIRV_EN={'R':(-1,0),'B':(1,0),'G':(0,1),'Y':(0,-1)}   # (east, north)
yy,xx=np.mgrid[4:H:8,4:W:8]; PL=F[yy,xx]
SAMP={}
for k in NAMES:
    m=PL==k; lam,phi=lonlat(xx[m]+0.5,yy[m]+0.5)
    SAMP[k]=(xyz(lam,phi),*enu(lam,phi),np.cos(phi))
POLAR=(1,86)
def fit_pole(k,v):
    r,e,n,w=SAMP[k]; de,dn=DIRV_EN[FAM[k]]
    if k in POLAR:   # polar cap: direction prescribed at the area-weighted centroid, no spin about it
        c=(r*w[:,None]).sum(0); c/=np.linalg.norm(c)
        lam=np.arctan2(c[1],c[0]); phi=np.arcsin(c[2]); ec,nc=enu(lam,phi)
        vc=(v*10/R_KM)*(de*ec+dn*nc)
        return np.cross(c,vc)
    tgt=(v*10/R_KM)*(de*e+dn*n)        # target velocity / R, in rad/Myr units
    # v = omega x r  ->  A omega with A = -[r]x
    A=np.zeros((len(r),3,3))
    A[:,0,1]= r[:,2]; A[:,0,2]=-r[:,1]
    A[:,1,0]=-r[:,2]; A[:,1,2]= r[:,0]
    A[:,2,0]= r[:,1]; A[:,2,1]=-r[:,0]
    sw=np.sqrt(w)[:,None,None]
    om,*_=np.linalg.lstsq((A*sw).reshape(-1,3),(tgt*sw[:,:,0]).reshape(-1),rcond=None)
    return om
def vel_at(om,x,y):
    lam,phi=lonlat(x,y); r=xyz(lam,phi); e,n=enu(lam,phi)
    v=np.cross(om,r)*R_KM/10       # cm/yr
    return (v*e).sum(-1),(v*n).sum(-1)
OM={}
def classify(V):
    for k in NAMES: OM[k]=fit_pole(k,V[k])
    out=[]
    for g in geo:
        a,b=g['a'],g['b']; x,y=g['p'][:,0],g['p'][:,1]
        ea,na=vel_at(OM[a],x,y); eb,nb=vel_at(OM[b],x,y)
        rv=np.stack([eb-ea,-(nb-na)],1)        # (E, S) components
        vn=(g['nt']*rv).sum(1); vt=(g['tt']*rv).sum(1); mag=np.hypot(vn,vt)
        ang=np.degrees(np.arctan2(np.abs(vn),np.abs(vt)))
        cls=np.where(mag<0.3,'U',np.where(ang<35,'T',np.where(vn>0,'D','C')))
        code={'D':0,'C':1,'T':2,'U':3}; ci=np.array([code[c] for c in cls])
        oh=np.stack([ndi.uniform_filter1d((ci==k).astype(float),31,mode='nearest') for k in range(4)],1)
        cls=np.array(['DCTU'[k] for k in oh.argmax(1)])
        out.append(dict(g,cls=cls,vn=vn,vt=vt,rv=rv,mag=mag))
    return out
def forces(out):
    per={k:0. for k in NAMES}; slab={k:0. for k in NAMES}; ridge={k:0. for k in NAMES}; coll={k:0. for k in NAMES}
    for s in out:
        for k in (s['a'],s['b']): per[k]+=s['len'].sum()
        for c,L,ca,cb in zip(s['cls'],s['len'],s['ca'],s['cb']):
            if c=='D': ridge[s['a']]+=L; ridge[s['b']]+=L
            elif c=='C':
                if ca>0.42 and cb>0.42: coll[s['a']]+=L; coll[s['b']]+=L
                else: slab[s['a'] if cb>=ca else s['b']]+=L   # downgoing = less continental side
    return {k:dict(SP=slab[k]/per[k],RP=ridge[k]/per[k],CP=coll[k]/per[k],per=per[k]) for k in NAMES}
def model(f,k):
    # Forsyth & Uyeda (1975)-style empirical relation, calibrated to Earth (Pacific ~8, Eurasia ~1.5 cm/yr)
    v=1.5+16*f['SP']+2.5*f['RP']-2.5*CF[k]-3*f['CP']
    return float(np.clip(v,0.8,12))
V={k:4.0 for k in NAMES}
for it in range(250):
    out=classify(V); f=forces(out)
    newV={k:model(f[k],k) for k in NAMES}
    dv=max(abs(newV[k]-V[k]) for k in NAMES)
    V={k:0.8*V[k]+0.2*newV[k] for k in NAMES}
    if dv<0.01: break
    if it>150: V={k:0.5*(V[k]+newV[k]) for k in NAMES} if False else V
print('iterations',it,'max change',round(dv,4))
out=classify(V); f=forces(out)
for k in sorted(NAMES,key=lambda k:-V[k]):
    print(f"{NAMES[k]:12s} {FAM[k]} v={V[k]:5.2f} cm/yr  slab={f[k]['SP']:.2f} ridge={f[k]['RP']:.2f} coll={f[k]['CP']:.2f} cont={CF[k]:.2f} area={AREA[k]/1e6:6.1f} Mkm2")
from collections import Counter
for s in out:
    if FAM[s['a']]==FAM[s['b']]:
        print('SAME-DIR', NAMES[s['a']],NAMES[s['b']],dict(Counter(s['cls'])))
pickle.dump((V,f,CF,AREA,OM),open('euler.pkl','wb'))
print()
for k in sorted(NAMES,key=lambda k:-V[k]):
    om=OM[k]; w=np.linalg.norm(om); lat=np.degrees(np.arcsin(om[2]/w)); lon=np.degrees(np.arctan2(om[1],om[0]))
    r,e,n,ww=SAMP[k]; vv=np.linalg.norm(np.cross(om,r),axis=1)*R_KM/10
    de,dn=DIRV_EN[FAM[k]]; vd=np.cross(om,r); cosang=((vd*(de*e+dn*n)).sum(1)/np.linalg.norm(vd,axis=1))
    print(f"{NAMES[k]:12s} pole {lat:6.1f} {lon:7.1f}  omega={np.degrees(w):.3f} deg/Myr  v {np.percentile(vv,5):.1f}-{np.percentile(vv,95):.1f}  mean dir dev {np.degrees(np.arccos(np.clip(cosang,-1,1))).mean():.0f} deg")
# write cls.pkl compatible with render.py
J=[]
for x,y,L in junc:
    if not any(abs(j[0]-x)<25 and abs(j[1]-y)<25 for j in J): J.append([x,y,L])
o2=[dict(a=s['a'],b=s['b'],p=s['p'],t=s['t'],n=s['n'],cls=s['cls'],vn=s['vn'],vt=s['vt'],ca=s['ca'],cb=s['cb'],L=len(s['p'])*3) for s in out]
pickle.dump((o2,J,NAMES,FAM,VEL),open('cls_e.pkl','wb'))
