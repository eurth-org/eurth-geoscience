import numpy as np, pickle
from scipy import ndimage as ndi
segs,junc,NAMES,FAM,VEL=pickle.load(open('raw.pkl','rb'))
F=np.load('F.npy'); land=np.load('land.npy'); H,W=F.shape
# merge junctions
J=[]
for x,y,L in junc:
    for j in J:
        if abs(j[0]-x)<25 and abs(j[1]-y)<25: break
    else: J.append([x,y,L])
def lab_at(x,y):
    xi=int(round(x))%W; yi=min(max(int(round(y)),0),H-1); return F[yi,xi]
def resample(ln,step=3.0):
    p=ln[:,::-1]  # (x,y)
    p=np.stack([ndi.gaussian_filter1d(p[:,0],6,mode='nearest'),ndi.gaussian_filter1d(p[:,1],6,mode='nearest')],1)
    d=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))]
    if d[-1]<step*3: return None
    s=np.arange(0,d[-1],step)
    return np.stack([np.interp(s,d,p[:,0]),np.interp(s,d,p[:,1])],1)
out=[]
for a,b,ln in segs:
    p=resample(ln)
    if p is None: continue
    t=np.gradient(p,axis=0); t=ndi.gaussian_filter1d(t,8,axis=0,mode='nearest')
    t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9
    n=np.stack([-t[:,1],t[:,0]],1)
    # which side is a?
    side=[]
    for (x,y),nn in zip(p,n):
        side.append(1 if lab_at(x+14*nn[0],y+14*nn[1])==b else (-1 if lab_at(x+14*nn[0],y+14*nn[1])==a else 0))
    sgn=np.sign(np.sum(side)) or 1
    n_ab=n*sgn            # normal pointing from a to b
    va=np.array(VEL[FAM[a]]); vb=np.array(VEL[FAM[b]]); rv=vb-va
    vn=n_ab@rv; vt=t@rv
    if np.allclose(rv,0):
        cls=np.array(['U']*len(p))
    else:
        ang=np.degrees(np.arctan2(np.abs(vn),np.abs(vt)))
        cls=np.where(ang<35,'T',np.where(vn>0,'D','C'))
        # majority smoothing over ~90 px
        code={'D':0,'C':1,'T':2}; ci=np.array([code[c] for c in cls])
        win=31
        oh=np.stack([ndi.uniform_filter1d((ci==k).astype(float),win,mode='nearest') for k in range(3)],1)
        cls=np.array(['DCT'[k] for k in oh.argmax(1)])
    # continental fraction each side (sampled 15..90 px)
    def contfrac(sg):
        v=[]
        for (x,y),nn in zip(p,n_ab):
            for dd in (20,40,60,90):
                xx=x+sg*dd*nn[0]; yy=y+sg*dd*nn[1]
                xi=int(xx)%W; yi=min(max(int(yy),0),H-1)
                v.append(land[yi,xi] if F[yi,xi]==(b if sg>0 else a) else np.nan)
        v=np.array(v,float).reshape(len(p),4)
        return ndi.uniform_filter1d(np.nan_to_num(np.nanmean(v,1),nan=0.0),61,mode='nearest')
    ca=contfrac(-1); cb=contfrac(1)
    out.append(dict(a=a,b=b,p=p,t=t,n=n_ab,cls=cls,vn=vn,vt=vt,ca=ca,cb=cb,L=len(p)*3))
    from collections import Counter
    print(f"{NAMES[a]:>11}-{NAMES[b]:<11} L={len(p)*3:5d}",dict(Counter(cls)), f"cont a={ca.mean():.2f} b={cb.mean():.2f}")
pickle.dump((out,J,NAMES,FAM,VEL),open('cls.pkl','wb'))
print(len(J),'junctions')
