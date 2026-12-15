import numpy as np, pickle
from scipy import ndimage as ndi
from skimage.morphology import skeletonize
F=np.load('F.npy'); land=np.load('land.npy')
H,W=F.shape
NAMES={1:'Argic',2:'Thalassa',4:'Europa',11:'Adlantic',12:'Paran',13:'Herenthem',14:'Dolch-Adisi',
       18:'Alharun',22:'Tiauhain',48:'Aurelian',59:'Marenesia',86:'Antargic',87:'Helka'}
FAM={1:'Y',2:'B',4:'R',11:'B',12:'Y',13:'G',14:'R',18:'B',22:'R',48:'G',59:'R',86:'G',87:'Y'}
VEL={'R':(-1,0),'B':(1,0),'G':(0,-1),'Y':(0,1)}  # image coords (y down)
# boundary mask & pair id
pairs={}
Fp=np.pad(F,1,mode='edge'); Fp[1:-1,0]=F[:,-1]; Fp[1:-1,-1]=F[:,0]
mx=F.copy(); mn=F.copy()
for dy in (-1,0,1):
    for dx in (-1,0,1):
        s=Fp[1+dy:1+dy+H,1+dx:1+dx+W]; mx=np.maximum(mx,s); mn=np.minimum(mn,s)
bnd=mx!=mn
nd=np.zeros(F.shape,np.uint8)
for k in NAMES:
    nd+=ndi.binary_dilation(F==k,iterations=5)
jl,jn=ndi.label(nd>=3)
junc=[]
for c in ndi.center_of_mass(nd>=3,jl,range(1,jn+1)):
    y,x=int(c[0]),int(c[1])
    ys,xs=slice(max(0,y-6),y+7),slice(max(0,x-6),x+7)
    labs=sorted(set(np.unique(F[ys,xs])))
    junc.append((x,y,labs))
print('junctions',[(x,y,[NAMES[l] for l in L]) for x,y,L in junc])
# per pair skeleton & trace
def trace(sk):
    ys,xs=np.nonzero(sk); pts=set(zip(ys,xs))
    def nb(p):
        y,x=p; return [(y+a,x+b) for a in(-1,0,1) for b in(-1,0,1) if (a or b) and (y+a,x+b) in pts]
    deg={p:len(nb(p)) for p in pts}
    seen=set(); lines=[]
    starts=[p for p in pts if deg[p]==1]+list(pts)
    for s in starts:
        if s in seen: continue
        line=[s]; seen.add(s); cur=s
        while True:
            nxt=[q for q in nb(cur) if q not in seen]
            if not nxt: break
            # prefer 4-neighbours
            nxt.sort(key=lambda q: abs(q[0]-cur[0])+abs(q[1]-cur[1]))
            cur=nxt[0]; seen.add(cur); line.append(cur)
        if len(line)>15: lines.append(np.array(line,float))
    return lines
plates=[k for k in NAMES]
segs=[]
for i,a in enumerate(plates):
    for b in plates[i+1:]:
        ma=(F==a); mb=(F==b)
        da=ndi.binary_dilation(ma,iterations=2); db=ndi.binary_dilation(mb,iterations=2)
        m=da&db
        if m.sum()<30: continue
        sk=skeletonize(m)
        for ln in trace(sk):
            segs.append((a,b,ln))
print(len(segs),'raw polylines')
pickle.dump((segs,junc,NAMES,FAM,VEL),open('raw.pkl','wb'))
