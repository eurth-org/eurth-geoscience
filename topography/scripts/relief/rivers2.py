import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from hydro import priority_flood, priority_carve, d8, accumulate
H,W=2000,4000
e=np.load('e_final.npy').astype(np.float64); land=np.load('land4k.npy'); ice=np.load('ice4k.npy')
wet=np.load('wet4k.npy')
orig=np.array(Image.open(WORK + '/psd2/lay/line_Rivers_and_Lakes.png'))   # original rivers (unchanged)
tav=np.array(Image.open(WORK + '/tavok/L_Tavok_rivers.png'))
base8=np.array(Image.open(WORK + '/psd2/lay/new_rivers.png')) if False else None
# start from the Tavok-merged original river layer built earlier
import subprocess
riv8=np.array(Image.open(WORK + '/psd2/lay/tavok_rivers_base.png'))
ex8=riv8[...,3]>0
old4=ex8.reshape(H,2,W,2).max(axis=(1,3))
sea=~land
rr=np.random.default_rng(77)
def sm(sc):
    z=ndi.gaussian_filter(rr.standard_normal((H,W)),sc,mode='wrap'); return z/z.std()
rough=(sm(32)+0.5*sm(12)+0.25*sm(5))*45*np.clip(1-e/1500,0.2,1)
P_=400; lm=np.concatenate([land[:,-P_:],land,land[:,:P_]],1)
coast=ndi.distance_transform_edt(lm)[:,P_:-P_]
f=priority_flood(priority_carve(e+rough+1.5*np.minimum(coast,60),sea|ice,1e-3),sea|ice,1e-5); rec=d8(f,sea|ice)
runoff=np.clip(wet-0.12,0,None)**1.4; runoff[ice]=0
acc=accumulate(f,rec,runoff)
T=45
S=(acc>T)&land&~ice
buf=ndi.binary_dilation(old4,iterations=3)
Sn=S&~buf
recf=rec.copy()
# in-degree inside Sn
indeg=np.zeros(H*W,np.int32)
idx=np.flatnonzero(Sn)
r=recf[idx]; ok=r>=0
np.add.at(indeg,r[ok],(Sn.ravel()[r[ok]]).astype(np.int32))
sources=idx[indeg[idx]==0]
order=np.argsort(-acc.ravel()[sources])
visited=np.zeros(H*W,bool)
land8=np.array(Image.open(WORK + '/psd2/lay/t_0-50m.png'))[...,3]>127
_,(ny,nx)=ndi.distance_transform_edt(~ex8,return_indices=True)
dist_ex=ndi.distance_transform_edt(~ex8)
paths=[]
ndi_near=ndi.binary_dilation(old4,iterations=6)
for s0 in sources[order]:
    path=[s0]; i=s0; end=None
    while True:
        visited[i]=True
        j=recf[i]
        if j<0: end='stop'; break
        if not land.ravel()[j]: path.append(j); end='sea'; break
        if buf.ravel()[j]: path.append(j); end='river'; break
        if visited[j]: path.append(j); end='join'; break
        path.append(j); i=j
    if len(path)<6 and end!='join': continue
    pa_=np.array(path); near=ndi_near.ravel()[pa_]
    if near.mean()>0.25: continue          # runs alongside an existing river: skip
    paths.append((path,end))
print('paths',len(paths))
rng=np.random.default_rng(4)
img=Image.new('L',(2*W,2*H),0); d=ImageDraw.Draw(img)
def chaikin(P,it=2):
    for _ in range(it):
        Q=[P[0]]
        for a,b in zip(P[:-1],P[1:]):
            Q+= [0.75*a+0.25*b, 0.25*a+0.75*b]
        Q.append(P[-1]); P=np.array(Q)
    return P
for path,end in paths:
    yy,xx=np.divmod(np.array(path),W)
    P=np.c_[2*xx+1.0,2*yy+1.0]
    # unwrap across the date line
    P[:,0]=np.unwrap(P[:,0]/(2*W)*2*np.pi)*(2*W)/(2*np.pi)
    if len(P)>3:
        n=len(P); t=np.arange(n)
        ph=rng.uniform(0,6.28); amp=np.r_[0,np.full(n-2,1.0),0]
        dirv=np.gradient(P,axis=0); nrm=np.c_[-dirv[:,1],dirv[:,0]]; nrm/=np.maximum(np.hypot(*nrm.T),1e-6)[:,None]
        P=P+nrm*(amp*np.sin(t*1.3+ph))[:,None]
        P=chaikin(P,2)
    last=P[-1]
    if end=='river':
        lx,ly=int(round(last[0]))%(2*W),int(min(max(round(last[1]),0),2*H-1))
        tx,ty=nx[ly,lx],ny[ly,lx]
        P=np.vstack([P,[tx,ty]])
    pts=[(float(x),float(y)) for x,y in P]
    for sh in (-2*W,0,2*W):
        d.line([(x+sh,y) for x,y in pts],fill=255,width=1,joint=None)
new=np.array(img)>0
new&=ndi.binary_dilation(land8,iterations=1)
out=riv8.copy()
m=new&(out[...,3]==0)
out[m]=(69,135,201,255)
Image.fromarray(out).save('rivers_new8k.png')
# connectivity check: new pixels not 8-connected to sea or to existing network
allr=out[...,3]>0
lab,k=ndi.label(allr,structure=np.ones((3,3)))
touch=np.zeros(k+1,bool)
coast=ndi.binary_dilation(~land8,iterations=1)
touch[np.unique(lab[coast&allr])]=True
iso=(~touch[lab])&allr&m
lab2,k2=ndi.label(iso,structure=np.ones((3,3)))
print('new px',m.sum(),'new px in networks not reaching the sea',iso.sum(),'components',k2)
np.save('acc_runoff.npy',acc.astype(np.float32))
# drop new fragments that neither reach the sea nor join an existing river
ex=riv8[...,3]>0
has_ex=np.zeros(k+1,bool); has_ex[np.unique(lab[ex])]=True
bad=(~touch[lab])&(~has_ex[lab])&allr
out[bad]=0
Image.fromarray(out).save('rivers_new8k.png')
print('removed isolated px',bad.sum())
# ---------------- rivers requested by the user (purple lines) ----------------
P_user=[
 [(2629,1385.2),(2632,1384.7),(2635,1383.3),(2638,1382.0),(2641,1381.6),(2645,1381.4)],
 [(2704.4,1597),(2702.8,1599),(2699.9,1601),(2699.3,1604),(2698.8,1608),(2698.5,1611),(2699.0,1614),(2700.6,1617),(2702.9,1620),(2705.0,1622),(2706.9,1625),(2707.3,1628),(2708.0,1631),(2708.0,1635),(2708.2,1637)],
]
water=(out[...,3]>0)|~land8
_,(wy,wx)=ndi.distance_transform_edt(~water,return_indices=True)
img=Image.new('L',(2*W,2*H),0); d=ImageDraw.Draw(img)
for pl in P_user:
    pl=[list(p) for p in pl]
    for end in (0,-1):
        x,y=int(round(pl[end][0])),int(round(pl[end][1]))
        tgt=(float(wx[y,x]),float(wy[y,x]))
        if end==0: pl.insert(0,list(tgt))
        else: pl.append(list(tgt))
    d.line([tuple(p) for p in pl],fill=255,width=1)
um=np.array(img)>0
out[um&(out[...,3]==0)&land8]=(69,135,201,255)
Image.fromarray(out).save('rivers_new8k.png')
print('user rivers px',(um&land8).sum())
# ---------------- close small gaps: rivers that stop 1-5 px short of the sea or of another river ----------------
a=out[...,3]>0
water_sea=~land8
lab,k=ndi.label(a,structure=np.ones((3,3)))
touch=np.zeros(k+1,bool); touch[np.unique(lab[ndi.binary_dilation(water_sea)&a])]=True
nb=ndi.convolve(a.astype(np.int32),np.ones((3,3),np.int32),mode='constant')-a
ey,ex=np.where(a&(nb==1))
img=Image.new('L',(2*W,2*H),0); d=ImageDraw.Draw(img); njoin=0
dsea,(sy,sx)=ndi.distance_transform_edt(~water_sea,return_indices=True)
for y,x in zip(ey,ex):
    c=lab[y,x]
    y0,y1,x0,x1=max(y-6,0),min(y+7,2*H),max(x-6,0),min(x+7,2*W)
    win=lab[y0:y1,x0:x1]
    other=(win>0)&(win!=c)
    best=None
    if other.any():
        oy,ox=np.where(other); dd=np.hypot(oy+y0-y,ox+x0-x); j=dd.argmin()
        if dd[j]<=5: best=(ox[j]+x0,oy[j]+y0,dd[j])
    if not touch[c] and dsea[y,x]<=5 and (best is None or dsea[y,x]<best[2]):
        best=(sx[y,x],sy[y,x],dsea[y,x])
    if best is not None and best[2]>1.5:
        d.line([(x,y),(best[0],best[1])],fill=255,width=1); njoin+=1
j=np.array(img)>0
out[j&(out[...,3]==0)]=(69,135,201,255)
Image.fromarray(out).save('rivers_new8k.png')
print('gap joins',njoin)
# components without free ends (double-line rivers) that stop just short of the sea
a=out[...,3]>0
lab,k=ndi.label(a,structure=np.ones((3,3)))
touch=np.zeros(k+1,bool); touch[np.unique(lab[ndi.binary_dilation(water_sea)&a])]=True
ids=np.arange(1,k+1)
mind=ndi.minimum(dsea,lab,ids)
img=Image.new('L',(2*W,2*H),0); d=ImageDraw.Draw(img); n2=0
for c in ids[(~touch[1:])&(mind<=14)]:
    ys,xs=np.where(lab==c); i=np.argmin(dsea[ys,xs]); y,x=ys[i],xs[i]
    d.line([(x,y),(sx[y,x],sy[y,x])],fill=255,width=1); n2+=1
j=np.array(img)>0
out[j&(out[...,3]==0)]=(69,135,201,255)
Image.fromarray(out).save('rivers_new8k.png')
print('coast joins',n2)
# free river ends that head toward the coast and stop within 10 px of it: extend to the sea
a=out[...,3]>0
nb=ndi.convolve(a.astype(np.int32),np.ones((3,3),np.int32),mode='constant')-a
ey,ex=np.where(a&(nb==1))
img=Image.new('L',(2*W,2*H),0); d=ImageDraw.Draw(img); n3=0
for y,x in zip(ey,ex):
    ds=dsea[y,x]
    if ds<1.5 or ds>10: continue
    y0,y1,x0,x1=max(y-5,0),min(y+6,2*H),max(x-5,0),min(x+6,2*W)
    w=a[y0:y1,x0:x1]; dw=dsea[y0:y1,x0:x1][w]
    if dw.mean()<=ds+0.5: continue            # not heading toward the sea (a source near the coast)
    d.line([(x,y),(sx[y,x],sy[y,x])],fill=255,width=1); n3+=1
j=np.array(img)>0
out[j&(out[...,3]==0)]=(69,135,201,255)
Image.fromarray(out).save('rivers_new8k.png')
print('mouth extensions',n3)

# Tavok: rivers exactly as in the Tavok PSD (no generated additions inside its territory)
_t0=np.array(Image.open(WORK + '/tavok/L_Tavok_0-50m.png'))[...,3]>127
tavR=ndi.binary_dilation(ndi.binary_fill_holes(_t0),iterations=2)
out[tavR]=riv8[tavR]
Image.fromarray(out).save('rivers_new8k.png')
print('tavok restored')
