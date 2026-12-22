import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np, pickle
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from hydro import priority_flood, priority_carve, d8, accumulate
H,W=2000,4000
e=np.load('e_base.npy').astype(np.float64); land=np.load('land4k.npy'); ice=np.load('ice4k.npy')
segs=pickle.load(open('segs.pkl','rb'))
P=400
def edt_wrap(mask):
    m=np.concatenate([mask[:,-P:],mask,mask[:,:P]],1)
    return ndi.distance_transform_edt(~m)[:,P:-P]
def raster(lines,width=2):
    im=Image.new('L',(W,H),0); d=ImageDraw.Draw(im)
    for pts in lines:
        for k in range(len(pts)-1):
            (x0,y0),(x1,y1)=pts[k],pts[k+1]
            if abs(x1-x0)>W/2: continue
            for sh in (-W,0,W): d.line([(x0+sh,y0),(x1+sh,y1)],fill=255,width=width)
    return np.array(im)>0
# ---------------- tectonic uplift ----------------
coast=edt_wrap(~land)            # distance (px, ~10 km) from the sea
U=np.zeros((H,W)); rng=np.random.default_rng(11)
def taper(m):  # fade in/out at segment ends
    i=np.arange(m); return np.clip(np.minimum(i,m-1-i)/max(4,m*0.12),0,1)
arcs=[];arc_amp=[]
for s in segs:
    p=s['p'].astype(float); n=s['n']; m=len(p)
    if s['kind']=='C':
        nn=n*s['over']
        # only where the overriding side is (near) land: magmatic arc ~170 km inland
        # magmatic arc: ~100-150 km inland from the first coast met on the overriding side (search up to ~500 km)
        q=p.copy(); onl=np.zeros(m)
        for v in range(m):
            for dd in range(0,50):
                x=int(round(p[v,0]+nn[v,0]*dd))%W; y=int(round(p[v,1]+nn[v,1]*dd))
                if 0<=y<H and land[y,x]:
                    q[v]=p[v]+nn[v]*(dd+12); onl[v]=1.0 if dd<35 else (50-dd)/15; break
        if onl.mean()<0.15: continue
        onl=ndi.uniform_filter1d(onl,9)
        q=np.c_[ndi.uniform_filter1d(q[:,0],9),ndi.uniform_filter1d(q[:,1],9)]
        rate=np.clip(np.median(np.abs(s['vn']))/6,0.4,1.4)
        arcs.append((q,rate*taper(m)*onl))
    elif s['kind']=='K':
        arcs.append(('K',p,taper(m)))
    elif s['kind']=='D':
        pi=np.clip(p.round().astype(int),[0,0],[W-1,H-1])
        onl=land[pi[:,1],pi[:,0]]
        if onl.mean()<0.3: continue
        arcs.append(('D',p,n,taper(m)*onl))
def field_along(pts,amps,sigma,width=3):
    # amplitude-weighted gaussian ridge around a polyline
    msk=raster([pts],width)
    d,(iy,ix)=None,(None,None)
    m=np.concatenate([msk[:,-P:],msk,msk[:,:P]],1)
    d,(iy,ix)=ndi.distance_transform_edt(~m,return_indices=True)
    d=d[:,P:-P]; iy=iy[:,P:-P]; ix=(ix[:,P:-P]-P)%W
    A=np.zeros((H,W)); 
    # amplitude map on the line pixels: nearest vertex amplitude
    ly,lx=np.nonzero(msk)
    if len(ly)==0: return A
    from scipy.spatial import cKDTree
    t=cKDTree(pts); _,k=t.query(np.c_[lx,ly]); A[ly,lx]=amps[k]
    return A[iy,ix]*np.exp(-(d/sigma)**2)
for a in arcs:
    if isinstance(a[0],str) and a[0]=='K':
        _,p,tp=a
        U=np.maximum(U,3200*field_along(p,tp,13))
        U=np.maximum(U,800*field_along(p,tp,28))
    elif isinstance(a[0],str) and a[0]=='D':
        _,p,n,tp=a
        pass   # continental rifts: existing lowlands already follow them
    else:
        q,amp=a
        U=np.maximum(U,3000*field_along(q,amp,8))      # main cordillera
        U=np.maximum(U,700*field_along(q,amp,18))      # foothill belt
# modulate the cordilleras with along-strike variation so they are not uniform tubes
def fbm(seed,scales,amps):
    r=np.random.default_rng(seed); out=np.zeros((H,W))
    ky=np.fft.fftfreq(H)[:,None]; kx=np.fft.fftfreq(W)[None,:]; k=np.hypot(kx,ky*1.0)+1e-9
    for sc,am in zip(scales,amps):
        z=np.fft.fft2(r.standard_normal((H,W)))*np.exp(-(k*sc)**2)*(k*sc)**0.5
        f=np.real(np.fft.ifft2(z)); out+=am*f/f.std()
    return out
var=1+0.35*fbm(5,[60,25],[1,0.6])/1.6
U=np.where(U>0,U*np.clip(var,0.4,1.6),U)
U[U<60]=0; U[~land]=0; U[ice]=0
# soft addition: lowlands rise more than existing high ground
e2=e+np.where(U>0,U*np.clip(1-e/5500,0.15,1),U)
e2=np.maximum(e2,np.where(land,1,0))
# ---------------- relief detail ----------------
def ridged(seed):
    r=np.random.default_rng(seed); ky=np.fft.fftfreq(H)[:,None]; kx=np.fft.fftfreq(W)[None,:]; k=np.hypot(kx,ky)+1e-9
    out=np.zeros((H,W)); w=1.0; tot=0
    for sc in [30,15]:
        z=np.fft.fft2(r.standard_normal((H,W)))*np.exp(-(k*sc)**2)*(k*sc)**0.5
        f=np.real(np.fft.ifft2(z)); f/=f.std()
        out+=w*(1-np.abs(np.tanh(f*0.8))); tot+=w; w*=0.55
    return out/tot
Rn=ridged(21); Rn=(Rn-Rn.mean())/Rn.std()
Hn=fbm(31,[30,10,4],[1,0.6,0.3]); Hn/=Hn.std()
amp_m=np.clip((e2-1200)*0.28,0,1000)           # mountains: ridged crests
amp_h=np.clip((e2-200)*0.12,0,120)*(e2<1500)    # uplands: gentle undulation
e3=e2+amp_m*np.clip(Rn,-0.6,2.5)+amp_h*Hn
# keep coast low and smooth: limit by distance from the sea (~10 km/px)
lim=50+380*coast**1.15
e3=np.minimum(e3,lim); e3=np.where(land,np.maximum(e3,1),0)
e3[ice]=e[ice]
# ---------------- existing rivers become valleys ----------------
r8=np.array(Image.open(WORK + '/psd2/lay/new_rivers.png'))[...,3]>0
riv=r8.reshape(H,2,W,2).max(axis=(1,3))
lake=ndi.binary_opening(riv,iterations=1)
rv=ndi.binary_dilation(riv,iterations=1)&land
np.save('riv_old4k.npy',riv)
e3=np.where(rv,e3*0.55,e3)
e3=np.where(ndi.binary_dilation(rv,iterations=2)&~rv&land,e3*0.8,e3)
# ---------------- fluvial erosion (stream-power style carving) ----------------
sea=~land
wet=np.load('wet4k.npy')
# routing roughness: plains need gentle undulation, otherwise flats drain in parallel straight lines
rough=fbm(77,[32,12,5],[1,0.5,0.25]); rough=rough/rough.std()*45
for it in range(3):
    f=priority_flood(priority_carve(e3+rough*np.clip(1-e3/1500,0.2,1)+1.5*np.minimum(coast,60),sea|ice,1e-3),sea|ice,1e-5)
    rec=d8(f,sea|ice)
    acc=accumulate(f,rec,0.2+wet)
    carve=np.clip(np.sqrt(acc)*9,0,None)*np.clip((e3-80)/1500,0,1)
    e3=np.where(land&~ice,np.maximum(e3-carve*np.clip(0.33*e3/np.maximum(carve,1),0,1),np.minimum(e3,50)),e3)
    e3=ndi.gaussian_filter(e3,0.6,mode='wrap')*0.5+e3*0.5
c=np.load('c4k.npy'); lv=np.array([0,50,500,2000,4000,6000,7500,9000])
k=np.clip(c,0,5); lo=lv[k]; hi=lv[k+1]; lo_m=lv[np.maximum(k-1,0)]; hi_p=lv[k+2]
newmt=U>350
upper=np.where(newmt,hi_p+800,hi+0.3*(hi_p-hi)*(k>0))
upper=np.where((k==0)&~newmt,49,upper)
pa=acc[land]
e3=ndi.gaussian_filter(e3,0.8,mode='wrap')*land
q93,q95,q98,q995,q999=np.percentile(pa,[93,95,98,99.5,99.9])
vd=np.clip(np.log(np.maximum(acc,1)/q93)/np.log(q999/q93),0,1)       # 0 at small streams -> 1 at big rivers
# valley width grows with drainage: 1-4 px (10-40 km)
valley=np.zeros_like(land)
for thr,it in [(q95,0),(q98,1),(q995,2),(q999,3)]:
    m=acc>thr
    valley|=ndi.binary_dilation(m,iterations=it) if it else m
valley&=land&~ice
vdist=ndi.grey_dilation(np.where(valley,vd,0),size=(5,5))*valley
tgt=np.where(vdist<0.25,lo+(hi-lo)*0.5*(1-vdist/0.25),lo-(lo-lo_m)*np.clip((vdist-0.25)*1.2,0,0.7))
e3=np.where(valley&(k>=1)&(k<=3),np.minimum(e3,tgt),e3)
bigv=valley&(vdist>0.55)
lower=np.where(k>0,np.where(valley&(k<3),lo_m+0.3*(lo-lo_m),np.where((k==3)&bigv,lo_m+0.6*(lo-lo_m),np.where(k>=3,lo+1,lo-0.08*(lo-lo_m)))),0)
upper=np.where(newmt,hi_p+800,hi+0.3*(hi_p-hi)*(k>0))
upper=np.where((k==0)&~newmt,49,upper)
e3=np.where(land&~ice,np.clip(e3,lower,upper),e3)
e3[~land]=0; e3[ice]=e[ice]

# ---------------- new tectonic ranges: rugged, segmented crests with river gaps ----------------
tavk=ndi.binary_dilation(np.load(WORK + '/psd2/tavok_region.npy').reshape(H,2,W,2).max(axis=(1,3)),iterations=2)
zone=(U>200)&land&~ice&~tavk
crest=np.clip(U/3000.0,0,1.3)
seg=np.clip(0.45+1.2*fbm(91,[12,5],[1,0.5])/1.2,0.0,1.6)          # along-strike segmentation into massifs
rug=np.clip(1+0.45*Rn,0.3,2.0)                                      # crests and spurs
mt=np.minimum(100+3300*(crest**1.5)*seg*rug,5200)
mt=np.minimum(mt,50+380*coast**1.15)                                # still rise gradually from the shore
zw=np.clip((U-200)/400,0,1)                          # soft edge of the zone
under=np.where(zone,np.minimum(e3,e+0.0),e3)          # remove the smooth uplift tube, keep the original ground
e3=np.where(zone,under*(1-zw)+np.maximum(under,mt)*zw,e3)
# rivers that cross a new range cut a gorge through it
rgap=ndi.binary_dilation(riv,iterations=3)&zone
e3=np.where(rgap,np.minimum(e3,140+0.12*np.maximum(e3-140,0)),e3)
rgap2=ndi.binary_dilation(riv,iterations=6)&zone&~rgap
e3=np.where(rgap2,np.minimum(e3,400+0.45*np.maximum(e3-400,0)),e3)

# ---------------- Chenshas rift (graben between Chenshas Lake and the Ha Ninh lake) ----------------
def rift(e3,axis8):
    from scipy.spatial import cKDTree
    ax=np.array(axis8,float)/2.0
    pts=[]
    for a,b in zip(ax[:-1],ax[1:]):
        n=int(np.hypot(*(b-a))*4)+1
        for t in np.linspace(0,1,n,endpoint=False): pts.append(a+(b-a)*t)
    pts.append(ax[-1]); pts=np.array(pts)
    # smooth the axis a little
    pass
    tan=np.gradient(pts,axis=0); tan/=np.maximum(np.hypot(*tan.T),1e-6)[:,None]
    x0,y0=int(pts[:,0].min())-22,int(pts[:,1].min())-22; x1,y1=int(pts[:,0].max())+23,int(pts[:,1].max())+23
    yy,xx=np.mgrid[y0:y1,x0:x1]
    d,k=cKDTree(pts).query(np.c_[xx.ravel(),yy.ravel()]); d=d.reshape(yy.shape); k=k.reshape(yy.shape)
    vx=xx-pts[k,0]; vy=yy-pts[k,1]
    side=np.sign(tan[k,0]*vy-tan[k,1]*vx)            # +1 / -1 either side of the axis
    s_=k/(len(pts)-1)
    r=np.random.default_rng(12)
    def n1(sc):  # along-axis noise
        z=ndi.gaussian_filter1d(r.standard_normal(len(pts)),sc,mode='nearest'); return z/z.std()
    def n2(sc):
        z=ndi.gaussian_filter(r.standard_normal(yy.shape),sc); return z/z.std()
    halfw=np.maximum(3.4+0.7*n1(25),2.8)[k]                          # graben floor half-width varies along the rift
    dd=d+0.8*n2(1.5)                                   # ragged fault scarps
    tap=np.clip(np.minimum(s_,1-s_)/0.15,0,1)
    # asymmetric shoulders: east side a high narrow escarpment, west side a broader, lower flank
    east=side>0
    top=np.where(east,2500,1700)*np.clip(1+0.35*n1(18)[k]*np.where(east,1,-1),0.45,1.5)
    width=np.where(east,6.0,9.0)
    u=np.clip((dd-halfw)/width,0,1)
    prof=np.where(dd<=halfw,0.0,np.sin(np.pi*np.clip(u*1.15,0,1))**0.7)
    prof=np.where(u>0.87,np.clip(1-(u-0.87)/0.13,0,1)*prof,prof)
    sub=e3[y0:y1,x0:x1].copy(); L=land[y0:y1,x0:x1]
    floor=20+6*np.clip(dd/halfw,0,1)
    new=np.where(dd<=halfw,np.minimum(sub,floor),np.maximum(sub*np.clip(1-u*0.3,0.7,1),40+top*prof))
    out_=np.where(dd<halfw+width+4,new,sub)
    blend=np.clip(tap*1.4,0,1)
    out_=sub+(out_-sub)*blend
    e3[y0:y1,x0:x1]=np.where(L,out_,sub)
    return e3
e3=rift(e3,[(2721,1546),(2721,1554),(2722,1560),(2724,1566),(2728,1571),(2727,1577),(2724,1583),(2720,1588),(2713,1592),(2707,1597),(2703,1600),(2699.3,1604),(2698.5,1611),(2700.6,1617),(2705.0,1622),(2707.3,1628),(2708.0,1635),(2709,1642)])
np.save('e_final.npy',e3.astype(np.float32)); np.save('U.npy',U.astype(np.float32))
np.save('acc.npy',acc.astype(np.float32)); np.save('rec.npy',rec); np.save('filled.npy',f.astype(np.float32))
print('max',e3.max(),'land>4000',(e3>4000).sum(),'>2000',(e3>2000).sum())
