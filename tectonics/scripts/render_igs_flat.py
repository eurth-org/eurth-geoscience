import numpy as np, pickle
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrow, Circle, Rectangle
import matplotlib.patheffects as pe
from scipy import ndimage as ndi
from PIL import Image, ImageDraw

out,J,NAMES,FAM,VEL=pickle.load(open('cls_e.pkl','rb'))
V,FRC,CFR,AREA,OM=pickle.load(open('euler.pkl','rb'))
F=np.load('F.npy'); land=np.load('land.npy'); H,W=F.shape
R_KM=6371.0
plt.rcParams['font.family']='Fira Sans'
INK='#1a1a1a'
COL={'D':'#d0202e','C':INK,'K':'#7b3f00','T':'#2c6e49','U':'#8a8a8a'}
RGBC={'D':(208,32,46),'C':(26,26,26),'K':(123,63,0),'T':(44,110,73),'U':(138,138,138)}
halo=[pe.withStroke(linewidth=2.6,foreground='white')]
VCOL='#0a2a5c'

def vel_at(om,x,y):
    lam=np.radians(np.asarray(x)/W*360-180); phi=np.radians(90-np.asarray(y)/H*180)
    r=np.stack([np.cos(phi)*np.cos(lam),np.cos(phi)*np.sin(lam),np.sin(phi)],-1)
    e=np.stack([-np.sin(lam),np.cos(lam),0*lam],-1); n=np.stack([-np.sin(phi)*np.cos(lam),-np.sin(phi)*np.sin(lam),np.cos(phi)],-1)
    v=np.cross(om,r)*R_KM/10; return (v*e).sum(-1),(v*n).sum(-1)
VR={}
for k in NAMES:
    yy,xx=np.nonzero(F[::8,::8]==k); ve,vn=vel_at(OM[k],xx*8+4.,yy*8+4.); sp=np.hypot(ve,vn)
    VR[k]=(np.percentile(sp,5),np.percentile(sp,95))
def pole(om):
    w=np.linalg.norm(om); return np.degrees(np.arcsin(om[2]/w)),np.degrees(np.arctan2(om[1],om[0])),np.degrees(w)
def ll2px(lat,lon): return (lon+180)/360*W,(90-lat)/180*H

# ---------- base: Eurth physical map supplied by the user ----------
nb=np.array(Image.open('newbase_src.png').convert('RGB').resize((W,H),Image.LANCZOS)).astype(int)
NM=np.array(Image.open('newmap_base.png').convert('RGB').resize((W,H),Image.LANCZOS)).astype(float)  # new Eurth map (Dec 2026)
# remove the graticule labels baked into the top and right margins
yy_,xx_=np.mgrid[0:H,0:W]
strip=(yy_<48)|(xx_>W-75)
lum=nb.mean(-1)
txt=strip&(lum<215)&((nb[...,2]-nb[...,0])<70)
txt=ndi.binary_dilation(txt,iterations=2)&strip
_,(iy_,ix_)=ndi.distance_transform_edt(txt,return_indices=True)
nb=nb[iy_,ix_]
top=nb[:52].astype(float); nb[:52]=ndi.median_filter(top,size=(1,61,1))
rgt=nb[:,W-80:].astype(float); nb[:,W-80:]=ndi.median_filter(rgt,size=(61,1,1))
# flat USGS-style base (no relief): classify land / ice / shelf / ocean
r_,g_,b_=nb[...,0],nb[...,1],nb[...,2]
dark=nb.mean(-1)<150                                    # rivers, drawn trench lines, residual text
_,(iy2,ix2)=ndi.distance_transform_edt(dark,return_indices=True)
nb2=nb[iy2,ix2]; r_,g_,b_=nb2[...,0],nb2[...,1],nb2[...,2]
ice=(r_>228)&(g_>228)&(b_>228)
polar_=(np.arange(H)[:,None]>H*0.72)|(np.arange(H)[:,None]<H*0.2)
ice=ice&polar_
landm=(((b_<g_-6)|((r_>g_-8)&(b_<r_)))|((r_>228)&(g_>228)&(b_>228)&~polar_))&~ice
shelf=(~landm)&(~ice)&(r_>150)
landm=ndi.binary_opening(ndi.binary_closing(landm,iterations=2),iterations=1)
ice=ndi.binary_opening(ice,iterations=2)
shelf=ndi.binary_opening(shelf&~landm&~ice,iterations=1)
cls=np.zeros(F.shape,np.uint8); cls[shelf]=1; cls[landm]=2; cls[ice]=3
PALC=np.array([[169,207,234],[212,233,245],[236,227,207],[255,255,255]],np.uint8)
base=PALC[cls]
coast=(ndi.binary_dilation(landm|ice)&~(landm|ice))
base[coast]=[95,110,125]
shedge=ndi.binary_dilation(shelf)&~shelf&~landm&~ice
base[shedge]=[150,190,220]
# ---------- figure & frame ----------
FW,FH=24,17
fig=plt.figure(figsize=(FW,FH),dpi=200)
# header strip
fig.add_artist(Rectangle((0.0,0.962),1,0.038,transform=fig.transFigure,color='#f2f2f2',zorder=0))
fig.add_artist(plt.Line2D([0,1],[0.962,0.962],transform=fig.transFigure,color=INK,lw=1.2))
# IGS mark (original design: stylised strata in a hexagon)
mk=fig.add_axes([0.012,0.964,0.034*FH/FW*1.0,0.034]); mk.set_xlim(-1.1,1.1); mk.set_ylim(-1.1,1.1); mk.axis('off')
hexv=np.array([[np.cos(a),np.sin(a)] for a in np.radians(np.arange(30,390,60))])
mk.add_patch(Polygon(hexv,closed=True,facecolor='#0b4f8a',edgecolor='none'))
for i,(yy,c) in enumerate([(0.35,'#ffffff'),(0.0,'#9cc3e6'),(-0.35,'#ffffff')]):
    xs=np.linspace(-0.85,0.85,40); mk.plot(xs,yy+0.12*np.sin(xs*3.2+i),color=c,lw=2.2,solid_capstyle='round')
fig.text(0.040,0.983,"IGS",fontsize=19,fontweight='bold',color='#0b4f8a',va='center')
fig.text(0.072,0.983,"Ionian Geological Survey",fontsize=13,color=INK,va='center')
fig.text(0.072,0.970,"Planetary Tectonics Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–1",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')

# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(base,extent=(0,W,H,0),interpolation='lanczos')
ax.set_xlim(0,W); ax.set_ylim(H,0)
for lon in range(-180,181,30):
    ax.axvline((lon+180)/360*W,color='#4a5a68',lw=0.35,alpha=0.5,zorder=1)
for lat in range(-90,91,30):
    ax.axhline((90-lat)/180*H,color='#4a5a68',lw=0.35,alpha=0.5,zorder=1)
ax.set_xticks([(l+180)/360*W for l in range(-180,181,30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l<0 else ('E' if l>0 else '')}" for l in range(-180,181,30)],fontsize=8.5,color='#333')
ax.set_yticks([(90-l)/180*H for l in range(-90,91,30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l>0 else ('S' if l<0 else '')}" for l in range(-90,91,30)],fontsize=8.5,color='#333')
ax.tick_params(top=True,right=True,labeltop=True,labelright=True,length=3.5,width=0.6,color='#333',direction='out')
for s in ax.spines.values(): s.set_linewidth(1.0)

def runs(cls,minlen=22):
    c=list(cls); changed=True
    while changed:
        changed=False; i=0; R=[]
        while i<len(c):
            j=i
            while j<len(c) and c[j]==c[i]: j+=1
            R.append([i,j,c[i]]); i=j
        for k,(i,j,v) in enumerate(R):
            if j-i<minlen and len(R)>1:
                nb=R[k-1][2] if k>0 else R[k+1][2]
                if 0<k<len(R)-1 and (R[k+1][1]-R[k+1][0])>(R[k-1][1]-R[k-1][0]): nb=R[k+1][2]
                for q in range(i,j): c[q]=nb
                changed=True; break
    R=[];i=0
    while i<len(c):
        j=i
        while j<len(c) and c[j]==c[i]: j+=1
        R.append((i,j,c[i])); i=j
    return R
def snap(s):
    p=s['p']
    for end in (0,-1):
        for x,y,L in J:
            if s['a'] in L and s['b'] in L and np.hypot(p[end,0]-x,p[end,1]-y)<45: p[end]=(x,y)

records=[]
for s in out:
    if s['L']<40: continue
    snap(s); p,t,n,cls=s['p'],s['t'],s['n'],s['cls']
    for i,j,c in runs(cls):
        seg=p[i:min(j+1,len(p))]
        if len(seg)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        kind='K' if (c=='C' and ca>0.42 and cb>0.42) else c
        records.append((s['a'],s['b'],seg,kind))
        xs,ys=seg[:,0],seg[:,1]
        if kind=='D':
            ax.plot(xs,ys,color=COL['D'],lw=3.8,solid_capstyle='round',zorder=5)
            ax.plot(xs,ys,color='white',lw=1.0,zorder=6)
        elif kind in('C','K'):
            col=COL[kind]; ax.plot(xs,ys,color=col,lw=2.0,solid_capstyle='round',zorder=5)
            over=1 if cb>=ca else -1; sides=[over] if kind=='C' else [1,-1]
            for q,m in enumerate(range(i+12,j,24)):
                if m>=len(p): break
                sg=sides[q%len(sides)]; c0=p[m]; tt=t[m]; nn=n[m]*sg; sz=24
                ax.add_patch(Polygon([c0-tt*sz/2,c0+tt*sz/2,c0+nn*sz*0.9],closed=True,color=col,lw=0,zorder=6))
        elif kind=='T':
            ax.plot(xs,ys,color=COL['T'],lw=2.2,solid_capstyle='round',zorder=5)
            if j-i>70:
                for m in range(i+35,j-20,120):
                    d=np.sign(s['vt'][m]) or 1
                    for sg in (1,-1):
                        c0=p[m]+n[m]*sg*16-t[m]*sg*d*20; dv=t[m]*sg*d*40
                        # half-arrow (one-sided head), USGS strike-slip style
                        tip=c0+dv; back=tip-t[m]*sg*d*13+n[m]*sg*8
                        ax.plot([c0[0],tip[0]],[c0[1],tip[1]],color=COL['T'],lw=1.2,zorder=6)
                        ax.plot([tip[0],back[0]],[tip[1],back[1]],color=COL['T'],lw=1.2,zorder=6)
        else:
            ax.plot(xs,ys,color=COL['U'],lw=2.0,ls=(0,(4,2.5)),zorder=5)

# boundary raster for polar insets
lay=Image.fromarray(base.copy()); dr=ImageDraw.Draw(lay)
for a,b,seg,kind in records:
    pts=[tuple(map(float,q)) for q in seg]
    dr.line(pts,fill=RGBC[kind],width=7 if kind=='D' else 5)
lay=np.array(lay)

# velocity field (rates in cm/yr)
bm=np.zeros(F.shape,bool); bm[:,1:]|=F[:,1:]!=F[:,:-1]; bm[1:,:]|=F[1:,:]!=F[:-1,:]
bd=ndi.distance_transform_edt(~bm)
LAB={2:[(265,925),(3850,960)],22:[(818,830)],13:[(1359,560)],12:[(1157,760)],18:[(1468,790)],87:[(1387,1600)],
     1:[(1800,190)],86:[(2000,1735)],14:[(1840,1130)],11:[(2470,900)],4:[(3220,640)],59:[(3250,1290)],48:[(1080,1180)]}
BIG={1,2,86,14,11,4,59,48}
gy,gx=np.mgrid[110:H-30:150,75:W:150]; gy=(gy+((gx//150)%2)*75).reshape(-1); gx=gx.reshape(-1)
keep=gy<H-30; gx,gy=gx[keep],gy[keep]
ok=bd[gy,gx]>45
for k,L in LAB.items():
    for (lx_,ly_) in L:
        bg=k in BIG; ok&=~((np.abs(gx-lx_)<(210 if bg else 115))&(np.abs(gy-ly_)<(60 if bg else 42)))
pk=F[gy,gx]
for k in NAMES:
    m=(pk==k)&ok
    if not m.any(): continue
    ve,vn=vel_at(OM[k],gx[m].astype(float),gy[m].astype(float))
    ax.quiver(gx[m],gy[m],ve*13,-vn*13,angles='xy',scale_units='xy',scale=1,color=VCOL,width=0.0014,
              headwidth=4,headlength=4.5,headaxislength=4,pivot='middle',zorder=7)

# plate names (USGS style: upright caps, letter-spaced)
def spaced(s): return ' '.join(s.upper())
for k,L in LAB.items():
    for (x,y) in L:
        bg=k in BIG
        nm=spaced(NAMES[k])+("  P L A T E" if bg else "")
        dyn=(16 if bg else 12)
        if k==2 and x>3000: nm=spaced(NAMES[k])+"\nP L A T E"; dyn=48
        ax.text(x,y-dyn,nm,linespacing=1.1,ha='center',va='center',
                fontsize=12.5 if bg else 7.6,fontweight='bold',color='#222',path_effects=halo,zorder=8)
        a0,a1=VR[k]
        ax.text(x,y+(14 if bg else 9),(f"{a0:.1f}–{a1:.1f} cm/yr" if a1-a0>=0.15 else f"{a1:.1f} cm/yr"),ha='center',va='center',
                fontsize=8.5 if bg else 6.5,color='#333',fontstyle='italic',path_effects=halo,zorder=8)
ABBR={1:'AR',2:'TH',4:'EU',11:'AD',12:'PA',13:'HE',14:'DA',18:'AL',22:'TI',48:'AU',59:'MA',86:'AN',87:'HK'}
# Euler poles on main map (|lat|<45)
def star(axx,x,y,lab,s=11):
    axx.plot(x,y,marker='*',ms=s,mfc='#ffffff',mec=INK,mew=1.0,zorder=9)
    axx.text(x+22,y-14,lab,fontsize=7.5,fontweight='bold',color=INK,path_effects=halo,zorder=9)
for k in NAMES:
    la,lo,w=pole(OM[k])
    if abs(la)<45:
        x,y=ll2px(la,lo); star(ax,x,y,ABBR[k])
# triple junctions
code={'D':'R','C':'T','K':'T','T':'F','U':'?'}; order={'R':0,'T':1,'F':2,'?':3}
jrows=[]
for idx,(x,y,L) in enumerate(sorted(J,key=lambda j:(j[1]//200,j[0])),1):
    let=[]
    for a in L:
        for b in L:
            if a>=b: continue
            best=None
            for ra,rb,seg,kind in records:
                if {ra,rb}!={a,b}: continue
                dm=np.hypot(seg[:,0]-x,seg[:,1]-y).min()
                if best is None or dm<best[0]: best=(dm,kind)
            if best: let.append(code[best[1]])
    jrows.append((idx,[NAMES[l] for l in L],'-'.join(sorted(let,key=lambda c:order[c]))))
    ax.add_patch(Circle((x,y),21,facecolor='white',edgecolor=INK,lw=1.2,zorder=9))
    ax.text(x,y+1,str(idx),ha='center',va='center',fontsize=7.5,fontweight='bold',zorder=10)

# ---------- polar insets ----------
def polar(rect,north,title):
    ia=fig.add_axes(rect); N=900; R=1.0; LIM=45
    u=np.linspace(-1,1,N); X,Y=np.meshgrid(u,-u)
    r=np.hypot(X,Y); colat=r*LIM
    lon=np.degrees(np.arctan2(X,-Y)) if north else np.degrees(np.arctan2(X,Y))
    lat=90-colat if north else -90+colat
    px=((lon+180)/360*W).astype(int)%W; py=np.clip(((90-lat)/180*H).astype(int),0,H-1)
    img=lay[py,px].copy(); img[r>1]=255
    ia.imshow(img,extent=(-1,1,-1,1),interpolation='lanczos')
    th=np.linspace(0,2*np.pi,400)
    for c in (15,30,45):
        ia.plot(c/LIM*np.cos(th),c/LIM*np.sin(th),color='#4a5a68',lw=0.4 if c<45 else 1.0,alpha=0.6 if c<45 else 1)
    for L0 in range(0,360,30):
        a=np.radians(L0); dx,dy=(np.sin(a),-np.cos(a)) if north else (np.sin(a),np.cos(a))
        ia.plot([0,dx],[0,dy],color='#4a5a68',lw=0.4,alpha=0.6)
        lab=L0 if L0<=180 else L0-360
        ia.text(dx*1.09,dy*1.09,f"{abs(lab)}°{'E' if 0<lab<180 else ('W' if lab<0 else '')}",fontsize=6.5,ha='center',va='center',color='#333')
    # velocity arrows
    g=np.linspace(-0.92,0.92,15); GX,GY=np.meshgrid(g,g); GX=GX.ravel(); GY=GY.ravel()
    rr=np.hypot(GX,GY); m=rr<0.95; GX,GY,rr=GX[m],GY[m],rr[m]
    lo=np.arctan2(GX,-GY) if north else np.arctan2(GX,GY)
    la=(90-rr*LIM) if north else (-90+rr*LIM)
    pxg=(((np.degrees(lo)+180)/360*W).astype(int))%W; pyg=np.clip(((90-la)/180*H).astype(int),0,H-1)
    kk=F[pyg,pxg]; okk=bd[pyg,pxg]>30
    for k in NAMES:
        s=(kk==k)&okk
        if not s.any(): continue
        ve,vn=vel_at(OM[k],pxg[s]+0.5,pyg[s]+0.5)
        L_=lo[s]
        if north: ex,ey=np.cos(L_),np.sin(L_); nx,ny=-np.sin(L_),np.cos(L_)
        else:     ex,ey=np.cos(L_),-np.sin(L_); nx,ny=np.sin(L_),np.cos(L_)
        U=ve*ex+vn*nx; Vv=ve*ey+vn*ny
        ia.quiver(GX[s],GY[s],U*0.016,Vv*0.016,angles='xy',scale_units='xy',scale=1,color=VCOL,width=0.004,
                  headwidth=4,headlength=4.5,headaxislength=4,pivot='middle',zorder=5)
    # poles in this hemisphere
    for k in NAMES:
        pla,plo,w=pole(OM[k])
        if (north and pla>=45) or ((not north) and pla<=-45):
            rr_=(90-abs(pla))/LIM; a=np.radians(plo)
            x,y=(rr_*np.sin(a),-rr_*np.cos(a)) if north else (rr_*np.sin(a),rr_*np.cos(a))
            ia.plot(x,y,marker='*',ms=10,mfc='white',mec=INK,mew=1.0,zorder=8)
            ia.text(x+0.04,y+0.035,ABBR[k],fontsize=7,fontweight='bold',path_effects=halo,zorder=8)
    # plate names for main polar plate
    k=1 if north else 86
    ia.text(0,(-0.33 if north else 0.30),spaced(NAMES[k]),ha='center',fontsize=9,fontweight='bold',color='#222',path_effects=halo,zorder=9)
    ia.plot(0,0,marker='+',ms=9,color=INK,mew=1.2,zorder=9)
    ia.set_xlim(-1.2,1.2); ia.set_ylim(-1.2,1.2); ia.set_aspect('equal'); ia.axis('off')
    ia.set_title(title,fontsize=10.5,fontweight='bold',loc='left',pad=2)
side=0.19; hh=side*FW/FH
polar([0.778,0.915-hh,side,hh],True,"NORTH POLAR REGION (north of 45°N)")
polar([0.778,0.915-2*hh-0.028,side,hh],False,"SOUTH POLAR REGION (south of 45°S)")
fig.text(0.775,0.915-2*hh-0.04,"Azimuthal equidistant projection centred on the poles.\nArrows: local plate velocity. Stars: Euler poles poleward of 45°.",fontsize=7.8,color='#444',va='top')

# scale bar (true at equator: 10 km per source pixel)
axpos=ax.get_position(); km_per_fig=40030/axpos.width
sb=fig.add_axes([axpos.x0,axpos.y0-0.058,axpos.width*0.30,0.02]); sb.axis('off')
sb.set_xlim(0,6000*1.12); sb.set_ylim(0,1)
for i,x0 in enumerate(range(0,6000,1000)):
    sb.add_patch(Rectangle((x0,0.45),1000,0.18,facecolor=INK if i%2==0 else 'white',edgecolor=INK,lw=0.6))
    sb.text(x0,0.95,f"{x0:,}".replace(',',' '),fontsize=7,ha='center',va='center')
sb.text(6000,0.95,"6 000 km",fontsize=7,ha='left',va='center')
sb.text(0,0.05,"SCALE AT THE EQUATOR ≈ 1:"+f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',',' ')+"   (equirectangular projection)",fontsize=7,va='center')
sb.set_position([axpos.x0,axpos.y0-0.06,(6000*1.12)/km_per_fig,0.024])

# ---------- EXPLANATION ----------
EX=fig.add_axes([0.035,0.035,0.27,0.27]); EX.set_xlim(0,100); EX.set_ylim(0,100); EX.axis('off')
EX.text(0,99,"EXPLANATION",fontsize=13,fontweight='bold',va='top')
EX.text(0,91,"Plate boundaries",fontsize=9.5,fontstyle='italic',va='top')
def sym(y,kind,label,desc):
    xs=np.array([1,15])
    if kind=='D': EX.plot(xs,[y,y],color=COL['D'],lw=3.8); EX.plot(xs,[y,y],color='white',lw=1.0)
    elif kind in('C','K'):
        EX.plot(xs,[y,y],color=COL[kind],lw=2.0)
        for i,xx in enumerate(np.linspace(3.5,12.5,4)):
            up=1 if kind=='C' or i%2==0 else -1
            EX.add_patch(Polygon([(xx-1.1,y),(xx+1.1,y),(xx,y+up*3.8)],color=COL[kind],lw=0))
    elif kind=='T':
        EX.plot(xs,[y,y],color=COL['T'],lw=2.2)
        EX.plot([4,12],[y+2.6,y+2.6],color=COL['T'],lw=1.1); EX.plot([12,10],[y+2.6,y+4.4],color=COL['T'],lw=1.1)
        EX.plot([12,4],[y-2.6,y-2.6],color=COL['T'],lw=1.1); EX.plot([4,6],[y-2.6,y-4.4],color=COL['T'],lw=1.1)
    elif kind=='U': EX.plot(xs,[y,y],color=COL['U'],lw=2.0,ls=(0,(4,2.5)))
    EX.text(19,y+1.6,label,fontsize=9,fontweight='bold',va='center')
    EX.text(19,y-3.0,desc,fontsize=7.6,color='#444',va='center')
sym(83,'D','Divergent boundary — spreading ridge or rift','Plates move apart')
sym(73,'C','Convergent boundary — subduction zone','Sawteeth on overriding plate')
sym(63,'K','Convergent boundary — continental collision','Continental crust on both sides; sawteeth on both')
sym(53,'T','Transform boundary','Half-arrows show relative sense of motion')
sym(43,'U','Boundary with low relative motion','Relative velocity less than 0.3 cm/yr')
EX.text(0,35,"Other symbols",fontsize=9.5,fontstyle='italic',va='top')
EX.add_patch(Circle((8,27),2.0,facecolor='white',edgecolor=INK,lw=1.0)); EX.text(8,27,'5',fontsize=6.5,ha='center',va='center',fontweight='bold')
EX.text(19,27,"Triple junction and reference number",fontsize=9,va='center')
EX.plot(8,18,marker='*',ms=11,mfc='white',mec=INK,mew=1.0); EX.text(19,18,"Euler (rotation) pole and plate abbreviation",fontsize=9,va='center')
EX.text(19,9,"Plate velocity vector — arrow shown = 5 cm/yr (map scale)",fontsize=9,va='center')
EX.text(0,1,"Base: tan = land, white = ice, pale blue = continental shelf, blue = deep ocean.",fontsize=7.6,color='#444',va='bottom')
# true-scale 5 cm/yr arrow length on map: 65 data px
apx=65/W*ax.get_position().width   # fig fraction
exw=EX.get_position().width; L5=apx/exw*100
EX.annotate('',xy=(2+L5,9),xytext=(2,9),arrowprops=dict(arrowstyle='-|>',color=VCOL,lw=1.4,mutation_scale=9))

# ---------- Euler pole table ----------
TB=fig.add_axes([0.32,0.035,0.215,0.27]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. EULER POLES AND PLATE VELOCITIES",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[90,90],color=INK,lw=1.0); TB.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Plate','left'),(24,'Abbr.','center'),(45,'Pole lat.','right'),(63,'Pole long.','right'),(80,'ω (°/Myr)','right'),(100,'v (cm/yr)','right')]:
    TB.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
rows=sorted(NAMES,key=lambda k:-V[k])
for r,k in enumerate(rows):
    y=80-r*5.6; la,lo,w=pole(OM[k]); a0,a1=VR[k]
    TB.text(0,y,NAMES[k],fontsize=8.2,va='center'); TB.text(24,y,ABBR[k],fontsize=8.2,va='center',ha='center')
    TB.text(45,y,f"{abs(la):.1f}°{'N' if la>=0 else 'S'}",fontsize=8.2,va='center',ha='right')
    TB.text(63,y,f"{abs(lo):.1f}°{'E' if lo>=0 else 'W'}",fontsize=8.2,va='center',ha='right')
    TB.text(80,y,f"{w:.3f}",fontsize=8.2,va='center',ha='right')
    TB.text(100,y,(f"{a0:.1f}–{a1:.1f}" if a1-a0>=0.15 else f"{a1:.1f}"),fontsize=8.2,va='center',ha='right')
yb=80-len(rows)*5.6+2.4; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,"Poles from least-squares inversion of plate-motion directions (Morimoto, 1968);\nspeeds v = 1.5 + 16·SP + 2.5·RP − 2.5·CF − 3·CC after Fortunato and Ueda (1975).\nArgic and Antargic (polar caps): direction prescribed at the plate centroid.",
        fontsize=6.8,color='#444',va='top')

# ---------- triple junction table ----------
TJ=fig.add_axes([0.55,0.035,0.20,0.27]); TJ.set_xlim(0,100); TJ.set_ylim(0,100); TJ.axis('off')
TJ.text(0,99,"TABLE 2. TRIPLE JUNCTIONS",fontsize=10.5,fontweight='bold',va='top')
TJ.plot([0,100],[90,90],color=INK,lw=1.0); TJ.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'No.','left'),(9,'Plates','left'),(100,'Type','right')]:
    TJ.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
for r,(i,pl,typ) in enumerate(jrows):
    y=80.5-r*3.55
    TJ.text(0,y,str(i),fontsize=7.4,va='center'); TJ.text(9,y,' – '.join(pl),fontsize=7.4,va='center')
    TJ.text(100,y,typ,fontsize=7.4,va='center',ha='right',fontweight='bold')
yb=80.5-len(jrows)*3.55+1.6; TJ.plot([0,100],[yb,yb],color=INK,lw=1.0)
TJ.text(0,yb-1.5,"R, ridge; T, trench; F, transform fault.",fontsize=6.8,color='#444',va='top')

NOTES="Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\nCoastlines, ice limits, and shelf limits from the IGS global coastline\ndatabase, version 3 (Kobayashi-Ferrante and Russo, 2019).\nEuler poles from least-squares inversion of plate-motion directions (Morimoto,\n1968; De Marchi and others, 2010); plate speeds scaled to driving forces after\nFortunato and Ueda (1975). Boundary segments are classified as transform where\nrelative motion is within 35° of the boundary trend. Triple-junction notation\nafter Mancini and Morimoto (1969)."
# ---------- title block (in-world) ----------
X0=0.77; y=0.318
fig.text(X0,y,"TECTONIC MAP OF EURTH",fontsize=20,fontweight='bold',color=INK,va='top'); y-=0.022
fig.text(X0,y,"Plate Boundaries, Euler Poles, Plate Velocities,\nand Triple Junctions",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Matsumoto-Rinaldi, Kenji Ferraro, Sara Hayashi,\nand Lorenzo Takeda Bianchi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"De Marchi, C., Sato-Gordini, R., and Argenti, D., 2010, Geologically current plate motions—\n   The IONVEL model: Geophysical Journal of the Ionian Astronomical Society, v. 181, p. 1–80.",
"Fortunato, D., and Ueda, S., 1975, On the relative importance of the driving forces of plate\n   motion: Geophysical Journal of the Ionian Astronomical Society, v. 43, p. 163–200.",
"Kobayashi-Ferrante, A., and Russo, M., 2019, IGS global coastline and continental-shelf\n   database, version 3: Ionian Geological Survey Data Series 1147.",
"Mancini, D.P., and Morimoto, T., 1969, Evolution and stability of triple junctions: Annals of the\n   Ionian Academy of Sciences, v. 224, p. 125–133.",
"Morimoto, T., 1968, Rigid crustal blocks and their rotation about Euler poles: Ionian Journal of\n   Geophysical Research, v. 73, p. 1959–1982.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–1",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_tectonic_map_eurth_flat.png',dpi=200,facecolor='white')
print('done')
