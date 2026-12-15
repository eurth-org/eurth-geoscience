import numpy as np, pickle
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrow, Circle
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
from scipy import ndimage as ndi
out,J,NAMES,FAM,VEL=pickle.load(open('cls.pkl','rb'))
F=np.load('F.npy'); land=np.load('land.npy'); H,W=F.shape
plt.rcParams['font.family']='Fira Sans'
COL={'D':'#d7191c','C':'#1f3a73','K':'#6a2c70','T':'#1a9641','U':'#7a7a7a'}
halo=[pe.withStroke(linewidth=3,foreground='white')]

# ---------- base map ----------
from PIL import Image
_im=np.array(Image.open('src.png').convert('RGB')).astype(int)
_bad=ndi.binary_dilation(_im.mean(-1)<95,iterations=3)
_,(_iy,_ix)=ndi.distance_transform_edt(_bad,return_indices=True)
land=land[_iy,_ix]
land=ndi.binary_opening(ndi.binary_closing(land==1,iterations=1),iterations=1).astype(int)
ocean=np.array([0.874,0.906,0.933]); cont=np.array([0.945,0.918,0.855])
rgb=np.where(land[...,None]==1,cont,ocean)
# subtle plate tint by motion family
TINT={'R':(0.85,0.55,0.55),'B':(0.55,0.6,0.85),'G':(0.55,0.8,0.58),'Y':(0.85,0.78,0.5)}
tint=np.zeros_like(rgb)
for k,f in FAM.items(): tint[F==k]=TINT[f]
rgb=rgb*0.82+tint*0.18
# coastline darkening
edge=ndi.binary_dilation(land==1)^ndi.binary_erosion(land==1)
rgb[edge]=rgb[edge]*0.80

fig=plt.figure(figsize=(22,15.2),dpi=200)
ax=fig.add_axes([0.04,0.30,0.92,0.62])
ax.imshow(rgb,extent=(0,W,H,0),interpolation='lanczos')
ax.set_xlim(0,W); ax.set_ylim(H,0)
# graticule
for lon in range(-180,181,30):
    x=(lon+180)/360*W; ax.axvline(x,color='#5a6b7a',lw=0.4,alpha=0.45,zorder=1)
for lat in range(-90,91,30):
    y=(90-lat)/180*H; ax.axhline(y,color='#5a6b7a',lw=0.4,alpha=0.45,zorder=1)
ax.set_xticks([(l+180)/360*W for l in range(-180,181,30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l<0 else ('E' if l>0 else '')}" for l in range(-180,181,30)],fontsize=9,color='#333')
ax.set_yticks([(90-l)/180*H for l in range(-90,91,30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l>0 else ('S' if l<0 else '')}" for l in range(-90,91,30)],fontsize=9,color='#333')
ax.tick_params(top=True,right=True,labeltop=True,labelright=True,length=4,width=0.6,color='#333')
for s in ax.spines.values(): s.set_linewidth(1.2)

# ---------- helpers ----------
def runs(cls,minlen=22):
    c=list(cls)
    # merge short runs into neighbours
    changed=True
    while changed:
        changed=False; i=0; R=[]
        while i<len(c):
            j=i
            while j<len(c) and c[j]==c[i]: j+=1
            R.append([i,j,c[i]]); i=j
        for k,(i,j,v) in enumerate(R):
            if j-i<minlen and len(R)>1:
                nb=R[k-1][2] if k>0 else R[k+1][2]
                if k>0 and k<len(R)-1 and (R[k+1][1]-R[k+1][0])>(R[k-1][1]-R[k-1][0]): nb=R[k+1][2]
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
            if s['a'] in L and s['b'] in L and np.hypot(p[end,0]-x,p[end,1]-y)<45:
                p[end]=(x,y)
STEP=3
records=[]   # for junction typing
for s in out:
    if s['L']<40: continue
    snap(s)
    p,t,n,cls=s['p'],s['t'],s['n'],s['cls']
    for i,j,c in runs(cls):
        j2=min(j+1,len(p)); seg=p[i:j2]
        if len(seg)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        kind=c
        if c=='C' and ca>0.42 and cb>0.42: kind='K'
        records.append((s['a'],s['b'],seg,kind))
        xs,ys=seg[:,0],seg[:,1]
        if kind=='D':
            ax.plot(xs,ys,color=COL['D'],lw=4.2,solid_capstyle='round',zorder=5)
            ax.plot(xs,ys,color='white',lw=1.1,zorder=6)
            # divergence arrows
            if j-i>90:
                for m in range(i+45,j-30,140):
                    for sg in (1,-1):
                        x0,y0=p[m]+sg*n[m]*16
                        ax.add_patch(FancyArrow(x0,y0,sg*n[m][0]*40,sg*n[m][1]*40,width=5,head_width=17,head_length=16,
                                     length_includes_head=True,color=COL['D'],lw=0,zorder=6))
        elif kind in ('C','K'):
            col=COL[kind]
            ax.plot(xs,ys,color=col,lw=2.6,solid_capstyle='round',zorder=5)
            # teeth: on overriding plate side (+n = b side)
            over=1 if cb>=ca else -1
            sides=[over] if kind=='C' else [1,-1]
            sp=24  # samples (~72 px)
            for k,m in enumerate(range(i+sp//2,j,sp)):
                if m>=len(p): break
                sg=sides[k%len(sides)]
                c0=p[m]; tt=t[m]; nn=n[m]*sg; sz=26
                tri=[c0-tt*sz/2, c0+tt*sz/2, c0+nn*sz*0.95]
                ax.add_patch(Polygon(tri,closed=True,color=col,lw=0,zorder=6))
        elif kind=='T':
            ax.plot(xs,ys,color=COL['T'],lw=2.8,solid_capstyle='round',zorder=5)
            if j-i>70:
                for m in range(i+35,j-20,120):
                    vt=s['vt'][m]; d=np.sign(vt) or 1
                    for sg in (1,-1):
                        c0=p[m]+n[m]*sg*20 - t[m]*sg*d*22
                        dv=t[m]*sg*d*44
                        ax.add_patch(FancyArrow(c0[0],c0[1],dv[0],dv[1],width=4,head_width=14,head_length=14,
                                     length_includes_head=True,color=COL['T'],lw=0,zorder=6))
        else:
            ax.plot(xs,ys,color=COL['U'],lw=2.4,ls=(0,(4,2.5)),zorder=5)

# ---------- plate names + motion arrows ----------
DIRV={'R':(-1,0),'B':(1,0),'G':(0,-1),'Y':(0,1)}
DIRT={'R':'W','B':'E','G':'N','Y':'S'}
def anchors(k):
    m=(F==k)
    if k==2:
        res=[]
        for half in (slice(0,W//2),slice(W//2,W)):
            mm=np.zeros_like(m); mm[:,half]=m[:,half]
            dt=ndi.distance_transform_edt(mm); y,x=np.unravel_index(dt.argmax(),dt.shape); res.append((x,y,dt.max()))
        return res
    dt=ndi.distance_transform_edt(m); y,x=np.unravel_index(dt.argmax(),dt.shape); return [(x,y,dt.max())]
OVR={2:[(265,925),(3836,960)],22:[(818,830)],13:[(1359,560)],12:[(1157,760)],18:[(1468,790)],87:[(1387,1600)],1:[(1800,190)],86:[(2000,1735)],14:[(1840,1130)],11:[(2470,900)],4:[(3220,640)],59:[(3250,1290)],48:[(1080,1180)]}
for k,name in NAMES.items():
    for (x,y,r) in ([(a,b,(200 if k in (1,2,86,14,11,4,59,48) else (60 if k in (12,18,22) else 30))) for a,b in OVR[k]] if k in OVR else anchors(k)):
        big=r>110
        fs=17 if big else (11 if r>45 else 8)
        ax.text(x,y-(28 if big else 16),f"{name.upper()}",ha='center',va='center',fontsize=fs,fontweight='bold',
                color='#2b2b2b',path_effects=halo,zorder=8,fontstyle='italic')
        ax.text(x,y+(2 if big else 0),"PLATE",ha='center',va='center',fontsize=fs*0.5,color='#444',path_effects=halo,zorder=8)
        f=FAM[k]; dx,dy=DIRV[f]; L=150 if big else (80 if r>45 else 45)
        y0=y+(55 if big else 30)
        cy=y0+(L/2 if dy else 0)
        x0=x-dx*L/2; y1=cy-dy*L/2
        ax.add_patch(FancyArrow(x0,y1,dx*L,dy*L,width=L*0.12,head_width=L*0.32,head_length=L*0.28,length_includes_head=True,
                     facecolor='#111',edgecolor='white',lw=1.0,zorder=8))

# ---------- triple junctions ----------
code={'D':'R','C':'T','K':'T','T':'F','U':'?'}
order={'R':0,'T':1,'F':2,'?':3}
jrows=[]
J2=sorted(J,key=lambda j:(j[1]//200,j[0]))
for idx,(x,y,L) in enumerate(J2,1):
    letters=[]
    for a in L:
        for b in L:
            if a>=b: continue
            best=None
            for ra,rb,seg,kind in records:
                if {ra,rb}!={a,b}: continue
                d=np.hypot(seg[:,0]-x,seg[:,1]-y)
                cand=np.where((d>30)&(d<160))[0]
                dm=d.min()
                if best is None or dm<best[0]: best=(dm,kind)
            if best: letters.append((code[best[1]],a,b))
    typ='-'.join(sorted([l[0] for l in letters],key=lambda c:order[c]))
    jrows.append((idx,[NAMES[l] for l in L],typ))
    ax.add_patch(Circle((x,y),24,facecolor='#ffd23f',edgecolor='black',lw=1.4,zorder=9))
    ax.text(x,y+1,str(idx),ha='center',va='center',fontsize=8.5,fontweight='bold',zorder=10)
pickle.dump(jrows,open('jrows.pkl','wb'))

# ---------- title ----------
fig.text(0.04,0.965,"TECTONIC MAP OF EURTH",fontsize=30,fontweight='bold',color='#1b1b1b',family='Crimson Text')
fig.text(0.04,0.938,"Plate boundaries (divergent, convergent, transform) and triple junctions, derived from absolute plate motion · Equirectangular projection",
         fontsize=13,color='#444')

# ---------- legend ----------
lx=fig.add_axes([0.04,0.03,0.40,0.235]); lx.set_xlim(0,100); lx.set_ylim(0,100); lx.axis('off')
lx.text(0,96,"LEGEND",fontsize=15,fontweight='bold',va='top')
def sample(y,kind,label,desc):
    xs=np.array([2,16])
    if kind=='D':
        lx.plot(xs,[y,y],color=COL['D'],lw=4.2); lx.plot(xs,[y,y],color='white',lw=1.1)
    elif kind in('C','K'):
        lx.plot(xs,[y,y],color=COL[kind],lw=2.6)
        for i,xx in enumerate(np.linspace(4,14,4)):
            up = 1 if kind=='C' or i%2==0 else -1
            lx.add_patch(Polygon([(xx-1.1,y),(xx+1.1,y),(xx,y+up*4.2)],color=COL[kind],lw=0))
    elif kind=='T':
        lx.plot(xs,[y,y],color=COL['T'],lw=2.8)
        lx.annotate('',xy=(13,y+3.5),xytext=(5,y+3.5),arrowprops=dict(arrowstyle='-|>',color=COL['T'],lw=1.6))
        lx.annotate('',xy=(5,y-3.5),xytext=(13,y-3.5),arrowprops=dict(arrowstyle='-|>',color=COL['T'],lw=1.6))
    elif kind=='U':
        lx.plot(xs,[y,y],color=COL['U'],lw=2.4,ls=(0,(4,2.5)))
    lx.text(20,y+2.2,label,fontsize=11.5,fontweight='bold',va='center')
    lx.text(20,y-4.2,desc,fontsize=9.2,color='#444',va='center')
sample(80,'D','Divergent boundary (ridge / rift)','Plates move apart; arrows show spreading direction')
sample(65,'C','Convergent boundary – subduction','Teeth point toward the overriding plate (continental or more buoyant)')
sample(50,'K','Convergent boundary – continental collision','Continental crust on both sides: mountain building, no clear subduction')
sample(35,'T','Transform boundary (conservative)','Lateral sliding; half-arrows show the sense of shear')
sample(20,'U','Boundary with undetermined relative motion','Plates moving in the same direction: type depends on their speed difference')
lx.add_patch(Circle((9,5.5),2.6,facecolor='#ffd23f',edgecolor='black',lw=1.2)); lx.text(9,5.5,'n',ha='center',va='center',fontsize=9,fontweight='bold')
lx.text(20,7.7,'Triple junction',fontsize=11.5,fontweight='bold',va='center')
lx.text(20,1.3,'Type in table: R = ridge, T = trench, F = transform fault',fontsize=9.2,color='#444',va='center')
# motion key
mx=fig.add_axes([0.45,0.03,0.17,0.235]); mx.set_xlim(0,100); mx.set_ylim(0,100); mx.axis('off')
mx.text(0,96,"PLATE MOTION",fontsize=15,fontweight='bold',va='top')
for i,(f,lab) in enumerate([('R','Westward'),('B','Eastward'),('G','Northward'),('Y','Southward')]):
    y=78-i*15
    mx.add_patch(plt.Rectangle((2,y-5),12,10,color=np.array(TINT[f])*0.7+0.3*np.array([.95,.93,.88]),lw=0))
    dx,dy=DIRV[f]
    mx.add_patch(FancyArrow(8-dx*4,y+dy*3.5,dx*8,-dy*7,width=1.2,head_width=3.6,head_length=2.6,length_includes_head=True,color='#111',lw=0))
    mx.text(19,y,lab,fontsize=11.5,va='center')
mx.text(0,12,"Background tint: motion group.\nLight = continental crust,\nblue = oceanic crust.\nAll plates assumed equally fast.",fontsize=9,color='#444',va='center')
# junction table
tx=fig.add_axes([0.63,0.03,0.33,0.235]); tx.set_xlim(0,100); tx.set_ylim(0,100); tx.axis('off')
tx.text(0,96,"TRIPLE JUNCTIONS",fontsize=15,fontweight='bold',va='top')
n=len(jrows); half=(n+1)//2
for c,rows in enumerate([jrows[:half],jrows[half:]]):
    x0=c*51
    tx.text(x0,86,"No.  Plates",fontsize=8.5,color='#666',va='center'); tx.text(x0+42,86,"Type",fontsize=8.5,color='#666',va='center',ha='center')
    for r,(i,pl,typ) in enumerate(rows):
        y=80-r*7.2
        tx.text(x0,y,f"{i:>2}",fontsize=9,fontweight='bold',va='center')
        tx.text(x0+4.5,y,' – '.join(pl),fontsize=8.2,va='center')
        tx.text(x0+42,y,typ,fontsize=9,fontweight='bold',va='center',ha='center',color='#7a1f1f')
fig.savefig('tectonic_map_eurth.png',dpi=200,facecolor='white')
for r in jrows: print(r)
