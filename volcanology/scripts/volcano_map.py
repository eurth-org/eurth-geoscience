import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Circle, Rectangle, RegularPolygon, Ellipse
from matplotlib.lines import Line2D
D=json.load(open('volc.json')); VOL,RIDGE,HOT,LIP,RISE,IRIFT=D['V'],D['RIDGE'],D['HOT'],D['LIP'],D['RISE'],D['IRIFT']
EXT=[q for q in VOL if q['setting']=='extinct']; VOL=[q for q in VOL if q['setting']!='extinct']
CAPC='#1f9e8f'
BASE=np.clip(NM*0.80+255*0.20,0,255).astype(np.uint8)
ACOL={'high':'#c81e1e','moderate':'#f46d2b','low':'#fdc24a'}
OCEAN_EDGE='#0b3d91'
FW,FH=24,17
fig=plt.figure(figsize=(FW,FH),dpi=200)
# ---------- header ----------
fig.add_artist(Rectangle((0.0,0.962),1,0.038,transform=fig.transFigure,color='#f2f2f2',zorder=0))
fig.add_artist(plt.Line2D([0,1],[0.962,0.962],transform=fig.transFigure,color=INK,lw=1.2))
mk=fig.add_axes([0.012,0.964,0.034*FH/FW,0.034]); mk.set_xlim(-1.1,1.1); mk.set_ylim(-1.1,1.1); mk.axis('off')
hexv=np.array([[np.cos(a),np.sin(a)] for a in np.radians(np.arange(30,390,60))])
mk.add_patch(Polygon(hexv,closed=True,facecolor='#0b4f8a',edgecolor='none'))
for i,(yy,c) in enumerate([(0.35,'#ffffff'),(0.0,'#9cc3e6'),(-0.35,'#ffffff')]):
    xs=np.linspace(-0.85,0.85,40); mk.plot(xs,yy+0.12*np.sin(xs*3.2+i),color=c,lw=2.2,solid_capstyle='round')
fig.text(0.040,0.983,"IGS",fontsize=19,fontweight='bold',color='#0b4f8a',va='center')
fig.text(0.072,0.983,"Ionian Geological Survey",fontsize=13,color=INK,va='center')
fig.text(0.072,0.970,"Volcano Hazards Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–2",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')

# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(BASE,extent=(0,W,H,0),interpolation='lanczos')
ax.set_xlim(0,W); ax.set_ylim(H,0)
for lon in range(-180,181,30): ax.axvline((lon+180)/360*W,color='#4a5a68',lw=0.35,alpha=0.45,zorder=1)
for lat in range(-90,91,30): ax.axhline((90-lat)/180*H,color='#4a5a68',lw=0.35,alpha=0.45,zorder=1)
ax.set_xticks([(l+180)/360*W for l in range(-180,181,30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l<0 else ('E' if l>0 else '')}" for l in range(-180,181,30)],fontsize=8.5,color='#333')
ax.set_yticks([(90-l)/180*H for l in range(-90,91,30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l>0 else ('S' if l<0 else '')}" for l in range(-90,91,30)],fontsize=8.5,color='#333')
ax.tick_params(top=True,right=True,labeltop=True,labelright=True,length=3.5,width=0.6,color='#333',direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)

# volcanic-activity density (glow)
dens=np.zeros((H//4,W//4))
WGT={'high':1.0,'moderate':0.6,'low':0.3}
for v in VOL:
    dens[int(np.clip(v['y']/4,0,H//4-1)),int(v['x']/4)%(W//4)]+=WGT[v['activity']]*(1.4 if v['setting']=='hotspot' else 1)
for r_ in RIDGE:
    for (x,y),rt in zip(r_['xy'][::6],r_['rate'][::6]):
        dens[int(np.clip(y/4,0,H//4-1)),int(x/4)%(W//4)]+=0.05*min(rt,8)
dens=ndi.gaussian_filter(dens,9,mode=('nearest','wrap')); dens/=np.percentile(dens[dens>0],99.5)
dens=np.clip(dens,0,1)
glow=np.zeros(dens.shape+(4,)); glow[...,0]=0.86; glow[...,1]=0.25*(1-dens)+0.10; glow[...,2]=0.05
glow[...,3]=np.clip(dens*0.55,0,0.55)
ax.imshow(glow,extent=(0,W,H,0),interpolation='bilinear',zorder=2)

# tectonic context (subdued)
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
TC='#3c4650'
for s in out:
    if s['L']<40: continue
    p,t,n=s['p'],s['t'],s['n']
    for i,j,c in runs(s['cls']):
        seg=p[i:min(j+1,len(p))]
        if len(seg)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        if c=='D': continue          # drawn below as ridge volcanism
        ax.plot(seg[:,0],seg[:,1],color=TC,lw=1.1,alpha=0.75,zorder=3,ls='-' if c in 'CT' else (0,(3,2)))
        if c=='C':
            over=1 if cb>=ca else -1; sides=[over] if not (ca>0.42 and cb>0.42) else [1,-1]
            for q,m in enumerate(range(i+12,j,24)):
                if m>=len(p): break
                sg=sides[q%len(sides)]; c0=p[m]; tt=t[m]; nn=n[m]*sg; sz=16
                ax.add_patch(Polygon([c0-tt*sz/2,c0+tt*sz/2,c0+nn*sz*0.9],closed=True,color=TC,alpha=0.75,lw=0,zorder=3))
# spreading-ridge volcanism: width ~ spreading rate
for r_ in RIDGE:
    xy=np.array(r_['xy']); rt=np.array(r_['rate'])
    for k in range(0,len(xy)-1,4):
        seg=xy[k:k+5]
        if len(seg)<2: continue
        lw=1.0+0.55*np.clip(rt[k],0,10)
        ax.plot(seg[:,0],seg[:,1],color='#ff8a3d',lw=lw+2.2,alpha=0.35,solid_capstyle='round',zorder=4)
        ax.plot(seg[:,0],seg[:,1],color='#d7301f',lw=max(1.0,lw*0.45),solid_capstyle='round',zorder=4)
# large igneous province (oceanic plateau)
LIPC='#7a3b8f'
lp=np.array(LIP['poly'])
ax.add_patch(Polygon(lp,closed=True,facecolor=LIPC,alpha=0.16,edgecolor='none',zorder=4))
ax.add_patch(Polygon(lp,closed=True,facecolor='none',edgecolor=LIPC,hatch='////',lw=0,alpha=0.55,zorder=4))
ax.add_patch(Polygon(lp,closed=True,facecolor='none',edgecolor=LIPC,lw=1.4,ls=(0,(5,2.5)),zorder=5))
cxl,cyl=LIP['center']
ax.text(cxl+10,cyl-48,'LIP1',fontsize=9,fontweight='bold',color=LIPC,ha='center',path_effects=halo,zorder=9)
ax.text(cxl+10,cyl+46,'O C E A N I C   P L A T E A U',fontsize=6.4,fontweight='bold',color=LIPC,ha='center',path_effects=halo,zorder=9)
# Bermuda-type swell and extinct capped volcano
cxr,cyr=RISE['center']; clr=np.cos(np.radians(90-cyr/H*180))
ax.add_patch(Ellipse((cxr,cyr),2*RISE['a_km']/(10*clr),2*RISE['b_km']/10,facecolor=CAPC,alpha=0.08,edgecolor='none',zorder=4))
ax.add_patch(Ellipse((cxr,cyr),2*RISE['a_km']/(10*clr),2*RISE['b_km']/10,facecolor='none',edgecolor=CAPC,lw=1.3,ls=(0,(2,2.2)),zorder=5))
# intraplate rifts (Sonnenland): solid where active, dashed at the dying tips
for r_ in IRIFT:
    p=np.array(r_['pts']); i0,i1=r_['solid']
    ax.plot(p[i0:i1+1,0],p[i0:i1+1,1],color='#d7301f',lw=1.6,solid_capstyle='round',zorder=4)
    ax.plot(p[:i0+1,0],p[:i0+1,1],color='#d7301f',lw=1.3,ls=(0,(2,1.6)),zorder=4)
    ax.plot(p[i1:,0],p[i1:,1],color='#d7301f',lw=1.3,ls=(0,(2,1.6)),zorder=4)
# hotspot tracks
for h in HOT:
    tr=np.array(h['track'])
    if len(tr)<2 or h['code']=='HS8': continue
    ax.plot(tr[:,1],tr[:,2],color='#5b1a8a',lw=1.6,ls=(0,(1.5,1.6)),zorder=5,solid_capstyle='round')
    lastlab=(h['x'],h['y'])
    for age,x,y in tr:
        if age>0 and abs(age%10)<1e-6 and np.hypot(x-lastlab[0],y-lastlab[1])<40:
            ax.plot(x,y,'o',ms=2.6,mfc='#5b1a8a',mec='#5b1a8a',zorder=6); continue
        if age>0 and abs(age%10)<1e-6:
            lastlab=(x,y)
            ax.plot(x,y,'o',ms=4.2,mfc='white',mec='#5b1a8a',mew=1.1,zorder=6)
            ax.text(x,y-17,f"{int(age)}",fontsize=6.6,color='#5b1a8a',ha='center',va='center',fontweight='bold',path_effects=halo,zorder=6)
        elif age>0 and abs(age%5)<1e-6:
            ax.plot(x,y,'o',ms=2.6,mfc='#5b1a8a',mec='#5b1a8a',zorder=6)
# volcano symbols
def tri(x,y,sz,fc,ec,lw=0.9):
    ax.add_patch(Polygon([(x-sz*0.6,y+sz*0.45),(x+sz*0.6,y+sz*0.45),(x,y-sz*0.6)],closed=True,facecolor=fc,edgecolor=ec,lw=lw,zorder=7))
for v in VOL:
    fc=ACOL[v['activity']]; ec=INK if v['land'] else OCEAN_EDGE
    sz={'high':12,'moderate':11,'low':10}[v['activity']]
    if v['setting']=='arc': tri(v['x'],v['y'],sz,fc,ec,lw=0.55 if v['land'] else 0.9)
    elif v['setting']=='caldera':
        ax.add_patch(Circle((v['x'],v['y']),4.2,facecolor='none',edgecolor=ec,lw=2.0,zorder=7))
        ax.add_patch(Circle((v['x'],v['y']),4.2,facecolor='none',edgecolor=fc,lw=1.1,zorder=7))
    elif v['setting']=='leaky':
        ax.add_patch(RegularPolygon((v['x'],v['y']),4,radius=6,orientation=0,facecolor=fc,edgecolor=ec,lw=0.8,zorder=7))
    elif v['setting']=='plateau':
        ax.add_patch(Circle((v['x'],v['y']),4.5,facecolor=fc,edgecolor=ec,lw=0.55,zorder=7))
    elif v['setting']=='rift':
        ax.add_patch(RegularPolygon((v['x'],v['y']),4,radius=sz*0.55,orientation=0,facecolor=fc,edgecolor=ec,lw=0.55,zorder=7))
    elif v['setting']=='intraplate':
        ax.add_patch(RegularPolygon((v['x'],v['y']),6,radius=7.5,orientation=0,facecolor=fc,edgecolor=INK,lw=0.9,zorder=7))
        ax.add_patch(Circle((v['x'],v['y']),2.6,facecolor='none',edgecolor=INK,lw=0.8,zorder=8))
        ax.text(v['x']+12,v['y']+14,v.get('code',''),fontsize=8.5,fontweight='bold',color='#5b1a8a',path_effects=halo,zorder=9)
for h in HOT:
    ax.add_patch(Circle((h['x'],h['y']),9,facecolor=ACOL['high'],edgecolor=INK,lw=0.8,zorder=8))
    ax.add_patch(Circle((h['x'],h['y']),3.4,facecolor='#ffe08a',edgecolor='none',zorder=9))
    if h['code']=='HS9':
        ax.add_patch(Circle((h['x'],h['y']),13,facecolor='none',edgecolor=INK,lw=2.0,zorder=8))
        ax.add_patch(Circle((h['x'],h['y']),13,facecolor='none',edgecolor=ACOL['high'],lw=1.1,zorder=8))
    ax.text(h['x']+14,h['y']+16,h['code'],fontsize=8.5,fontweight='bold',color='#5b1a8a',path_effects=halo,zorder=9)
for q in EXT:
    x,y=q['x'],q['y']; sz=13
    ax.add_patch(Polygon([(x-sz*0.6,y+sz*0.45),(x+sz*0.6,y+sz*0.45),(x,y-sz*0.6)],closed=True,facecolor='white',edgecolor='#555',lw=0.8,zorder=7))
    ax.add_patch(Rectangle((x-sz*0.42,y-sz*0.32),sz*0.84,sz*0.26,facecolor=CAPC,edgecolor='none',zorder=8))
    ax.text(x+13,y+15,q['code'],fontsize=8.5,fontweight='bold',color=CAPC,path_effects=halo,zorder=9)
# plate names (small, grey) for orientation
LAB={2:[(265,925),(3850,960)],22:[(818,830)],13:[(1359,560)],12:[(1157,760)],18:[(1468,790)],87:[(1387,1600)],
     1:[(1800,190)],86:[(2000,1735)],14:[(1840,1130)],11:[(2470,900)],4:[(3220,640)],59:[(3250,1290)],48:[(1150,1330)]}
BIG={1,2,86,14,11,4,59,48}
def spaced(s): return ' '.join(s.upper())
for k,L in LAB.items():
    for (x,y) in L:
        bg=k in BIG; nm=spaced(NAMES[k])+("  P L A T E" if bg else "")
        if k==2 and x>3000: nm=spaced(NAMES[k])+"\nP L A T E"
        ax.text(x,y,nm,ha='center',va='center',fontsize=11 if bg else 7,fontweight='bold',color='#4a4a4a',alpha=0.85,
                linespacing=1.1,path_effects=halo,zorder=6)

# scale bar
axpos=ax.get_position(); km_per_fig=40030/axpos.width
sb=fig.add_axes([axpos.x0,axpos.y0-0.06,(6000*1.12)/km_per_fig,0.024]); sb.axis('off'); sb.set_xlim(0,6000*1.12); sb.set_ylim(0,1)
for i,x0 in enumerate(range(0,6000,1000)):
    sb.add_patch(Rectangle((x0,0.45),1000,0.18,facecolor=INK if i%2==0 else 'white',edgecolor=INK,lw=0.6))
    sb.text(x0,0.95,f"{x0:,}".replace(',',' '),fontsize=7,ha='center',va='center')
sb.text(6000,0.95,"6 000 km",fontsize=7,ha='left',va='center')
sb.text(0,0.05,"SCALE AT THE EQUATOR ≈ 1:"+f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',',' ')+"   (equirectangular projection)",fontsize=7,va='center')

# ---------- EXPLANATION (right column) ----------
EX=fig.add_axes([0.765,0.415,0.22,0.50]); EX.set_xlim(0,100); EX.set_ylim(0,100); EX.axis('off')
EX.text(0,99.5,"EXPLANATION",fontsize=13,fontweight='bold',va='top')
y=93
EX.text(0,y,"Volcanoes — colour shows level of activity",fontsize=9.5,fontstyle='italic',va='top'); y-=5
def ltri(x,y,s,fc,ec,lw=0.9): EX.add_patch(Polygon([(x-s*0.6,y-s*0.35),(x+s*0.6,y-s*0.35),(x,y+s*0.55)],closed=True,facecolor=fc,edgecolor=ec,lw=lw))
for lev,lab in (('high','High — frequent eruptions; convergence or spreading > 4.5 cm/yr'),
                ('moderate','Moderate — 2.0 to 4.5 cm/yr'),('low','Low — less than 2.0 cm/yr')):
    EX.add_patch(Rectangle((1,y-1.4),6,2.8,facecolor=ACOL[lev],edgecolor=INK,lw=0.5))
    EX.text(10,y,lab,fontsize=8.2,va='center'); y-=3.7
y-=1.5
EX.text(0,y,"Volcano type and tectonic setting",fontsize=9.5,fontstyle='italic',va='top'); y-=5
ltri(4,y,3.4,ACOL['high'],INK); EX.text(10,y+0.9,"Arc stratovolcano, subaerial",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Above subduction zones, on the overriding plate",fontsize=7.4,color='#444',va='center'); y-=5.05
ltri(4,y,3.4,ACOL['high'],OCEAN_EDGE,1.4); EX.text(10,y+0.9,"Arc volcano, island or submarine",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Blue outline: summit below or near sea level",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(Ellipse((4,y),3.4,3.4*0.621,facecolor='none',edgecolor=INK,lw=2.6)); EX.add_patch(Ellipse((4,y),3.4,3.4*0.621,facecolor='none',edgecolor=ACOL['high'],lw=1.5))
EX.text(10,y+0.9,"Arc caldera",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Large collapse crater of an arc volcano, often lake-filled",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(RegularPolygon((4,y),4,radius=1.6,facecolor=ACOL['high'],edgecolor=INK,lw=0.9))
EX.text(10,y+0.9,"Rift volcano (fissure, shield or composite)",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"On continental ridges and intraplate rifts",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(RegularPolygon((4,y),4,radius=1.5,facecolor=ACOL['moderate'],edgecolor=OCEAN_EDGE,lw=1.2))
EX.text(10,y+0.9,"Leaky-transform volcano",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Pull-apart basin at a releasing bend of a transform fault",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(RegularPolygon((4,y),6,radius=1.6,orientation=0,facecolor=ACOL['low'],edgecolor=INK,lw=0.9)); EX.add_patch(Ellipse((4,y),1.1,0.68,facecolor='none',edgecolor=INK,lw=0.7))
EX.text(10,y+0.9,"Intraplate volcano over a stagnant slab (IP1)",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Back-arc shield with caldera, ~1300 km behind the trench",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(Ellipse((4,y),2.0,1.242,facecolor=ACOL['low'],edgecolor=INK,lw=0.9))
EX.text(10,y+0.9,"Late-stage shield volcano on oceanic plateau",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Rejuvenated volcanism on emergent plateau islands",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(Rectangle((1,y-1.5),6,3,facecolor=LIPC,alpha=0.16,edgecolor='none'))
EX.add_patch(Rectangle((1,y-1.5),6,3,facecolor='none',edgecolor=LIPC,hatch='////',lw=0,alpha=0.55))
EX.add_patch(Rectangle((1,y-1.5),6,3,facecolor='none',edgecolor=LIPC,lw=1.2,ls=(0,(4,2))))
EX.text(10,y+0.9,"Large igneous province — oceanic plateau",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Flood basalts erupted by a plume head; mostly submerged",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(Polygon([(4-2.0,y-1.3),(4+2.0,y-1.3),(4,y+1.9)],closed=True,facecolor='white',edgecolor='#555',lw=1.1))
EX.add_patch(Rectangle((4-1.4,y+0.15),2.8,0.75,facecolor=CAPC,edgecolor='none'))
EX.text(10,y+0.9,"Extinct volcano with carbonate cap (Bermuda-type)",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Eroded, subsided mid-plate volcano capped by reef limestone",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(Ellipse((4,y),6,2.6,facecolor=CAPC,alpha=0.08,edgecolor='none')); EX.add_patch(Ellipse((4,y),6,2.6,facecolor='none',edgecolor=CAPC,lw=1.1,ls=(0,(2,2))))
EX.text(10,y+0.9,"Mid-plate seafloor swell",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Broad, gently uplifted area of the ocean floor",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.add_patch(Ellipse((4,y),3.6,2.236,facecolor=ACOL['high'],edgecolor=INK,lw=1.0)); EX.add_patch(Ellipse((4,y),1.4,0.869,facecolor='#ffe08a',edgecolor='none'))
EX.text(10,y+0.9,"Active hotspot (mantle plume) and code",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Intraplate volcanism; see table 1",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.plot([1,7],[y,y],color='#5b1a8a',lw=1.6,ls=(0,(1.5,1.6))); EX.plot(4,y,'o',ms=4,mfc='white',mec='#5b1a8a',mew=1.1)
EX.text(10,y+0.9,"Hotspot track — age of volcanism (Myr)",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Open circles every 10 Myr, dots every 5 Myr",fontsize=7.4,color='#444',va='center'); y-=5.05
EX.plot([1,7],[y,y],color='#ff8a3d',lw=6,alpha=0.35,solid_capstyle='round'); EX.plot([1,7],[y,y],color='#d7301f',lw=2.0)
EX.text(10,y+0.9,"Spreading-ridge volcanism (mostly submarine)",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Line width proportional to spreading rate",fontsize=7.4,color='#444',va='center'); y-=5.05
gx_=np.linspace(0,1,50); EX.imshow(np.dstack([np.full((1,50),0.86),0.25*(1-gx_[None])+0.10,np.full((1,50),0.05),gx_[None]*0.55]),
                                   extent=(1,7,y-1.2,y+1.2),aspect='auto')
EX.text(10,y+0.9,"Density of volcanic activity",fontsize=8.6,fontweight='bold',va='center')
EX.text(10,y-1.9,"Weighted by activity level; darker = more active",fontsize=7.4,color='#444',va='center'); y-=6
EX.text(0,y,"Tectonic setting (from IGS SIM 2026–1)",fontsize=9.5,fontstyle='italic',va='top'); y-=5
EX.plot([1,7],[y,y],color=TC,lw=1.1,alpha=0.75,clip_on=False)
for xx in (2.5,5.5): EX.add_patch(Polygon([(xx-0.7,y),(xx+0.7,y),(xx,y+1.6)],color=TC,alpha=0.75,lw=0,clip_on=False))
EX.text(10,y,"Subduction zone or collision (sawteeth on upper plate)",fontsize=8.2,va='center'); y-=3.7
EX.plot([1,7],[y,y],color=TC,lw=1.1,alpha=0.75,clip_on=False); EX.text(10,y,"Transform boundary",fontsize=8.2,va='center'); y-=3.7
EX.plot([1,5],[y,y],color='#d7301f',lw=1.6,clip_on=False); EX.plot([5,7.5],[y,y],color='#d7301f',lw=1.3,ls=(0,(2,1.6)),clip_on=False)
EX.text(10,y,"Intraplate rift (dashed where dying out)",fontsize=8.2,va='center'); y-=3.7
EX.plot([1,7],[y,y],color='#ff8a3d',lw=6,alpha=0.35,solid_capstyle='round',clip_on=False); EX.plot([1,7],[y,y],color='#d7301f',lw=2.0,clip_on=False)
EX.text(10,y,"Divergent boundary (spreading ridge or rift)",fontsize=8.2,va='center'); y-=3.7

# ---------- Table 1: hotspots ----------
TB=fig.add_axes([0.035,0.035,0.30,0.27]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. ACTIVE HOTSPOTS",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[90,90],color=INK,lw=1.0); TB.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
cols=[(0,'Code','left'),(10,'Name','left'),(47,'Plate','left'),(66,'Lat.','right'),(77,'Long.','right'),(89,'v (cm/yr)','right'),(100,'Track (Myr)','right')]
for x,tx,ha in cols: TB.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
for r,h in enumerate(sorted(HOT,key=lambda h:int(h['code'][2:]))):
    y=79-r*6.2
    TB.text(0,y,h['code'],fontsize=8.2,va='center',fontweight='bold',color='#5b1a8a'); TB.text(10,y,h['name'],fontsize=8.2,va='center')
    TB.text(47,y,h['plate'],fontsize=8.2,va='center')
    TB.text(66,y,f"{abs(h['lat']):.1f}°{'N' if h['lat']>=0 else 'S'}",fontsize=8.2,va='center',ha='right')
    TB.text(77,y,f"{abs(h['lon']):.1f}°{'E' if h['lon']>=0 else 'W'}",fontsize=8.2,va='center',ha='right')
    TB.text(89,y,f"{h['speed']:.1f}",fontsize=8.2,va='center',ha='right')
    TB.text(100,y,("plume head" if h['code']=='HS8' else f"0–{int(h['track'][-1][0])}"),fontsize=8.2,va='center',ha='right')
yb=79-len(HOT)*6.2+3.1; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2.5,("v, speed of the overlying plate at the hotspot. Tracks show the predicted position of\n"
                  "volcanoes formed over each plume, carried by plate rotation (table 1 of IGS SIM 2026–1).\n"
                  "HS4 and HS7 are ridge-centred plumes; HS6 feeds Mt Dhiive; HS9 feeds the Mt Hodgson caldera\n"
                  "(Llalta); HS8 is a young plume (about "
                  "10 Myr) beneath the Sonnenland rifts. The HS7 track ends at LIP1,\n"
                  f"the oceanic plateau built by the plume head about {LIP['age']:.0f} Myr ago."),fontsize=6.8,color='#444',va='top',linespacing=1.3)

# ---------- Table 2: census ----------
from collections import Counter
C=Counter((v['setting'],v['activity']) for v in VOL)
LND=Counter((v['setting'],v['land']) for v in VOL)
T2=fig.add_axes([0.36,0.035,0.24,0.27]); T2.set_xlim(0,100); T2.set_ylim(0,100); T2.axis('off')
T2.text(0,99,"TABLE 2. VOLCANO CENSUS BY SETTING",fontsize=10.5,fontweight='bold',va='top')
T2.plot([0,100],[90,90],color=INK,lw=1.0); T2.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Setting','left'),(50,'High','right'),(62,'Mod.','right'),(74,'Low','right'),(87,'Sub-\naerial','right'),(100,'Total','right')]:
    T2.text(x,87,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha,linespacing=0.95)
rows=[('arc','Subduction arcs'),('caldera','Arc calderas'),('rift','Continental rifts'),('hotspot','Hotspots'),('leaky','Leaky transform'),('plateau','Oceanic plateau (LIP1)'),('intraplate','Intraplate, stagnant slab (IP1)')]
tot=[0,0,0,0,0]
for r,(key,lab) in enumerate(rows):
    y=79-r*6.5; vals=[C[(key,'high')],C[(key,'moderate')],C[(key,'low')],LND[(key,True)]]; T=sum(vals[:3])
    for q,vv in enumerate(vals+[T]): tot[q]+=vv
    T2.text(0,y,lab,fontsize=8.4,va='center')
    for x,vv in zip((50,62,74,87,100),vals+[T]): T2.text(x,y,str(vv),fontsize=8.4,va='center',ha='right')
y=79-len(rows)*6.5; T2.plot([0,100],[y+3.2,y+3.2],color=INK,lw=0.5)
T2.text(0,y,"All mapped volcanoes",fontsize=8.4,va='center',fontweight='bold')
for x,vv in zip((50,62,74,87,100),tot): T2.text(x,y,str(vv),fontsize=8.4,va='center',ha='right',fontweight='bold')
T2.plot([0,100],[y-3.2,y-3.2],color=INK,lw=1.0)
ridge_km=sum(np.hypot(*np.diff(np.array(r_['xy']),axis=0).T).sum() for r_ in RIDGE)*10
rk=f"{ridge_km/1000:.0f} 000".replace(",", " ")
T2.text(0,y-6,("Spreading ridges (submarine volcanism, not counted above):\n"
               "about "+rk+" km of active ridge crest. Arc volcanoes are placed\n"
               "300–440 km from the trench on the overriding plate, about\n"
               "450 km apart (representative, not exhaustive). Not counted:\n"
               "BT1, an extinct Bermuda-type volcano."),fontsize=6.8,color='#444',va='top',linespacing=1.3)

# ---------- Notes ----------
NT=fig.add_axes([0.62,0.035,0.13,0.27]); NT.set_xlim(0,100); NT.set_ylim(0,100); NT.axis('off')
NT.text(0,99,"VOLCANIC SETTINGS",fontsize=10.5,fontweight='bold',va='top')
NT.text(0,90,("The longest arcs fringe the Europa\n"
              "plate, the northern Adlantic margin\n"
              "and the eastern Aurelian margin.\n\n"
              "The fastest convergence, 9–11 cm/yr,\n"
              "feeds the Alharun, Marenesia and\n"
              "Tiauhain arcs.\n\n"
              "Rift volcanism follows the young\n"
              "ridges of Paran, Tiauhain, Alharun\n"
              "and Herenthem, and the plume-fed\n"
              "intraplate rifts of Sonnenland (HS8).\n"
              "Mt Dhiive (HS6) is a continental\n"
              "hotspot volcano.\n\n"
              "BT1 is an extinct mid-plate volcano\n"
              "capped by reef limestone on a broad\n"
              "seafloor swell (Bermuda-type).\n\n"
              "East of Helka, a releasing bend on\n"
              "the Dolch-Adisi–Antargic transform\n"
              "opens a small volcanic pull-apart.\n\n"
              f"LIP1 formed about {LIP['age']:.0f} Myr ago above\n"
              "the HS7 plume head. Carried west at\n"
              "7.3 cm/yr, it will reach the Aurelian\n"
              "trench in about 13 Myr."),fontsize=7.4,color='#333',va='top',linespacing=1.32)

# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"VOLCANIC ACTIVITY MAP OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Volcanic Arcs, Rifts, Hotspots, Spreading Ridges,\nand Large Igneous Provinces",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Matsumoto-Rinaldi, Kenji Ferraro, Sara Hayashi,\nand Lorenzo Takeda Bianchi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Shaded-relief base from the IGS global coastline database, version 3\n"
       "(Kobayashi-Ferrante and Russo, 2019). Plate boundaries and Euler poles\n"
       "from IGS Scientific Investigations Map 2026–1. Arc-front positions after\n"
       "Siracusa and Abe (2006); hotspot tracks computed from plate rotations\n"
       "(Wada-Lombardi, 1963; Morimoto, 1971); plateau classification after Coppola\n"
       "and Eda (1994). Activity levels from the Volcanoes of Eurth catalogue\n"
       "(Ionian Volcanism Program, 2024).")
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Coppola, M.F., and Eda, O., 1994, Large igneous provinces—Crustal structure, dimensions,\n   and external consequences: Reviews of Ionian Geophysics, v. 32, p. 1–36.",
"Ionian Volcanism Program, 2024, Volcanoes of Eurth, version 5.2: Ionian Academy of\n   Sciences, Volcano Hazards Program database.",
"Kobayashi-Ferrante, A., and Russo, M., 2019, IGS global coastline and continental-shelf\n   database, version 3: Ionian Geological Survey Data Series 1147.",
"Morimoto, T., 1971, Convection plumes in the lower mantle: Annals of the Ionian Academy\n   of Sciences, v. 230, p. 42–43.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"Siracusa, E.M., and Abe, G.A., 2006, Global compilation of variations in slab depth beneath\n   arc volcanoes: Ionian Journal of Geophysical Research, v. 111, B05401.",
"Wada-Lombardi, J.T., 1963, A possible origin of the volcanic island chains: Ionian Journal\n   of Physics, v. 41, p. 863–870.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–2",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_volcanic_activity_map_eurth.png',dpi=200,facecolor='white')
print('done')
