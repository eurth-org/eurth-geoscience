import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Circle, Rectangle
D=json.load(open('volc.json'))
UD=json.load(open('provinces_def.json')); GU=np.load('provinces.npy'); GS=json.load(open('prov_stats.json')); PN=json.load(open('provinces_named.json'))
def hx(c): return np.array([int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)])/255.
PAL=np.vstack([[1,1,1]]+[hx(u[2]) for u in UD])
GRGB=np.dstack([PAL[GU],np.ones(GU.shape)])
LANDICE=(landm|ice)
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
fig.text(0.072,0.970,"Geologic Framework Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–9",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(GRGB,extent=(0,W,H,0),interpolation='nearest',zorder=0)
# unit contacts
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,GU.astype(float),levels=np.arange(1.5,len(UD)+0.5,1.0),colors='#3a3a3a',linewidths=0.35,alpha=0.75,zorder=2)
# coastline
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
ax.set_xlim(0,W); ax.set_ylim(H,0)
for lon in range(-180,181,30): ax.axvline((lon+180)/360*W,color='#4a5a68',lw=0.35,alpha=0.45,zorder=2)
for lat in range(-90,91,30): ax.axhline((90-lat)/180*H,color='#4a5a68',lw=0.35,alpha=0.45,zorder=2)
ax.set_xticks([(l+180)/360*W for l in range(-180,181,30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l<0 else ('E' if l>0 else '')}" for l in range(-180,181,30)],fontsize=8.5,color='#333')
ax.set_yticks([(90-l)/180*H for l in range(-90,91,30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l>0 else ('S' if l<0 else '')}" for l in range(-90,91,30)],fontsize=8.5,color='#333')
ax.tick_params(top=True,right=True,labeltop=True,labelright=True,length=3.5,width=0.6,color='#333',direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# plate boundaries (major faults)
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
BC='#111111'
for s in out:
    if s['L']<40: continue
    p,t,n=s['p'],s['t'],s['n']
    for i,j,c in runs(s['cls']):
        seg=p[i:min(j+1,len(p))]
        if len(seg)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        if c=='D': ax.plot(seg[:,0],seg[:,1],color=BC,lw=1.1,ls=(0,(1.2,1.2)),zorder=4); continue
        ax.plot(seg[:,0],seg[:,1],color=BC,lw=0.8,zorder=4)
        if c=='C':
            over=1 if cb>=ca else -1; sides=[over] if not (ca>0.42 and cb>0.42) else [1,-1]
            for q,m in enumerate(range(i+12,j,24)):
                if m>=len(p): break
                sg=sides[q%len(sides)]; c0=p[m]; tt=t[m]; nn=n[m]*sg; sz=13
                ax.add_patch(Polygon([c0-tt*sz/2,c0+tt*sz/2,c0+nn*sz*0.9],closed=True,color=BC,lw=0,zorder=4))
for r_ in D['IRIFT']:
    pp=np.array(r_['pts']); ax.plot(pp[:,0],pp[:,1],color=BC,lw=0.9,ls=(0,(1.2,1.2)),zorder=4)
# volcanoes
VX=np.array([[v['x'],v['y']] for v in D['V'] if v['land'] or v['setting']!='arc'])
ax.scatter(VX[:,0],VX[:,1],marker='^',s=9,facecolor='#c0392b',edgecolor='#1a1a1a',linewidths=0.35,zorder=5)
# province numbers
for q in PN:
    ax.text(q['x'],q['y'],str(q['n']),fontsize=6.2,fontweight='bold',ha='center',va='center',color='#111',zorder=6,
            bbox=dict(boxstyle='circle,pad=0.18',facecolor='white',edgecolor='#222',lw=0.5,alpha=0.92))
# scale bar
axpos=ax.get_position(); km_per_fig=40030/axpos.width
sb=fig.add_axes([axpos.x0,axpos.y0-0.06,(6000*1.12)/km_per_fig,0.024]); sb.axis('off'); sb.set_xlim(0,6000*1.12); sb.set_ylim(0,1)
for i,x0 in enumerate(range(0,6000,1000)):
    sb.add_patch(Rectangle((x0,0.45),1000,0.18,facecolor=INK if i%2==0 else 'white',edgecolor=INK,lw=0.6))
    sb.text(x0,0.95,f"{x0:,}".replace(',',' '),fontsize=7,ha='center',va='center')
sb.text(6000,0.95,"6 000 km",fontsize=7,ha='left',va='center')
sb.text(0,0.05,"SCALE AT THE EQUATOR ≈ 1:"+f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',',' ')+"   (equirectangular projection)",fontsize=7,va='center')
# ---------- EXPLANATION ----------
EX=fig.add_axes([0.758,0.325,0.232,0.621]); EX.set_xlim(0,100); EX.set_ylim(-14,100); EX.axis('off')
EX.text(0,100,"EXPLANATION",fontsize=13,fontweight='bold',va='top')
EX.text(0,95.6,"Geologic province types",fontsize=8.6,fontstyle='italic',va='top')
GROUPS=[('land','CONTINENTAL PROVINCES'),('ocean','OCEANIC PROVINCES')]
y=91.2
for g_,gt in GROUPS:
    EX.text(0,y,gt,fontsize=7.4,fontweight='bold',color='#333',va='center'); y-=3.3
    for u in UD:
        if u[3]!=g_: continue
        EX.add_patch(Rectangle((1,y-1.3),6.5,2.6,facecolor=u[2],edgecolor='#333',lw=0.4))
        EX.text(9.5,y,u[1],fontsize=7.4,va='center'); EX.text(100,y,f"{GS[u[0]]:.1f}%",fontsize=6.8,va='center',ha='right',color='#444')
        y-=3.25
    y-=1.2
EX.text(0,y,"Other symbols",fontsize=8.6,fontstyle='italic',va='center'); y-=3.2
def item(draw,t1):
    global y
    draw(y); EX.text(9.5,y,t1,fontsize=7.0,va='center'); y-=2.9
item(lambda y:EX.plot([1,7.5],[y,y],color='#3a3a3a',lw=0.6),"Province boundary")
item(lambda y:EX.text(4.25,y,"12",fontsize=6,fontweight="bold",ha="center",va="center",bbox=dict(boxstyle="circle,pad=0.18",facecolor="white",edgecolor="#222",lw=0.5)),"Named province (see tables 1 and 2)")
item(lambda y:EX.plot([1,7.5],[y,y],color=BC,lw=1.1,ls=(0,(1.2,1.2))),"Spreading ridge or rift (normal faulting)")
def _sub(y):
    EX.plot([1,7.5],[y,y],color=BC,lw=0.8)
    for xx in (2.6,5.8): EX.add_patch(Polygon([(xx-0.7,y),(xx+0.7,y),(xx,y+1.4)],color=BC,lw=0))
item(_sub,"Subduction zone or thrust belt (teeth on upper plate)")
item(lambda y:EX.plot([1,7.5],[y,y],color=BC,lw=0.8),"Transform fault")
item(lambda y:EX.scatter([4.25],[y],marker='^',s=22,facecolor='#c0392b',edgecolor='#1a1a1a',linewidths=0.4),"Active or recently active volcano")
# ---------- Table 1: map units by area ----------
PD={p[0]:p for p in UD}
def ptable(axx,title,rows):
    axx.set_xlim(0,100); axx.set_ylim(0,100); axx.axis('off')
    axx.text(0,99,title,fontsize=10.5,fontweight='bold',va='top')
    axx.plot([0,100],[90,90],color=INK,lw=1.0); axx.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
    for x,tx,ha in [(0,'No.','left'),(9,'Province','left'),(70,'Type','left'),(100,'Area (10⁶ km²)','right')]:
        axx.text(x,87.5,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
    for r,q in enumerate(rows):
        yy=81.5-r*3.95
        axx.text(0,yy,str(q['n']),fontsize=7.2,va='center',fontweight='bold')
        axx.add_patch(Rectangle((5,yy-1.3),3,2.6,facecolor=PD[q['code']][2],edgecolor='#333',lw=0.3))
        axx.text(9,yy,q['name'],fontsize=7.2,va='center')
        axx.text(70,yy,{'SH':'Shield','PL':'Platform','PO':'Paleozoic orogen','MO':'Mesozoic orogen','CO':'Cenozoic orogen','RF':'Rift','LP':'LIP','BA':'Basin'}[q['code']],fontsize=6.8,va='center',color='#333')
        axx.text(100,yy,f"{q['area']/1e6:.2f}",fontsize=7.2,va='center',ha='right')
    yb=81.5-len(rows)*3.95+2.0; axx.plot([0,100],[yb,yb],color=INK,lw=1.0)
    return yb
half=(len(PN)+1)//2
TB=fig.add_axes([0.035,0.035,0.25,0.27]); ptable(TB,"TABLE 1. NAMED PROVINCES (1–%d)"%half,PN[:half])
# ---------- Table 2: geologic time scale ----------
T2=fig.add_axes([0.305,0.035,0.25,0.27]); yb=ptable(T2,"TABLE 2. NAMED PROVINCES (%d–%d)"%(half+1,len(PN)),PN[half:])
T2.text(0,yb-1.5,"Provinces larger than 400 000 km², numbered north to south. Names from the plate they lie on.",fontsize=6.4,color='#444',va='top')
# ---------- Notes ----------
NT=fig.add_axes([0.575,0.035,0.17,0.27]); NT.set_xlim(0,100); NT.set_ylim(0,100); NT.axis('off')
NT.text(0,99,"PROVINCE TYPES",fontsize=10.5,fontweight='bold',va='top')
NT.text(0,90,("A geologic province is a large region\n"
              "with a shared geologic history.\n\n"
              "Shields expose ancient basement;\n"
              "platforms bury it under flat-lying\n"
              "sedimentary rocks. Orogens are\n"
              "mountain belts, grouped by the age\n"
              "of their last deformation; the\n"
              "Cenozoic cordilleras are still active.\n\n"
              "Rifts and basins collect young\n"
              "sediment; large igneous provinces\n"
              "are stacks of flood basalt. Ocean\n"
              "basins are classed by crustal age."),fontsize=7.3,color='#333',va='top',linespacing=1.3)
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"GEOLOGIC PROVINCES OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Shields, Platforms, Orogens, Rifts, and Ocean Basins",fontsize=12,color=INK,va='top'); y-=0.018
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Federica Ishikawa-Moretti, Paolo Kimura,\nand Yuki Bernardi Tanaka",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Province boundaries generalized from the Geologic Map of Eurth (IGS SIM\n"
       "2026–8) at a minimum width of about 300 km; ocean basins from crustal age\n"
       "(IGS SIM 2026–5). Surficial deposits are assigned to the province beneath.\n"
       "Province names follow the host lithospheric plate (IGS SIM 2026–1).\n"
       "Unit scheme after Chorlton-Ibe (2007) and the Commission for the Geological\n"
       "Map of Eurth (CGME, 2012).")
fig.text(X0,y,NOTES,fontsize=6.3,color='#333',va='top',linespacing=1.3); y-=0.0081*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Chorlton-Ibe, L.B., 2007, Generalized geology of the world—Bedrock domains and major\n   faults in GIS format: Ionian Geological Survey Open File 5529.",
"Commission for the Geological Map of Eurth (CGME), 2012, Geological map of Eurth at\n   1:35 000 000, 3rd edition: Ionia, CGME, 3 sheets.",
"Kobayashi-Ferrante, A., and Russo, M., 2019, IGS global coastline and continental-shelf\n   database, version 3: Ionian Geological Survey Data Series 1147.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–9",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_geologic_provinces_eurth.png',dpi=200,facecolor='white')
print('done')
