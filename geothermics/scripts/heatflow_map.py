import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Circle, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
D=json.load(open('volc.json')); HOT=D['HOT']
Q=np.load('heatflow.npy'); STATS=json.load(open('heatflow_stats.json'))
gh,gw=Q.shape; S=W//gw
LANDICE=(landm|ice)
BOUNDS=[0,40,50,60,70,80,100,120,150,200,400]
COLS=['#313695','#4575b4','#74add1','#abd9e9','#e0f3f8','#fee090','#fdae61','#f46d43','#d73027','#a50026']
CMAP=ListedColormap(COLS); NORM=BoundaryNorm(BOUNDS,CMAP.N)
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
fig.text(0.072,0.970,"Geothermal Resources Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–3",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(Q,extent=(0,W,H,0),cmap=CMAP,norm=NORM,interpolation='bilinear',zorder=0)
# land stipple-free tint: slight lightening on land so continents read
landtint=np.zeros((H,W,4)); landtint[LANDICE]=(1,1,1,0.18)
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.6)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# isolines
yy_,xx_=np.mgrid[0:gh,0:gw]
cs=ax.contour((xx_+0.5)*S,(yy_+0.5)*S,Q,levels=[60,80,120,200],colors='#2b2b2b',linewidths=[0.3,0.3,0.4,0.5],alpha=0.55,zorder=3)
ax.clabel(cs,fmt='%d',fontsize=5.5,inline=True,inline_spacing=2)
ax.set_xlim(0,W); ax.set_ylim(H,0)
for lon in range(-180,181,30): ax.axvline((lon+180)/360*W,color='#4a5a68',lw=0.35,alpha=0.45,zorder=2)
for lat in range(-90,91,30): ax.axhline((90-lat)/180*H,color='#4a5a68',lw=0.35,alpha=0.45,zorder=2)
ax.set_xticks([(l+180)/360*W for l in range(-180,181,30)])
ax.set_xticklabels([f"{abs(l)}°{'W' if l<0 else ('E' if l>0 else '')}" for l in range(-180,181,30)],fontsize=8.5,color='#333')
ax.set_yticks([(90-l)/180*H for l in range(-90,91,30)])
ax.set_yticklabels([f"{abs(l)}°{'N' if l>0 else ('S' if l<0 else '')}" for l in range(-90,91,30)],fontsize=8.5,color='#333')
ax.tick_params(top=True,right=True,labeltop=True,labelright=True,length=3.5,width=0.6,color='#333',direction='out')
for s_ in ax.spines.values(): s_.set_linewidth(1.0)
# plate boundaries (thin, for context)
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
        if c=='D': ax.plot(seg[:,0],seg[:,1],color=BC,lw=1.3,ls=(0,(1.2,1.2)),zorder=4); continue
        ax.plot(seg[:,0],seg[:,1],color=BC,lw=0.9,zorder=4)
        if c=='C':
            over=1 if cb>=ca else -1; sides=[over] if not (ca>0.42 and cb>0.42) else [1,-1]
            for q,m in enumerate(range(i+12,j,24)):
                if m>=len(p): break
                sg=sides[q%len(sides)]; c0=p[m]; tt=t[m]; nn=n[m]*sg; sz=14
                ax.add_patch(Polygon([c0-tt*sz/2,c0+tt*sz/2,c0+nn*sz*0.9],closed=True,color=BC,lw=0,zorder=4))
for r_ in D['IRIFT']:
    pp=np.array(r_['pts']); ax.plot(pp[:,0],pp[:,1],color=BC,lw=1.0,ls=(0,(1.2,1.2)),zorder=4)
# hotspots
for h in HOT:
    ax.add_patch(Circle((h['x'],h['y']),9,facecolor='white',edgecolor=BC,lw=1.0,zorder=6))
    ax.add_patch(Circle((h['x'],h['y']),3.2,facecolor=BC,edgecolor='none',zorder=7))
    ax.text(h['x']+13,h['y']+15,h['code'],fontsize=7.5,fontweight='bold',color=BC,path_effects=halo,zorder=7)
# geothermal areas
GEO=[('G1','Visagris arc (Argic)',1549.7,572.3),('G2','Sonnenland rifts (HS8)',None,None),
     ('G3','Hei Sea rift, Aurora coast',951.0,679.0),('G4','Kíziauke arc islet',1421.5,1427.5),
     ('G5','Mt Hodgson caldera, Llalta (HS9)',None,None),('G6','Ymutz Mizlan rift',1009.0,873.0),
     ('G7','Lake Sinora caldera, Tavok',None,None),('G8','South Argic island arc',2217.6,351.8),
     ('G9','Mt Dhiive (HS6)',None,None),('G10','Mid-Adlantic ridge island (HS4)',None,None)]
hot={h['code']:h for h in HOT}
tvp=json.load(open('tv/pts.json'))
fill={'G2':(hot['HS8']['x'],hot['HS8']['y']),'G5':(hot['HS9']['x'],hot['HS9']['y']),'G7':tuple(tvp['Sinora Caldera']),
      'G9':(hot['HS6']['x'],hot['HS6']['y']),'G10':(hot['HS4']['x'],hot['HS4']['y'])}
GEO=[(c,n,*(fill.get(c,(x,y)))) for c,n,x,y in GEO]
def qat(x,y):
    i=int(np.clip(y/S,0,gh-1)); j=int(x/S)%gw
    return float(Q[max(0,i-2):i+3,[ (j+k)%gw for k in range(-2,3)]].max())
GEOV=[(c,n,x,y,qat(x,y)) for c,n,x,y in GEO]
for c,n,x,y,v in GEOV:
    ax.add_patch(Rectangle((x-7,y-7),14,14,facecolor='#ffe14d',edgecolor=BC,lw=0.9,zorder=8))
    ax.text(x-12,y-14,c,fontsize=7,fontweight='bold',color='#5a2d00',ha='right',path_effects=halo,zorder=9)
# plate names
LAB={2:[(265,925),(3850,960)],22:[(818,830)],13:[(1359,560)],12:[(1157,760)],18:[(1468,790)],87:[(1387,1600)],
     1:[(1800,190)],86:[(2000,1735)],14:[(1840,1130)],11:[(2470,900)],4:[(3220,640)],59:[(3250,1290)],48:[(1150,1330)]}
BIG={1,2,86,14,11,4,59,48}
def spaced(s): return ' '.join(s.upper())
for k,L in LAB.items():
    for (x,y) in L:
        bg=k in BIG; nm=spaced(NAMES[k])+("  P L A T E" if bg else "")
        if k==2 and x>3000: nm=spaced(NAMES[k])+"\nP L A T E"
        ax.text(x,y,nm,ha='center',va='center',fontsize=11 if bg else 7,fontweight='bold',color='#222',alpha=0.9,
                linespacing=1.1,path_effects=halo,zorder=6)
# scale bar
axpos=ax.get_position(); km_per_fig=40030/axpos.width
sb=fig.add_axes([axpos.x0,axpos.y0-0.06,(6000*1.12)/km_per_fig,0.024]); sb.axis('off'); sb.set_xlim(0,6000*1.12); sb.set_ylim(0,1)
for i,x0 in enumerate(range(0,6000,1000)):
    sb.add_patch(Rectangle((x0,0.45),1000,0.18,facecolor=INK if i%2==0 else 'white',edgecolor=INK,lw=0.6))
    sb.text(x0,0.95,f"{x0:,}".replace(',',' '),fontsize=7,ha='center',va='center')
sb.text(6000,0.95,"6 000 km",fontsize=7,ha='left',va='center')
sb.text(0,0.05,"SCALE AT THE EQUATOR ≈ 1:"+f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',',' ')+"   (equirectangular projection)",fontsize=7,va='center')
# ---------- EXPLANATION ----------
EX=fig.add_axes([0.765,0.415,0.22,0.50]); EX.set_xlim(0,100); EX.set_ylim(0,100); EX.axis('off')
EX.text(0,99.5,"EXPLANATION",fontsize=13,fontweight='bold',va='top')
EX.text(0,93,"Surface heat flow, in milliwatts per square metre (mW/m²)",fontsize=9.5,fontstyle='italic',va='top')
labs=['Less than 40','40 – 50','50 – 60','60 – 70','70 – 80','80 – 100','100 – 120','120 – 150','150 – 200','More than 200']
desc=['Cold forearcs, oldest ocean floor','Old ocean floor, stable cratons','Continental interiors','Average continental crust',
      'Young orogens, back-arc margins','Volcanic arcs, ocean floor 25–40 Myr','Active arcs and rifts, young ocean floor',
      'Rifts, hotspots, ocean floor < 15 Myr','Rift axes, plume centres','Spreading-ridge crests']
y=87
for c,l,d_ in reversed(list(zip(COLS,labs,desc))):
    EX.add_patch(Rectangle((1,y-1.7),7,3.4,facecolor=c,edgecolor='#333',lw=0.4))
    EX.text(11,y+0.6,l,fontsize=8.6,fontweight='bold',va='center'); EX.text(42,y+0.6,d_,fontsize=7.4,color='#444',va='center')
    y-=4.1
y-=1.5
EX.text(0,y,"Other symbols",fontsize=9.5,fontstyle='italic',va='top'); y-=5
def item(draw,t1,t2=None):
    global y
    draw(y); EX.text(11,y+(0.9 if t2 else 0),t1,fontsize=8.6,fontweight='bold',va='center')
    if t2: EX.text(11,y-1.9,t2,fontsize=7.4,color='#444',va='center')
    y-=5.3
item(lambda y:EX.plot([1,8],[y,y],color='#2b2b2b',lw=0.5,alpha=0.7),"Heat-flow isoline","60, 80, 120 and 200 mW/m²")
item(lambda y:(EX.add_patch(Rectangle((2.8,y-1.1),3.4,2.2,facecolor='#ffe14d',edgecolor=BC,lw=0.8))),"High-potential geothermal area","Code refers to table 2")
item(lambda y:(EX.add_patch(Circle((4.5,y),1.4,facecolor='white',edgecolor=BC,lw=0.9,transform=EX.transData)) if False else
               (EX.plot(4.5,y,'o',ms=7,mfc='white',mec=BC,mew=0.9),EX.plot(4.5,y,'o',ms=2.4,mfc=BC,mec=BC))),"Hotspot (mantle plume)","From IGS SIM 2026–2")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=1.3,ls=(0,(1.2,1.2))),"Spreading ridge or rift")
def _sub(y):
    EX.plot([1,8],[y,y],color=BC,lw=0.9)
    for xx in (2.8,6.2): EX.add_patch(Polygon([(xx-0.8,y),(xx+0.8,y),(xx,y+1.7)],color=BC,lw=0))
item(_sub,"Subduction zone or collision")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=0.9),"Transform boundary")
item(lambda y:EX.plot([1,8],[y,y],color='#1f2a33',lw=0.5),"Coastline")
# ---------- Table 1: heat flow by plate ----------
TB=fig.add_axes([0.035,0.035,0.26,0.27]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. MEAN HEAT FLOW BY PLATE",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[90,90],color=INK,lw=1.0); TB.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Plate','left'),(48,'Oceanic area (%)','right'),(74,'Mean (mW/m²)','right'),(100,'Max (mW/m²)','right')]:
    TB.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
rows=sorted(STATS.items(),key=lambda kv:-kv[1]['mean'])
for r,(nm,v) in enumerate(rows):
    y=80-r*5.3
    TB.text(0,y,nm,fontsize=8.2,va='center')
    TB.text(48,y,f"{100*v['ocean_frac']:.0f}",fontsize=8.2,va='center',ha='right')
    TB.text(74,y,f"{v['mean']:.0f}",fontsize=8.2,va='center',ha='right',fontweight='bold')
    TB.text(100,y,f"{min(v['max'],350):.0f}",fontsize=8.2,va='center',ha='right')
yb=80-len(rows)*5.3+2.6; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,"Area-weighted means. Global mean 82 mW/m² (oceans 90, continents 67).",fontsize=6.8,color='#444',va='top')
# ---------- Table 2: geothermal areas ----------
T2=fig.add_axes([0.315,0.035,0.27,0.27]); T2.set_xlim(0,100); T2.set_ylim(0,100); T2.axis('off')
T2.text(0,99,"TABLE 2. HIGH-POTENTIAL GEOTHERMAL AREAS",fontsize=10.5,fontweight='bold',va='top')
T2.plot([0,100],[90,90],color=INK,lw=1.0); T2.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Code','left'),(11,'Area','left'),(70,'Setting','left'),(100,'mW/m²','right')]:
    T2.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
SET={'G1':'Arc','G2':'Plume rift','G3':'Rift','G4':'Arc','G5':'Hotspot','G6':'Rift','G7':'Arc caldera','G8':'Arc','G9':'Hotspot','G10':'Ridge plume'}
for r,(c,n,x,y,v) in enumerate(GEOV):
    yy=80-r*6.2
    T2.text(0,yy,c,fontsize=8.2,va='center',fontweight='bold',color='#5a2d00'); T2.text(11,yy,n,fontsize=8.2,va='center')
    T2.text(70,yy,SET[c],fontsize=8.2,va='center'); T2.text(100,yy,f"{v:.0f}",fontsize=8.2,va='center',ha='right',fontweight='bold')
yb=80-len(GEOV)*6.2+3.1; T2.plot([0,100],[yb,yb],color=INK,lw=1.0)
T2.text(0,yb-2,("Values are regional (about 50 km resolution); local values near\nvolcanic centres and hot springs can be several times higher."),
        fontsize=6.8,color='#444',va='top',linespacing=1.3)
# ---------- Notes ----------
NT=fig.add_axes([0.605,0.035,0.145,0.27]); NT.set_xlim(0,100); NT.set_ylim(0,100); NT.axis('off')
NT.text(0,99,"HEAT-FLOW PROVINCES",fontsize=10.5,fontweight='bold',va='top')
NT.text(0,90,("Heat flow is highest along the\n"
              "spreading ridges, where young\n"
              "lithosphere cools rapidly, and falls\n"
              "with the square root of crustal age.\n"
              "The fast Mid-Adlantic and Marenesia\n"
              "ridges produce the broadest hot belts.\n\n"
              "On continents, volcanic arcs and\n"
              "rifts are warm (80–150 mW/m²), while\n"
              "forearcs and stable interiors such\n"
              "as central Aurelian and northern\n"
              "Europa are cold (45–55 mW/m²).\n\n"
              "Plumes add regional anomalies of\n"
              "30–45 mW/m²; the broad Sonnenland\n"
              "plume head (HS8) makes Sonnenland\n"
              "the hottest continental block\n"
              "away from a plate boundary."),fontsize=7.4,color='#333',va='top',linespacing=1.32)
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"HEAT FLOW MAP OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Surface Heat Flow and High-Potential\nGeothermal Areas",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Matsumoto-Rinaldi, Kenji Ferraro, Sara Hayashi,\nand Lorenzo Takeda Bianchi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Oceanic heat flow from crustal age with the IGDH1 cooling model (Stellini and\n"
       "Seki, 1992); crustal ages from ridge distance and spreading rates of IGS SIM\n"
       "2026–1. Continental values follow the tectonic-setting averages of Polli and\n"
       "others (1993) and Lucchese (2019); plume anomalies after Davini (2013).\n"
       "Coastlines from Kobayashi-Ferrante and Russo (2019); hotspots and volcanic\n"
       "centres from IGS Scientific Investigations Map 2026–2.")
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Davini, J.H., 2013, Global map of solid Eurth surface heat flow: Geochemistry, Geophysics,\n   Geosystems of Ionia, v. 14, p. 4608–4622.",
"Kobayashi-Ferrante, A., and Russo, M., 2019, IGS global coastline and continental-shelf\n   database, version 3: Ionian Geological Survey Data Series 1147.",
"Lucchese, F., 2019, Analysis and mapping of an updated terrestrial heat flow data set:\n   Geochemistry, Geophysics, Geosystems of Ionia, v. 20, p. 4001–4024.",
"Polli, H.N., Hurata, S.J., and Gennari, J.R., 1993, Heat flow from the Eurth's interior—\n   Analysis of the global data set: Reviews of Ionian Geophysics, v. 31, p. 267–280.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"Stellini, C.A., and Seki, S., 1992, A model for the global variation in oceanic depth and\n   heat flow with lithospheric age: Nature Ionica, v. 359, p. 123–129.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–3",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_heat_flow_map_eurth.png',dpi=200,facecolor='white')
print('done'); print([(c,round(v)) for c,n,x,y,v in GEOV])
