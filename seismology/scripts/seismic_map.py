import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Circle, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
D=json.load(open('volc.json')); HOT=D['HOT']
Q=np.load('hazard.npy'); EVQ=np.load('quakes.npy'); ZL=json.load(open('seis_zones.json'))
gh,gw=Q.shape; S=W//gw
LANDICE=(landm|ice)
BOUNDS=[0,0.2,0.4,0.8,1.6,2.4,3.2,4.0,4.8,10]
COLS=['#ffffff','#d9f0d3','#a6db8f','#f6f07e','#fbcd4b','#f79a3a','#ec5a2a','#c81e1e','#7a1010']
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
fig.text(0.072,0.970,"Earthquake Hazards Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–4",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(Q,extent=(0,W,H,0),cmap=CMAP,norm=NORM,interpolation='bilinear',zorder=0)
# land stipple-free tint: slight lightening on land so continents read
landtint=np.zeros((H,W,4)); landtint[~LANDICE]=(0.86,0.92,0.97,0.55)
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.6)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# isolines
yy_,xx_=np.mgrid[0:gh,0:gw]
cs=ax.contour((xx_+0.5)*S,(yy_+0.5)*S,Q,levels=[0.8,2.4,4.0],colors='#2b2b2b',linewidths=[0.3,0.35,0.45],alpha=0.5,zorder=3)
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
# epicentres
order_=np.argsort(EVQ[:,3])
DC=lambda z:'#d7191c' if z<70 else ('#1a9641' if z<300 else '#2c7bb6')
for x,y,z,m in EVQ[order_]:
    ax.add_patch(Circle((x,y),1.2+(m-5.5)**1.6*2.2,facecolor=DC(z),edgecolor='black',lw=0.25,alpha=0.85,zorder=5))
# historical event
KX,KY=633.2,1112.0
ax.plot(KX,KY,marker='*',ms=15,mfc='#ffe14d',mec='black',mew=1.0,zorder=10)
ax.text(KX-18,KY+30,'2025 Kagerou Mw 8.1',fontsize=7.4,fontweight='bold',color='black',ha='right',path_effects=halo,zorder=10)
# cities / reference sites
CIT=[('Visagris','Baltica',-40.3,38.4),('Havenburg','Baltica',-42.6,39.8),('Pachetan','Kíziauke',-58.8,-38.4),
     ('Ferrescan','Ymutz Mizlan',-88.7,13.4),('Tavares','Aurora',-94.4,28.9),('Prokupcevo','Poja',-40.2,47.1),
     ('St. Christopher','Llalta',30.93,43.7),('Torhaavan','Tavok',None,None),('Strumberg area','Sonnenland',-2.56,38.14),
     ('Verraine highlands','Verraine',None,None)]
ext={'Torhaavan':(1046.1,1440.4),'Verraine highlands':(773.1,764.4)}
CIT2=[]
for n_,c_,lo,la in CIT:
    x,y=ext[n_] if n_ in ext else ((lo+180)/360*W,(90-la)/180*H)
    i=int(np.clip(y/S,0,gh-1)); j=int(x/S)%gw; CIT2.append((n_,c_,x,y,float(Q[i,j])))
for k,(n_,c_,x,y,v) in enumerate(CIT2,1):
    ax.add_patch(Rectangle((x-6,y-6),12,12,facecolor='white',edgecolor=BC,lw=0.9,zorder=8))
    ax.text(x+10,y-10,str(k),fontsize=7,fontweight='bold',color=BC,path_effects=halo,zorder=9)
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
EX.text(0,93,"Peak ground acceleration (PGA), 10% probability\nof exceedance in 50 years, in m/s²",fontsize=9.5,fontstyle='italic',va='top',linespacing=1.2)
labs=['0 – 0.2','0.2 – 0.4','0.4 – 0.8','0.8 – 1.6','1.6 – 2.4','2.4 – 3.2','3.2 – 4.0','4.0 – 4.8','More than 4.8']
desc=['Very low hazard','Low hazard','Low hazard','Moderate hazard','Moderate hazard','High hazard','High hazard','Very high hazard','Very high hazard']
y=84
for c,l,d_ in reversed(list(zip(COLS,labs,desc))):
    EX.add_patch(Rectangle((1,y-1.6),7,3.2,facecolor=c,edgecolor='#333',lw=0.4))
    EX.text(11,y,l,fontsize=8.4,fontweight='bold',va='center'); EX.text(38,y,d_,fontsize=7.4,color='#444',va='center')
    y-=3.8
y-=1.5
EX.text(0,y,"Earthquake epicentres (synthetic catalogue, M ≥ 5.5)",fontsize=9.5,fontstyle='italic',va='top'); y-=5
for z_,lab in ((30,'Shallow, 0–70 km'),(150,'Intermediate, 70–300 km'),(450,'Deep, 300–670 km')):
    EX.plot(4.5,y,'o',ms=6,mfc=DC(z_),mec='black',mew=0.4); EX.text(11,y,lab,fontsize=8.4,va='center'); y-=3.6
xx=3
for m_ in (6,7,8,9):
    r_=(1.2+(m_-5.5)**1.6*2.2)*0.55
    EX.plot(xx,y,'o',ms=r_*2.2,mfc='none',mec='black',mew=0.6); EX.text(xx,y-3.6,f"M{m_}",fontsize=7,ha='center'); xx+=9
EX.text(42,y,"Symbol size by magnitude",fontsize=8.0,va='center',color='#444'); y-=8
EX.text(0,y,"Other symbols",fontsize=9.5,fontstyle='italic',va='top'); y-=5
def item(draw,t1):
    global y
    draw(y); EX.text(11,y,t1,fontsize=8.4,va='center'); y-=3.7
item(lambda y:EX.plot(4.5,y,marker='*',ms=10,mfc='#ffe14d',mec='black',mew=0.8),"Historical earthquake (2025 Kagerou)")
item(lambda y:EX.add_patch(Rectangle((2.8,y-1.1),3.4,2.2,facecolor='white',edgecolor=BC,lw=0.8)),"Reference city (table 2)")
item(lambda y:EX.plot([1,8],[y,y],color='#2b2b2b',lw=0.5,alpha=0.7),"PGA isoline (0.8, 2.4, 4.0 m/s²)")
def _sub(y):
    EX.plot([1,8],[y,y],color=BC,lw=0.9)
    for xx in (2.8,6.2): EX.add_patch(Polygon([(xx-0.8,y),(xx+0.8,y),(xx,y+1.7)],color=BC,lw=0))
item(_sub,"Subduction zone or collision")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=0.9),"Transform boundary")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=1.3,ls=(0,(1.2,1.2))),"Spreading ridge or rift")
# ---------- Table 1: source zones ----------
TB=fig.add_axes([0.035,0.035,0.30,0.27]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. MAJOR SEISMIC SOURCE ZONES",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[90,90],color=INK,lw=1.0); TB.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Upper / lower plate','left'),(36,'Type','left'),(70,'v (cm/yr)','right'),(85,'Length (km)','right'),(100,'Max Mw','right')]:
    TB.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
ZT=[z for z in ZL if z['type']!='Subduction megathrust'][:2]
ZS=[z for z in ZL if z['type']=='Subduction megathrust'][:10]
rows=sorted(ZS+ZT,key=lambda z:-z['M'])[:12]
TT={'Subduction megathrust':'Megathrust','Transform fault':'Transform','Continental collision':'Collision'}
for r,z in enumerate(rows):
    y=80-r*5.6
    TB.text(0,y,z['name'],fontsize=7.9,va='center'); TB.text(36,y,TT[z['type']],fontsize=7.9,va='center')
    TB.text(70,y,f"{z['v']:.1f}",fontsize=7.9,va='center',ha='right'); TB.text(85,y,f"{z['L']:,.0f}".replace(',',' '),fontsize=7.9,va='center',ha='right')
    TB.text(100,y,f"{z['M']:.1f}",fontsize=7.9,va='center',ha='right',fontweight='bold')
yb=80-len(rows)*5.6+2.8; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,"Max Mw from rupture length and convergence rate; Benioff zones reach 300–670 km depth.",fontsize=6.8,color='#444',va='top')
# ---------- Table 2: cities ----------
T2=fig.add_axes([0.355,0.035,0.24,0.27]); T2.set_xlim(0,100); T2.set_ylim(0,100); T2.axis('off')
T2.text(0,99,"TABLE 2. SEISMIC HAZARD AT REFERENCE CITIES",fontsize=10.5,fontweight='bold',va='top')
T2.plot([0,100],[90,90],color=INK,lw=1.0); T2.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'No.','left'),(8,'City','left'),(44,'Country','left'),(78,'PGA (m/s²)','right'),(100,'Hazard','right')]:
    T2.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
def hz(v): return 'Very high' if v>4.0 else 'High' if v>2.4 else 'Moderate' if v>0.8 else 'Low' if v>0.2 else 'Very low'
for r,(n_,c_,x,y,v) in enumerate(CIT2,1):
    yy=80-(r-1)*6.2
    T2.text(0,yy,str(r),fontsize=8.2,va='center',fontweight='bold'); T2.text(8,yy,n_,fontsize=8.2,va='center'); T2.text(44,yy,c_,fontsize=8.2,va='center')
    T2.text(78,yy,f"{v:.1f}",fontsize=8.2,va='center',ha='right',fontweight='bold'); T2.text(100,yy,hz(v),fontsize=8.2,va='center',ha='right')
yb=80-len(CIT2)*6.2+3.1; T2.plot([0,100],[yb,yb],color=INK,lw=1.0)
T2.text(0,yb-2,"Values on firm rock; soft soils and basins can double shaking.",fontsize=6.8,color='#444',va='top')
# ---------- Notes ----------
NT=fig.add_axes([0.605,0.035,0.145,0.27]); NT.set_xlim(0,100); NT.set_ylim(0,100); NT.axis('off')
NT.text(0,99,"SEISMIC PROVINCES",fontsize=10.5,fontweight='bold',va='top')
NT.text(0,90,("The highest hazard follows the great\n"
              "subduction zones: the Adlantic slab\n"
              "beneath Europa and Marenesia, the\n"
              "Dolch-Adisi slab beneath Alharun,\n"
              "Aurelian and Argic, and the Thalassa\n"
              "slab beneath Tiauhain and Aurelian.\n"
              "These megathrusts can generate\n"
              "Mw 9+ earthquakes and tsunamis.\n\n"
              "Long transform faults host shallow\n"
              "Mw 7–8 earthquakes close to the\n"
              "surface, as on Argic's margins.\n\n"
              "Ridges and rifts produce frequent\n"
              "but moderate shallow earthquakes;\n"
              "plate interiors are quiet."),fontsize=7.4,color='#333',va='top',linespacing=1.32)

NT.text(0,29,"2025 KAGEROU EURTHQUAKE\n27 July 2025, 11:38:57 UTC · Mw 8.1\nDepth 18 km · 10.1°S 123.0°W, about\n270 km WSW of Kagerou (Mikochi).\nOuter-rise rupture in the Thalassa\nplate, seaward of the Aurelian trench.\nMaximum intensity VII at Kagerou.",fontsize=6.6,color='#222',va='top',linespacing=1.3)
NT.plot([0,95],[32,32],color=INK,lw=0.5)
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"SEISMICITY AND SEISMIC HAZARD MAP OF EURTH",fontsize=15.5,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Earthquake Epicentres, Seismic Source Zones,\nand Peak Ground Acceleration",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Matsumoto-Rinaldi, Kenji Ferraro, Sara Hayashi,\nand Lorenzo Takeda Bianchi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Epicentres from a synthetic catalogue (M ≥ 5.5) built on the plate model of\n"
       "IGS SIM 2026–1 with Gutenberg–Richter recurrence (b = 1). Slab geometry\n"
       "after Siracusa and Abe (2006). Hazard follows the IGSHAP method (Giardini\n"
       "and Sato, 1999); maximum magnitudes after Wada and Copper (1994).\n"
       "Coastlines from Kobayashi-Ferrante and Russo (2019).")
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Giardini, D., and Sato, K., 1999, The Ionian Seismic Hazard Assessment Program (IGSHAP)—\n   Summary: Annali di Geofisica Ionica, v. 42, p. 957–974.",
"Gutenberg-Ricci, B., and Richter-Mori, C.F., 1944, Frequency of earthquakes in Ionia:\n   Bulletin of the Seismological Society of Ionia, v. 34, p. 185–188.",
"Kobayashi-Ferrante, A., and Russo, M., 2019, IGS global coastline and continental-shelf\n   database, version 3: Ionian Geological Survey Data Series 1147.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"Siracusa, E.M., and Abe, G.A., 2006, Global compilation of variations in slab depth beneath\n   arc volcanoes: Ionian Journal of Geophysical Research, v. 111, B05401.",
"Wada, D.L., and Copper, K.J., 1994, New empirical relationships among magnitude, rupture\n   length, and surface displacement: Bulletin of the Seismological Society of Ionia, v. 84.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–4",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_seismic_hazard_map_eurth.png',dpi=200,facecolor='white')
print('done'); print([(n_,round(v,2)) for n_,c_,x,y,v in CIT2])
