import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Circle, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
D=json.load(open('volc.json')); HOT=D['HOT']
Q=np.load('oceanage.npy'); OM=np.load('oceanmask.npy'); STATS=json.load(open('age_stats.json')); HIST=json.load(open('age_hist.json')); RL=json.load(open('ridges.json'))
Q=np.where(OM,Q,np.nan)
gh,gw=Q.shape; S=W//gw
LANDICE=(landm|ice)
BOUNDS=[0,10,20,40,60,80,100,120,140,160,400]
COLS=['#d7191c','#f46d43','#fdae61','#fee08b','#d9ef8b','#91cf60','#4dac26','#41b6c4','#2c7fb8','#5e3c99']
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
fig.text(0.072,0.970,"Marine Geology Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–5",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(np.ma.masked_invalid(Q),extent=(0,W,H,0),cmap=CMAP,norm=NORM,interpolation='nearest',zorder=0)
# land stipple-free tint: slight lightening on land so continents read
landtint=np.zeros((H,W,4)); omf=ndi.zoom(OM.astype(np.uint8),S,order=0)[:H,:W].astype(bool)
landtint[~omf]=(0.85,0.83,0.78,1); landtint[LANDICE]=(0.94,0.92,0.86,1)
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),1.0)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# isolines
yy_,xx_=np.mgrid[0:gh,0:gw]
Qc=np.where(OM,Q,np.nan)
cs=ax.contour((xx_+0.5)*S,(yy_+0.5)*S,np.ma.masked_invalid(Qc),levels=[20,40,60,80,100,120,140,160],colors='#2b2b2b',linewidths=0.3,alpha=0.55,zorder=3)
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
EX.text(0,93,"Age of the oceanic crust, in millions of years (Myr)",fontsize=9.5,fontstyle='italic',va='top')
labs=['0 – 10','10 – 20','20 – 40','40 – 60','60 – 80','80 – 100','100 – 120','120 – 140','140 – 160','More than 160']
desc=['Ridge crests','Young flanks','','','','','','','','Oldest ocean floor']
y=87
for c,l,d_,hh in reversed(list(zip(COLS,labs,desc,HIST))):
    EX.add_patch(Rectangle((1,y-1.7),7,3.4,facecolor=c,edgecolor='#333',lw=0.4))
    EX.text(11,y+0.6,l,fontsize=8.6,fontweight='bold',va='center'); EX.text(34,y+0.6,f"{hh:.0f}% of ocean floor",fontsize=7.4,color='#444',va='center')
    if d_: EX.text(62,y+0.6,d_,fontsize=7.4,color='#444',va='center')
    y-=4.1
y-=1.5
EX.text(0,y,"Other symbols",fontsize=9.5,fontstyle='italic',va='top'); y-=5
def item(draw,t1,t2=None):
    global y
    draw(y); EX.text(11,y+(0.9 if t2 else 0),t1,fontsize=8.6,fontweight='bold',va='center')
    if t2: EX.text(11,y-1.9,t2,fontsize=7.4,color='#444',va='center')
    y-=5.3
item(lambda y:EX.plot([1,8],[y,y],color='#2b2b2b',lw=0.5,alpha=0.7),"Isochron","Every 20 Myr")
item(lambda y:EX.add_patch(Rectangle((1,y-1.5),7,3,facecolor='#d9d4c7',edgecolor='#333',lw=0.4)),"Continental crust, submerged","Continental shelves and margins")
item(lambda y:EX.add_patch(Rectangle((1,y-1.5),7,3,facecolor='#f0ebdc',edgecolor='#333',lw=0.4)),"Land")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=1.3,ls=(0,(1.2,1.2))),"Spreading ridge or rift")
def _sub(y):
    EX.plot([1,8],[y,y],color=BC,lw=0.9)
    for xx in (2.8,6.2): EX.add_patch(Polygon([(xx-0.8,y),(xx+0.8,y),(xx,y+1.7)],color=BC,lw=0))
item(_sub,"Subduction zone or collision","Old ocean floor is consumed here")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=0.9),"Transform boundary")
# ---------- Table 1: ridges ----------
TB=fig.add_axes([0.035,0.035,0.27,0.27]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. SPREADING RIDGES AND RIFTS",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[90,90],color=INK,lw=1.0); TB.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Plates','left'),(52,'Length (km)','right'),(74,'Rate (cm/yr)','right'),(100,'Class','right')]:
    TB.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
def rc(v): return 'Ultrafast' if v>15 else 'Fast' if v>8 else 'Intermediate' if v>5 else 'Slow' if v>2 else 'Ultraslow'
rows=[z for z in RL if z['L']>300][:12]
for r,z in enumerate(rows):
    y=80-r*5.6
    TB.text(0,y,z['name'],fontsize=7.9,va='center'); TB.text(52,y,f"{z['L']:,.0f}".replace(',',' '),fontsize=7.9,va='center',ha='right')
    TB.text(74,y,f"{z['rate']:.1f}",fontsize=7.9,va='center',ha='right',fontweight='bold'); TB.text(100,y,rc(z['rate']),fontsize=7.9,va='center',ha='right')
yb=80-len(rows)*5.6+2.8; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,"Full spreading rate (both plates). Ridges crossing continents are rifts.",fontsize=6.8,color='#444',va='top')
# ---------- Table 2: crustal age by plate ----------
T2=fig.add_axes([0.325,0.035,0.26,0.27]); T2.set_xlim(0,100); T2.set_ylim(0,100); T2.axis('off')
T2.text(0,99,"TABLE 2. OCEANIC CRUST BY PLATE",fontsize=10.5,fontweight='bold',va='top')
T2.plot([0,100],[90,90],color=INK,lw=1.0); T2.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Plate','left'),(48,'Share of oceans (%)','right'),(74,'Mean age (Myr)','right'),(100,'Oldest (Myr)','right')]:
    T2.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
rows2=sorted(STATS.items(),key=lambda kv:-kv[1]['share'])
for r,(nm,v) in enumerate(rows2):
    yy=80-r*5.3
    T2.text(0,yy,nm,fontsize=8.2,va='center'); T2.text(48,yy,f"{v['share']:.1f}",fontsize=8.2,va='center',ha='right')
    T2.text(74,yy,f"{v['mean']:.0f}",fontsize=8.2,va='center',ha='right',fontweight='bold'); T2.text(100,yy,f"{min(v['oldest'],200):.0f}",fontsize=8.2,va='center',ha='right')
yb=80-len(rows2)*5.3+2.6; T2.plot([0,100],[yb,yb],color=INK,lw=1.0)
_ma=sum(v['mean']*v['area'] for v in STATS.values())/sum(v['area'] for v in STATS.values())
T2.text(0,yb-2,f"Area-weighted. Mean age of all ocean floor: {_ma:.0f} Myr.",fontsize=6.8,color='#444',va='top')
# ---------- Notes ----------
NT=fig.add_axes([0.605,0.035,0.145,0.27]); NT.set_xlim(0,100); NT.set_ylim(0,100); NT.axis('off')
NT.text(0,99,"OCEAN-FLOOR PROVINCES",fontsize=10.5,fontweight='bold',va='top')
NT.text(0,90,("New ocean floor forms at the ridges\n"
              "and ages symmetrically outward,\n"
              "until it sinks back into the mantle\n"
              "at subduction zones.\n\n"
              "The fast Adlantic–Dolch-Adisi ridge\n"
              "(13 cm/yr) makes the central ocean\n"
              "young; most of it is under 40 Myr.\n\n"
              "The oldest ocean floor, over\n"
              "160 Myr, lies far from any ridge in\n"
              "the western Thalassa basin and off\n"
              "the Aurelian and Tiauhain margins,\n"
              "where it is now being subducted."),fontsize=7.4,color='#333',va='top',linespacing=1.32)

# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"AGE OF THE OCEAN FLOOR OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Oceanic Crustal Age, Isochrons,\nand Spreading Ridges",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Matsumoto-Rinaldi, Kenji Ferraro, Sara Hayashi,\nand Lorenzo Takeda Bianchi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Crustal ages computed from distance to the generating ridge and the\n"
       "spreading rates of IGS SIM 2026–1, following the methods of Mulleri and\n"
       "others (2008) and Setoni and others (2020); age interpretation of magnetic\n"
       "lineations after Vinelli and Matsuda (1963). Continental crust boundary\n"
       "from Kobayashi-Ferrante and Russo (2019).")
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Kobayashi-Ferrante, A., and Russo, M., 2019, IGS global coastline and continental-shelf\n   database, version 3: Ionian Geological Survey Data Series 1147.",
"Mulleri, R.D., Sdrolia, M., Gaina-Ito, C., and Roest, W.R., 2008, Age, spreading rates, and\n   spreading asymmetry of the Eurth's ocean crust: Geochemistry, Geophysics, Geosystems of Ionio, v. 9.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"Setoni, M., Mulleri, R.D., and Kudo, S., 2020, A global data set of present-day oceanic\n   crustal age and seafloor spreading parameters: Geochemistry, Geophysics, Geosystems of Ionio.",
"Vinelli, F.J., and Matsuda, D.H., 1963, Magnetic anomalies over oceanic ridges: Nature\n   Ionica, v. 199, p. 947–949.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–5",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_ocean_floor_age_map_eurth.png',dpi=200,facecolor='white')
print('done')
