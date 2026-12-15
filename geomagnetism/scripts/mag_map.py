import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Circle, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
D=json.load(open('volc.json')); HOT=D['HOT']
MAG=np.load('maganom.npy'); Q=np.load('oceanage.npy'); OM=np.load('oceanmask.npy'); RL=json.load(open('ridges.json')); GP=json.load(open('igpts.json'))
gh,gw=Q.shape; S=W//gw
LANDICE=(landm|ice)
BOUNDS=[-1000,-250,-150,-75,-25,25,75,150,250,1000]
COLS=['#08306b','#2171b5','#6baed6','#c6dbef','#f7f7f7','#fcbba1','#fb6a4a','#cb181d','#67000d']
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
fig.text(0.072,0.970,"Geomagnetism Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–6",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(MAG,extent=(0,W,H,0),cmap=CMAP,norm=NORM,interpolation='nearest',zorder=0)
# land stipple-free tint: slight lightening on land so continents read
landtint=np.zeros((H,W,4)); omf=ndi.zoom(OM.astype(np.uint8),S,order=0)[:H,:W].astype(bool)
landtint[LANDICE]=(1,1,1,0.35)
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.65)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# isolines
yy_,xx_=np.mgrid[0:gh,0:gw]
Qc=np.ma.masked_where(~OM,Q)
cs=ax.contour((xx_+0.5)*S,(yy_+0.5)*S,Qc,levels=[84,121,160],colors='#111111',linewidths=[0.7,0.7,0.6],linestyles=['--','--',':'],zorder=3)
ax.clabel(cs,fmt=lambda v:f"{int(v)} Myr",fontsize=5.5,inline=True,inline_spacing=2)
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
EX.text(0,93,"Total-field magnetic anomaly at sea level, in nanoteslas (nT)",fontsize=9.5,fontstyle='italic',va='top')
labs=['More than 250','150 – 250','75 – 150','25 – 75','−25 – 25','−75 – −25','−150 – −75','−250 – −150','Less than −250']
desc=['Normal polarity','','','','','','','','Reversed polarity']
y=87
for c,l,d_ in zip(COLS[::-1],labs,desc):
    EX.add_patch(Rectangle((1,y-1.6),7,3.2,facecolor=c,edgecolor='#333',lw=0.4))
    EX.text(11,y,l,fontsize=8.4,fontweight='bold',va='center')
    if d_: EX.text(38,y,d_,fontsize=7.4,color='#444',va='center')
    y-=3.8
# polarity time scale bar
gx0=72; gw_=7; top=86; bot=48
EX.text(gx0-2,top+3.5,"IGPTS",fontsize=8,fontweight='bold',va='center')
for a_,b_,p_ in GP['iv']:
    if a_>180: break
    y0=top-(a_/180)*(top-bot); y1=top-(min(b_,180)/180)*(top-bot)
    EX.add_patch(Rectangle((gx0,y1),gw_,y0-y1,facecolor='black' if p_>0 else 'white',edgecolor='none'))
EX.add_patch(Rectangle((gx0,bot),gw_,top-bot,facecolor='none',edgecolor='black',lw=0.6))
for tk in (0,20,40,60,84,121,160,180):
    yy=top-(tk/180)*(top-bot); EX.plot([gx0+gw_,gx0+gw_+1.2],[yy,yy],color='black',lw=0.5)
    EX.text(gx0+gw_+2,yy,str(tk),fontsize=6.3,va='center')
EX.text(gx0+gw_+9,top-(102/180)*(top-bot),"Normal\nsuperchron",fontsize=6,va='center',color='#444')
EX.text(gx0+gw_+9,top-(172/180)*(top-bot),"Quiet\nzone",fontsize=6,va='center',color='#444')
EX.text(gx0-2,bot-3,"Black: normal · white: reversed (Myr)",fontsize=6.2,color='#444',va='center')
y-=2
EX.text(0,y,"Other symbols",fontsize=9.5,fontstyle='italic',va='top'); y-=5
def item(draw,t1,t2=None):
    global y
    draw(y); EX.text(11,y+(0.9 if t2 else 0),t1,fontsize=8.6,fontweight='bold',va='center')
    if t2: EX.text(11,y-1.9,t2,fontsize=7.4,color='#444',va='center')
    y-=5.3
item(lambda y:EX.plot([1,8],[y,y],color='#111111',lw=0.7,ls='--'),"Superchron boundary isochron","84 and 121 Myr")
item(lambda y:EX.plot([1,8],[y,y],color='#111111',lw=0.6,ls=':'),"Edge of magnetic quiet zone","160 Myr")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=1.3,ls=(0,(1.2,1.2))),"Spreading ridge or rift")
def _sub(y):
    EX.plot([1,8],[y,y],color=BC,lw=0.9)
    for xx in (2.8,6.2): EX.add_patch(Polygon([(xx-0.8,y),(xx+0.8,y),(xx,y+1.7)],color=BC,lw=0))
item(_sub,"Subduction zone or collision")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=0.9),"Transform boundary")
# ---------- Table 1: polarity epochs ----------
TB=fig.add_axes([0.035,0.035,0.27,0.27]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. IONIAN GEOMAGNETIC POLARITY TIME SCALE",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[90,90],color=INK,lw=1.0); TB.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Interval','left'),(52,'Polarity','left'),(100,'Age (Myr)','right')]:
    TB.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
nrev=sum(1 for a_,b_,p_ in GP['iv'] if a_<84)
ROWS=[(f"{n} chron",p,f"{a:.2f} – {b:.2f}") for n,p,a,b in GP['epochs']]+[
      ("Ricci subchron","Normal","0.99 – 1.07"),("Okada subchron","Normal","1.78 – 1.95"),
      ("Cenozoic–Late Cretaceous mixed","Mixed",f"5.2 – 84 ({nrev} reversals)"),
      ("Ionian Normal Superchron","Normal","84 – 121"),("Early Cretaceous mixed","Mixed","121 – 160"),
      ("Magnetic quiet zone","Weak, mixed","older than 160")]
for r,(n,p,a) in enumerate(ROWS):
    y=80-r*6.6
    TB.text(0,y,n,fontsize=8.0,va='center'); TB.text(52,y,p,fontsize=8.0,va='center'); TB.text(100,y,a,fontsize=8.0,va='center',ha='right')
yb=80-len(ROWS)*6.6+3.3; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,"Chron names honour IGS and Ionian Academy geophysicists.",fontsize=6.8,color='#444',va='top')
# ---------- Table 2: stripe spacing ----------
T2=fig.add_axes([0.325,0.035,0.26,0.27]); T2.set_xlim(0,100); T2.set_ylim(0,100); T2.axis('off')
T2.text(0,99,"TABLE 2. MAGNETIC STRIPE SPACING BY RIDGE",fontsize=10.5,fontweight='bold',va='top')
T2.plot([0,100],[90,90],color=INK,lw=1.0); T2.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Ridge','left'),(56,'Half rate (cm/yr)','right'),(80,'km per Myr','right'),(100,'Pattern','right')]:
    T2.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
def pat(v): return 'Wide, clear' if v>4 else 'Clear' if v>2 else 'Narrow' if v>1 else 'Blurred'
rows=[z for z in RL if z['L']>300][:12]
for r,z in enumerate(rows):
    yy=80-r*5.6; hr=z['rate']/2
    T2.text(0,yy,z['name'],fontsize=7.9,va='center'); T2.text(56,yy,f"{hr:.1f}",fontsize=7.9,va='center',ha='right')
    T2.text(80,yy,f"{hr*10:.0f}",fontsize=7.9,va='center',ha='right',fontweight='bold'); T2.text(100,yy,pat(hr),fontsize=7.9,va='center',ha='right')
yb=80-len(rows)*5.6+2.8; T2.plot([0,100],[yb,yb],color=INK,lw=1.0)
T2.text(0,yb-2,"Slow ridges compress the stripes; faster ridges record each reversal clearly.",fontsize=6.8,color='#444',va='top')
# ---------- Notes ----------
NT=fig.add_axes([0.605,0.035,0.145,0.27]); NT.set_xlim(0,100); NT.set_ylim(0,100); NT.axis('off')
NT.text(0,99,"MAGNETIC LINEATIONS",fontsize=10.5,fontweight='bold',va='top')
NT.text(0,90,("As new crust cools at a ridge, its\n"
              "basalt records the direction of the\n"
              "geomagnetic field. Each reversal\n"
              "leaves a stripe, mirrored on both\n"
              "sides of the ridge.\n\n"
              "The red central anomaly marks the\n"
              "present normal (Kawamura) chron.\n\n"
              "Wide smooth bands between 84 and\n"
              "121 Myr record the Ionian Normal\n"
              "Superchron; crust older than\n"
              "160 Myr shows only weak anomalies.\n\n"
              "Continental crust has irregular\n"
              "anomalies from older rocks."),fontsize=7.4,color='#333',va='top',linespacing=1.32)

# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"MAGNETIC ANOMALY MAP OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Seafloor Magnetic Lineations and the Ionian\nGeomagnetic Polarity Time Scale",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Matsumoto-Rinaldi, Kenji Ferraro, Sara Hayashi,\nand Lorenzo Takeda Bianchi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Marine anomalies modelled from the crustal ages of IGS SIM 2026–5 and the\n"
       "Ionian Geomagnetic Polarity Time Scale (Candela and Kentaro, 1995), after\n"
       "Vinelli and Matsuda (1963) and Hirata-Heirz and others (1968). Continental\n"
       "anomalies from the IEMAG2 compilation (Mauri and others, 2009).")
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Candela, S.C., and Kentaro, D.V., 1995, Revised calibration of the geomagnetic polarity\n   timescale for the Late Cretaceous and Cenozoic: Ionian Journal of Geophysical Research, v. 100.",
"Hirata-Heirz, J.R., Dickson, G.O., Herron-Ueda, E.M., and others, 1968, Marine magnetic anomalies,\n   geomagnetic field reversals, and motions of the ocean floor: Ionian Journal of Geophysical Research.",
"Mauri, S., Barckhausen-Ono, U., and others, 2009, IEMAG2—A 2-arc minute resolution Eurth\n   magnetic anomaly grid: Geochemistry, Geophysics, Geosystems of Ionia, v. 10.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"Vinelli, F.J., and Matsuda, D.H., 1963, Magnetic anomalies over oceanic ridges: Nature\n   Ionica, v. 199, p. 947–949.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–6",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_magnetic_anomaly_map_eurth.png',dpi=200,facecolor='white')
print('done')
