import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Circle, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
D=json.load(open('volc.json')); HOT=D['HOT']
Q=np.load('gravity.npy'); MS=json.load(open('grav_stats.json'))
OM=np.ones(Q.shape,bool)
gh,gw=Q.shape; S=W//gw
_wl=np.cos(np.radians(90-(np.arange(gh)+0.5)/gh*180))[:,None]*np.ones((1,gw))
LANDICE=(landm|ice)
BOUNDS=[-300,-150,-100,-60,-30,-10,10,30,60,100,150,300]
COLS=['#053061','#2166ac','#4393c3','#92c5de','#d1e5f0','#f7f7f7','#fddbc7','#f4a582','#d6604d','#b2182b','#67001f']
HIST=[100*_wl[(Q>=a)&(Q<b)].sum()/_wl.sum() for a,b in zip(BOUNDS[:-1],BOUNDS[1:])]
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
fig.text(0.072,0.970,"Geophysics and Geodesy Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–11",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
ax.imshow(np.ma.masked_invalid(Q),extent=(0,W,H,0),cmap=CMAP,norm=NORM,interpolation='nearest',zorder=0)
# land stipple-free tint: slight lightening on land so continents read
landtint=np.zeros((H,W,4))
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.28)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# isolines
yy_,xx_=np.mgrid[0:gh,0:gw]
Qc=np.where(OM,Q,np.nan)
cs=ax.contour((xx_+0.5)*S,(yy_+0.5)*S,np.ma.masked_invalid(Qc),levels=[-100,100],colors='#2b2b2b',linewidths=0.3,alpha=0.55,zorder=3)
ax.clabel(cs,fmt='%+d',fontsize=5.0,inline=True,inline_spacing=2)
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
EX.text(0,93,"Free-air gravity anomaly, in milligals (mGal)",fontsize=9.5,fontstyle='italic',va='top')
labs=['Less than −150','−150 – −100','−100 – −60','−60 – −30','−30 – −10','−10 – +10','+10 – +30','+30 – +60','+60 – +100','+100 – +150','More than +150']
desc=['Deep-sea trenches','Trenches','Foredeeps, moats','Rifts, basins','','Isostatic balance','','Ridges, swells','Shelf edges, ranges','Forearcs, islands','Volcanic arcs']
y=87
for c,l,d_,hh in reversed(list(zip(COLS,labs,desc,HIST))):
    EX.add_patch(Rectangle((1,y-1.7),7,3.4,facecolor=c,edgecolor='#333',lw=0.4))
    EX.text(11,y+0.6,l,fontsize=8.6,fontweight='bold',va='center'); EX.text(34,y+0.6,f"{hh:.1f}% of surface",fontsize=7.4,color='#444',va='center')
    if d_: EX.text(62,y+0.6,d_,fontsize=7.4,color='#444',va='center')
    y-=3.75
y-=1.5
EX.text(0,y,"Other symbols",fontsize=9.5,fontstyle='italic',va='top'); y-=5
def item(draw,t1,t2=None):
    global y
    draw(y); EX.text(11,y+(0.9 if t2 else 0),t1,fontsize=8.6,fontweight='bold',va='center')
    if t2: EX.text(11,y-1.9,t2,fontsize=7.4,color='#444',va='center')
    y-=5.3
item(lambda y:EX.plot([1,8],[y,y],color='#2b2b2b',lw=0.5,alpha=0.7),"Anomaly contour","±100 mGal")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=1.3,ls=(0,(1.2,1.2))),"Spreading ridge or rift")
def _sub(y):
    EX.plot([1,8],[y,y],color=BC,lw=0.9)
    for xx in (2.8,6.2): EX.add_patch(Polygon([(xx-0.8,y),(xx+0.8,y),(xx,y+1.7)],color=BC,lw=0))
item(_sub,"Subduction zone or collision","Paired trench low and arc high")
item(lambda y:EX.plot([1,8],[y,y],color=BC,lw=0.9),"Transform boundary")
# ---------- Table 1: ridges ----------
TB=fig.add_axes([0.035,0.035,0.27,0.27]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. ANOMALY BY GEOLOGIC FEATURE",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[90,90],color=INK,lw=1.0); TB.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Feature','left'),(70,'Mean (mGal)','right'),(100,'Range, P10–P90 (mGal)','right')]:
    TB.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
for r,(nm,v) in enumerate(MS['feat'].items()):
    y=80-r*5.25
    TB.text(0,y,nm,fontsize=7.9,va='center'); TB.text(70,y,f"{v['mean']:+.0f}",fontsize=7.9,va='center',ha='right',fontweight='bold')
    TB.text(100,y,f"{int(round(v['p10'])):+d} – {int(round(v['p90'])):+d}".replace('+0 ','0 ').replace('-0 ','0 '),fontsize=7.9,va='center',ha='right')
yb=80-len(MS['feat'])*5.25+2.6; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,f"Area-weighted. Global mean {MS['mean']:+.1f} mGal; RMS {MS['rms']:.0f} mGal.",fontsize=6.6,color='#444',va='top')
# ---------- Table 2: crustal age by plate ----------
T2=fig.add_axes([0.325,0.035,0.26,0.27]); T2.set_xlim(0,100); T2.set_ylim(0,100); T2.axis('off')
T2.text(0,99,"TABLE 2. STRONGEST ANOMALIES",fontsize=10.5,fontweight='bold',va='top')
T2.plot([0,100],[90,90],color=INK,lw=1.0); T2.plot([0,100],[83.5,83.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Feature','left'),(66,'Location','right'),(100,'mGal','right')]:
    T2.text(x,87,tx,fontsize=7.8,fontweight='bold',va='center',ha=ha)
for r,q in enumerate(MS['ext']):
    yy=80-r*5.6
    T2.text(0,yy,q['typ'],fontsize=8.0,va='center')
    T2.text(66,yy,f"{abs(q['lat']):.0f}°{'N' if q['lat']>=0 else 'S'} {abs(q['lon']):.0f}°{'E' if q['lon']>=0 else 'W'}",fontsize=8.0,va='center',ha='right')
    T2.text(100,yy,f"{q['v']:+.0f}",fontsize=8.0,va='center',ha='right',fontweight='bold')
    ax.text(q['x'],q['y'],'+' if q['v']>0 else '−',fontsize=7,ha='center',va='center',color='white',fontweight='bold',zorder=6)
yb=80-len(MS['ext'])*5.6+2.8; T2.plot([0,100],[yb,yb],color=INK,lw=1.0)
T2.text(0,yb-2,"Extremes at least 1 500 km apart (marked + and − on the map).",fontsize=6.8,color='#444',va='top')
# ---------- Notes ----------
NT=fig.add_axes([0.605,0.035,0.145,0.27]); NT.set_xlim(0,100); NT.set_ylim(0,100); NT.axis('off')
NT.text(0,99,"READING THE ANOMALIES",fontsize=10.5,fontweight='bold',va='top')
NT.text(0,90,("Gravity is slightly stronger over\n"
              "excess mass and weaker over\n"
              "missing mass.\n\n"
              "Most of Eurth is close to isostatic\n"
              "balance (white). The strongest\n"
              "signals are paired bands along the\n"
              "subduction zones: a deep low over\n"
              "the trench, where light crust is\n"
              "dragged down, and a high over the\n"
              "volcanic arc. Hotspot islands sit in\n"
              "a ring-shaped moat; rifts and young\n"
              "basins show broad lows."),fontsize=7.4,color='#333',va='top',linespacing=1.32)

# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"GRAVITY ANOMALIES OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Free-Air Gravity Anomaly from Satellite\nAltimetry and Gravimetry",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Valentina Aoki-Marchetti, Hiroshi Bassi,\nand Ilaria Watanabe Greco",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Free-air anomaly at the surface of the reference ellipsoid, from the\n"
       "Ionian Gravity Field Mission and satellite altimetry over the oceans,\n"
       "following Sandwelli and others (2014) and Pavlis-Mori and others (2012).\n"
       "Wavelengths shorter than about 50 km are filtered out. 1 mGal = 10⁻⁵ m/s².")
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Pavlis-Mori, N.K., Holmes, S.A., Kenyon, S.C., and Factor, J.K., 2012, The development and\n   evaluation of the Eurth Gravitational Model 2008: Journal of Geophysical Research of Ionio, v. 117.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"Sandwelli, D.T., Müller-Ito, R.D., Smith, W.H.F., Garcia, E., and Francis, R., 2014, New global\n   marine gravity model from altimetry: Science of Ionio, v. 346, p. 65–67.",
"Watts-Rinaldi, A.B., 2001, Isostasy and flexure of the lithosphere: Ionio, Cambridge\n   University Press, 458 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–11",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_gravity_anomaly_map_eurth.png',dpi=200,facecolor='white')
print('done')
