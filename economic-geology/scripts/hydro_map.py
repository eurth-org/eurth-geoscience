import numpy as np, json
from scipy import ndimage as ndi
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
Hj=json.load(open('hydro.json')); SYS=Hj['SYS']; INTR=Hj['INTR']; SPR=Hj['SPR']; ST=Hj['ST']
CLS=np.load('hydro_cls.npy'); BRACK=np.load('hydro_brack.npy'); SYSL=np.load('hydro_sys.npy')
LANDICE=(landm|ice)
HC={1:'#1d5fa8',2:'#5b9bd5',3:'#b3d1ee',4:'#2f8c3e',5:'#9fd39a',6:'#e8cfa9',7:'#b78d64'}
HN={1:'High productivity',2:'Moderate productivity',3:'Low productivity',4:'High productivity',5:'Moderate to low productivity',
    6:'Minor aquifers, local and limited resources',7:'Essentially without groundwater'}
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
fig.text(0.072,0.970,"Energy and Mineral Resources Program",fontsize=9.5,color='#555',va='center')
fig.text(0.985,0.983,"Scientific Investigations Map 2026–16",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
Q=np.zeros((H,W,4),np.float32); Q[...,3]=1
Q[...,:3]=np.array([0.86,0.92,0.96]); Q[LANDICE,:3]=np.array([0.97,0.96,0.93]); Q[ice,:3]=1.0
for k_,c in HC.items():
    m=CLS==k_; Q[m,:3]=np.array([int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)])/255.
ax.imshow(Q,extent=(0,W,H,0),interpolation='nearest',zorder=0)
landtint=np.zeros((H,W,4))
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.22)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# brackish groundwater and aquifer-system boundaries
# (hatching drawn as an image: vector hatches over such large areas run out of memory)
_yy,_xx=np.mgrid[0:H,0:W]
HATCH=np.zeros((H,W,4),np.float32)
m=BRACK&(((_xx-_yy)%6==0)|(~ndi.binary_erosion(BRACK)&BRACK)); HATCH[m,:3]=np.array([0.80,0.10,0.45]); HATCH[m,3]=0.85
del _yy,_xx
ax.imshow(HATCH,extent=(0,W,H,0),interpolation='nearest',zorder=3)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,(SYSL>0).astype(float),levels=[0.5],colors='#0b2f5c',linewidths=0.6,linestyles='dashed',zorder=3)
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
BC='#6b7783'
for s in out:
    if s['L']<40: continue
    p=s['p']
    for i,j,c in runs(s['cls']):
        seg=p[i:min(j+1,len(p))]
        if len(seg)<2: continue
        ax.plot(seg[:,0],seg[:,1],color=BC,lw=0.6,ls=(0,(1.5,1.2)) if c=='D' else '-',alpha=0.7,zorder=4)
# springs and seawater intrusion
for q in SPR:
    mk,ms,fc,ec={'karst':('o',3.4,'#0d47a1','#0d47a1'),'thermal':('o',2.4,'#e53935','#7f0000'),'mineral':('o',2.4,'#fb8c00','#7f3f00')}[q['type']]
    ax.plot(q['x'],q['y'],marker=mk,ms=ms,mfc=fc,mec=ec,mew=0.4,zorder=6)
for q in INTR:
    ax.plot(q['x'],q['y'],marker='^',ms=3.6,mfc='#d81b60',mec='#4a0020',mew=0.4,zorder=6.5)
# aquifer system labels and Table 1 numbers
SEL=SYS[:16]
for i,f in enumerate(SEL): f['n']=i+1
_boxes=[]
for f in SEL:
    t=f"{f['n']} {f['name'].replace(' Aquifer System','')}"; w,h=8.6*len(t)+4,12
    for dx,dy,ha,va in ((0,0,'center','center'),(0,-14,'center','bottom'),(0,14,'center','top'),(14,0,'left','center')):
        x0=f['cx']+dx-w/2 if ha=='center' else f['cx']+dx; y0=f['cy']+dy-h/2 if va=='center' else (f['cy']+dy-h if va=='bottom' else f['cy']+dy)
        if not any(x0<q[2] and q[0]<x0+w and y0<q[3] and q[1]<y0+h for q in _boxes): break
    _boxes.append((x0,y0,x0+w,y0+h))
    ax.text(f['cx']+dx,f['cy']+dy,t,fontsize=5.0,color='#0b2f5c',fontweight='bold',fontstyle='italic',path_effects=halo,zorder=8,va=va,ha=ha)
# scale bar
axpos=ax.get_position(); km_per_fig=40030/axpos.width
sb=fig.add_axes([axpos.x0,axpos.y0-0.06,(6000*1.12)/km_per_fig,0.024]); sb.axis('off'); sb.set_xlim(0,6000*1.12); sb.set_ylim(0,1)
for i,x0 in enumerate(range(0,6000,1000)):
    sb.add_patch(Rectangle((x0,0.45),1000,0.18,facecolor=INK if i%2==0 else 'white',edgecolor=INK,lw=0.6))
    sb.text(x0,0.95,f"{x0:,}".replace(',',' '),fontsize=7,ha='center',va='center')
sb.text(6000,0.95,"6 000 km",fontsize=7,ha='left',va='center')
sb.text(0,0.05,"SCALE AT THE EQUATOR ≈ 1:"+f"{40030e5/(axpos.width*FW*2.54):,.0f}".replace(',',' ')+"   (equirectangular projection)",fontsize=7,va='center')
# ---------- EXPLANATION ----------
EX=fig.add_axes([0.765,0.345,0.22,0.57]); EX.set_xlim(0,100); EX.set_ylim(-14,100); EX.axis('off')
EX.text(0,99.5,"EXPLANATION",fontsize=13,fontweight='bold',va='top')
EX.text(0,93.5,"Groundwater resources and aquifer type",fontsize=9.5,fontstyle='italic',va='top'); y=88.8
for grp,keys in [("Intergranular (porous) aquifers: sands, gravels, sandstones",[1,2,3]),("Fractured and karst aquifers: limestones, volcanic and fractured rocks",[4,5]),
                 ("Minor aquifers and rocks without groundwater",[6,7])]:
    EX.text(1,y,grp,fontsize=7.6,fontweight='bold',va='center',color='#333'); y-=3.5
    for k_ in keys:
        EX.add_patch(Rectangle((3,y-1.4),7,2.8,facecolor=HC[k_],edgecolor='#555',lw=0.4)); EX.text(13,y,HN[k_],fontsize=7.8,va='center')
        EX.text(100,y,f"{ST['cls'][str(k_)]/1e6:.1f} M km²",fontsize=6.8,color='#444',va='center',ha='right'); y-=3.3
    y-=1.0
EX.text(1,y,"Colours after the international legend of hydrogeological maps (IAH/UNESCO, 1995).",fontsize=7.0,color='#444',va='center'); y-=5.0
EX.text(0,y+1.2,"Other symbols",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
EX.add_patch(Rectangle((1,y-1.4),7,2.8,facecolor='white',edgecolor='#cc1a73',lw=0.4,hatch='////')); EX.text(11,y,"Brackish or saline groundwater",fontsize=8.0,fontweight='bold',va='center'); EX.text(62,y,"dry climates (Köppen B)",fontsize=6.8,color='#444',va='center'); y-=3.7
EX.plot([1,8],[y,y],color='#0b2f5c',lw=0.9,ls='--'); EX.text(11,y,"Boundary of a major aquifer system (Table 1)",fontsize=8.0,fontweight='bold',va='center'); y-=3.7
EX.plot(4.5,y,marker='^',ms=6,mfc='#d81b60',mec='#4a0020',mew=0.5); EX.text(11,y,"Seawater intrusion in coastal aquifers",fontsize=8.0,fontweight='bold',va='center'); y-=3.7
for t,lab,fc,ec,ms in [('karst','Major karst spring','#0d47a1','#0d47a1',5.5),('thermal','Thermal spring (SIM 2026–15)','#e53935','#7f0000',4.2),('mineral','Mineral spring','#fb8c00','#7f3f00',4.2)]:
    EX.plot(4.5,y,marker='o',ms=ms,mfc=fc,mec=ec,mew=0.5); EX.text(11,y,lab,fontsize=8.0,fontweight='bold',va='center'); y-=3.7
EX.plot([1,8],[y,y],color=BC,lw=0.8); EX.text(11,y,"Plate boundary (dotted where spreading)",fontsize=8.0,fontweight='bold',va='center'); y-=5.6
EX.text(0,y,"Groundwater recharge is shown in the IOAA Climate Atlas (Plate 2c). Stored\ngroundwater: upper 2 km, equal to the Earth's (about 22.6 million km³).",fontsize=7.2,color='#444',va='center',linespacing=1.25)
# ---------- Table 2: reserves by nation ----------
CK=fig.add_axes([0.035,0.018,0.355,0.292]); CK.set_xlim(0,100); CK.set_ylim(-6.2,100); CK.axis('off')
CK.text(0,99,"TABLE 2. GROUNDWATER BY NATION",fontsize=10.5,fontweight='bold',va='top')
CK.plot([0,100],[91,91],color=INK,lw=1.0); CK.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Nation','left'),(46,'Porous','right'),(58,'Karst, fract.','right'),(70,'Minor','right'),(86,'Stored water','right'),(100,'Intrusion','right')]:
    CK.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
CK.text(70,82.6,"% of land",fontsize=6.0,color='#555',ha='right',va='center'); CK.text(86,82.6,"thousand km³",fontsize=6.0,color='#555',ha='right',va='center'); CK.text(100,82.6,"sites",fontsize=6.0,color='#555',ha='right',va='center')
NA={k:v for k,v in ST['nations'].items() if k!='Unattributed'}
cand=sorted(NA.items(),key=lambda kv:-kv[1]['vol'])[:28]
shown=set(k for k,_ in cand); other=dict(area=0,vol=0,intr=0,porous=0,karst=0,minor=0)
for k,v in ST['nations'].items():
    if k not in shown:
        for q in ('porous','karst','minor'): other[q]+=v[q]*v['area']
        other['area']+=v['area']; other['vol']+=v['vol']; other['intr']+=v['intr']
for q in ('porous','karst','minor'): other[q]/=max(other['area'],1)
rows=cand+[('Other nations and unclaimed areas',other)]
RS=min(3.1,75.0/len(rows)); FS=6.6 if RS>=3.0 else 6.1
for r,(k,v) in enumerate(rows):
    yy=79.0-r*RS
    CK.text(0,yy,k,fontsize=FS,va='center',color=INK)
    for x,key in [(46,'porous'),(58,'karst'),(70,'minor')]: CK.text(x,yy,f"{v[key]:.0f}",fontsize=FS,va='center',ha='right',color='#333')
    CK.text(86,yy,f"{v['vol']/1e3:,.0f}",fontsize=FS,va='center',ha='right'); CK.text(100,yy,f"{v['intr']}" if v['intr'] else '—',fontsize=FS,va='center',ha='right')
yy=79.0-len(rows)*RS+RS*0.45; CK.plot([0,100],[yy,yy],color=INK,lw=0.5); yy-=2.2
CK.text(0,yy,"Eurth total",fontsize=7.4,va='center',fontweight='bold')
CK.text(86,yy,f"{ST['vol']/1e3:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold'); CK.text(100,yy,f"{ST['nintr']}",fontsize=7.4,va='center',ha='right',fontweight='bold')
CK.plot([0,100],[yy-2.2,yy-2.2],color=INK,lw=1.0)
CK.text(0,yy-3.6,"Stored water: groundwater in the upper 2 km (porosity times saturated thickness), mostly old and slow to renew; the part renewed\n"
        "by recharge within a human lifetime is far smaller (IOAA Climate Atlas, Plate 2c). Intrusion: coastal aquifers of dry and\n"
        "Mediterranean climates where seawater is drawn inland by pumping.",fontsize=5.8,color='#444',va='top',linespacing=1.3)
# ---------- Table 1: major aquifer systems ----------
TB=fig.add_axes([0.405,0.035,0.345,0.275]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. MAJOR AQUIFER SYSTEMS",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[91,91],color=INK,lw=1.0); TB.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'No.','left'),(4.5,'Aquifer system','left'),(31,'Nations','left'),(74,'Area','right'),(87,'Stored water','right'),(100,'Brackish','right')]:
    TB.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
TB.text(74,82.6,"thousand km²",fontsize=6.0,color='#555',ha='right',va='center'); TB.text(87,82.6,"thousand km³",fontsize=6.0,color='#555',ha='right',va='center'); TB.text(100,82.6,"% of area",fontsize=6.0,color='#555',ha='right',va='center')
for r,f in enumerate(SEL):
    yy=78.5-r*4.3
    TB.text(0.5,yy,str(f['n']),fontsize=7.0,va='center',fontweight='bold',color='#0b4f8a')
    TB.text(4.5,yy,f['name'].replace(' Aquifer System',''),fontsize=7.0,va='center',fontweight='bold')
    nt=', '.join(f['nations'])+(' and unclaimed land' if f['unclaimed']>0.15 and f['nations'] else ('Unclaimed' if not f['nations'] else ''))
    TB.text(31,yy,nt,fontsize=6.7,va='center',color=INK if f['nations'] else '#777',fontstyle='normal' if f['nations'] else 'italic')
    TB.text(74,yy,f"{f['area']/1e3:,.0f}",fontsize=7.0,va='center',ha='right'); TB.text(87,yy,f"{f['vol']/1e3:,.0f}",fontsize=7.0,va='center',ha='right')
    TB.text(100,yy,f"{100*f['brack']:.0f}" if f['brack']>0.005 else '—',fontsize=7.0,va='center',ha='right',color='#444')
yb=78.5-len(SEL)*4.3+2.2; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,f"{ST['nsys']} major aquifer systems (porous aquifers of high or moderate productivity over 120 000 km²) are outlined;\n"
        "nations holding at least 15% of the area are listed.",fontsize=6.2,color='#444',va='top',linespacing=1.3)
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"HYDROGEOLOGICAL MAP\nOF EURTH",fontsize=18,fontweight='bold',color=INK,va='top',linespacing=1.05); y-=0.042
fig.text(X0,y,"Aquifers, Major Aquifer Systems\nand Groundwater Quality",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Sofia Nakamura-Bellini, Elena Varga-Ishikawa,\nand Paolo Kimura Rossi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.006
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km. Aquifers from\n"
       "the geologic map, provinces and sediment thickness of this series (IGS SIM 2026–8, –9 and\n"
       "–12); groundwater quality from the Köppen climate map; legend after IAH-UNESCO (1995).\n"
       "Hot aquifers: SIM 2026–15. Recharge: IOAA Climate Atlas, Plate 2c.")
fig.text(X0,y,NOTES,fontsize=6.1,color='#333',va='top',linespacing=1.3); y-=0.0080*(NOTES.count('\n')+1)+0.004
fig.text(X0,y,"REFERENCES CITED",fontsize=6.6,fontweight='bold',color='#333',va='top'); y-=0.0082
REFS=[
"Gleeson-Ito, T., and others, 2016, The global volume and distribution of modern\n   groundwater: Nature Geoscience, v. 9, p. 161–167.",
"IAH-UNESCO, 1995, International legend for hydrogeological maps, revised edition:\n   Ionian Association of Hydrogeologists, Technical Documents in Hydrology, 52 p.",
"WHYMAP-Ionio, 2008, Groundwater resources of the world, 1:25 000 000: Ionian Federal\n   Institute for Geosciences and Natural Resources and UNESCO-Ionio.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.7,color='#333',va='top',linespacing=1.2); y-=0.0142
y-=0.001
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.005
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–16",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_hydrogeology_map_eurth.png',dpi=200,facecolor='white')
print('done')
