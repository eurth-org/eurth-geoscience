import numpy as np, json
from scipy import ndimage as ndi
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
G=json.load(open('geothermal.json')); FIELDS=G['FIELDS']; MANI=G['MANI']; ST=G['ST']
T3=np.load('t3km.npy'); EGS=np.load('geo_egs.npy'); HSA=np.load('geo_hsa.npy'); GEOP=np.load('geo_geop.npy')
LANDICE=(landm|ice)
TCL=[(0,60,'#fbf3e4','Below 60 °C'),(60,90,'#fbd9a0','60–90 °C: low enthalpy'),(90,150,'#f39a4c','90–150 °C: medium enthalpy'),(150,999,'#c8321f','Above 150 °C: high enthalpy')]
FCOL={'H':'#b3001b','M':'#f57c00'}
def fsz(f): return 7.5 if f['pot']>=2500 else (5.0 if f['pot']>=800 else 3.2)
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
fig.text(0.985,0.983,"Scientific Investigations Map 2026–15",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
Q=np.zeros((H,W,4),np.float32); Q[...,3]=1
Q[...,:3]=np.array([0.86,0.92,0.96]); Q[LANDICE,:3]=np.array([0.97,0.96,0.93]); Q[ice,:3]=1.0
for lo,hi,c,_ in TCL:
    m=LANDICE&~ice&(T3>=lo)&(T3<hi); Q[m,:3]=np.array([int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)])/255.
ax.imshow(Q,extent=(0,W,H,0),interpolation='nearest',zorder=0)
landtint=np.zeros((H,W,4))
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.22)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# resource areas
# (hatching drawn as an image: vector hatches over such large areas run out of memory)
_yy,_xx=np.mgrid[0:H,0:W]
HATCH=np.zeros((H,W,4),np.float32)
for M_,hc,pat in ((HSA,'#1565c0',((_xx-_yy)%7==0)),(EGS,'#6a1b9a',((_xx+_yy)%7==0)),(GEOP,'#4e342e',((_xx+_yy)%6==0)|((_xx-_yy)%6==0))):
    rgb=np.array([int(hc[1:3],16),int(hc[3:5],16),int(hc[5:7],16)])/255.
    edge=M_&~ndi.binary_erosion(M_)
    m=(M_&pat)|edge; HATCH[m,:3]=rgb; HATCH[m,3]=0.85
del _yy,_xx
ax.imshow(HATCH,extent=(0,W,H,0),interpolation='nearest',zorder=3)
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
# surface manifestations and geothermal fields
MSY={'spring':('o',1.6,'#1e88e5'),'fumarole':('x',2.6,'#424242'),'geyser':('^',3.4,'#00838f'),'mud':('s',2.0,'#795548')}
for m in MANI:
    mk,ms,c=MSY[m['type']]; ax.plot(m['x'],m['y'],marker=mk,ms=ms,mfc=c,mec=c if mk!='x' else c,mew=0.5,zorder=5)
for f in sorted(FIELDS,key=lambda f:-f['pot']):
    c=FCOL[f['cls']]; st=f['status']
    face=c if st=='producing' else ('white' if st=='prospective' else '#ffe0b2')
    ax.plot(f['x'],f['y'],marker='o',ms=fsz(f),mfc=face,mec=c if st!='producing' else '#1a1a1a',mew=0.5 if st=='producing' else 0.9,zorder=6.5)
    if f['li']: ax.plot(f['x'],f['y'],marker='o',ms=fsz(f)+2.6,mfc='none',mec='#00acc1',mew=0.7,zorder=6.4)
# field labels and Table 1 numbers
SEL=sorted(FIELDS,key=lambda f:(-f['inst'],-f['pot']))[:16]
for i,f in enumerate(SEL): f['n']=i+1
_boxes=[]
for f in SEL:
    t=f"{f['n']} {f['name']}"; w,h=8.6*len(t)+4,12
    for dx,dy,ha,va in ((9,-7,'left','bottom'),(9,7,'left','top'),(-9,-7,'right','bottom'),(-9,7,'right','top')):
        x0=f['x']+dx if ha=='left' else f['x']+dx-w; y0=f['y']+dy-h if va=='bottom' else f['y']+dy
        if not any(x0<q[2] and q[0]<x0+w and y0<q[3] and q[1]<y0+h for q in _boxes): break
    _boxes.append((x0,y0,x0+w,y0+h))
    ax.text(f['x']+dx,f['y']+dy,t,fontsize=4.8,color='#1a1a1a',fontweight='bold',path_effects=halo,zorder=8,va=va,ha=ha)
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
EX.text(0,93.5,"Estimated temperature at 3 km depth",fontsize=9.5,fontstyle='italic',va='top'); y=88.6
for lo,hi,c,lab in TCL[::-1]:
    EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor=c,edgecolor='#555',lw=0.4)); EX.text(11,y,lab,fontsize=8.2,fontweight='bold',va='center'); y-=3.7
EX.text(1,y,"From the heat flow of SIM 2026–5, with a thermal blanket in thick sediments.",fontsize=7.0,color='#444',va='center'); y-=5.0
EX.text(0,y+1.2,"Resource areas",fontsize=9.5,fontstyle='italic',va='top'); y-=4.6
for hc,ht,t1,t2 in [('#1565c0','////','Hot sedimentary aquifers',f"{ST['area']['hsa']/1e6:.1f} million km², 90–160 °C at 3 km (cf. SIM 2026–16)"),
                    ('#6a1b9a','\\\\\\\\','Hot dry rock (EGS)',"radiogenic granites and basement, U–Th of SIM 2026–14b"),
                    ('#4e342e','xxxx','Geopressured zones',"deep basins with more than 7.5 km of sediments")]:
    plt.rcParams['hatch.color']=hc
    EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor='white',edgecolor=hc,lw=0.4,hatch=ht)); EX.text(11,y,t1,fontsize=8.2,fontweight='bold',va='center'); EX.text(46,y,t2,fontsize=6.6,color='#444',va='center'); y-=3.7
y-=1.4
EX.text(0,y+1.2,"Geothermal fields",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
for xx,cl,lab in [(1,'H','High enthalpy, > 150 °C (flash plants)'),(52,'M','Medium, 90–150 °C (binary plants)')]:
    EX.plot(xx+3,y,marker='o',ms=6,mfc=FCOL[cl],mec='#1a1a1a',mew=0.5); EX.text(xx+7,y,lab,fontsize=7.6,fontweight='bold',va='center')
y-=4.0
for xx,st,lab in [(1,'producing','Producing'),(30,'exploration','Under exploration'),(64,'prospective','Prospective')]:
    face='#9e9e9e' if st=='producing' else ('white' if st=='prospective' else '#e0e0e0')
    EX.plot(xx+3,y,marker='o',ms=6,mfc=face,mec='#1a1a1a' if st=='producing' else '#616161',mew=0.5 if st=='producing' else 0.9); EX.text(xx+7,y,lab,fontsize=7.8,fontweight='bold',va='center')
y-=4.0
EX.text(0,y,"Size gives the electric potential of the field:",fontsize=7.2,color='#444',va='center'); y-=4.0
for xx,p_,lab in [(1,3000,'> 2 500 MWe'),(36,1000,'800–2 500'),(64,100,'< 800')]:
    EX.plot(xx+3,y,marker='o',ms=fsz(dict(pot=p_))*1.15,mfc='#dddddd',mec='#1a1a1a',mew=0.5); EX.text(xx+7.5,y,lab,fontsize=7.8,fontweight='bold',va='center')
y-=4.0
EX.plot(4,y,marker='o',ms=8.5,mfc='none',mec='#00acc1',mew=0.9); EX.text(11,y,f"Lithium in the geothermal brine ({ST['li']} fields; cf. SIM 2026–13)",fontsize=7.8,fontweight='bold',va='center'); y-=5.0
EX.text(0,y+1.2,"Surface manifestations",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
for i,(t,lab) in enumerate([('geyser','Geyser'),('fumarole','Fumarole'),('spring','Hot spring'),('mud','Mud pool')]):
    mk,ms,c=MSY[t]; xx=1+i*25
    EX.plot(xx+3,y,marker=mk,ms=ms*1.6,mfc=c,mec=c,mew=0.7); EX.text(xx+7,y,lab,fontsize=7.8,fontweight='bold',va='center')
y-=5.0
EX.plot([1,8],[y,y],color=BC,lw=0.8); EX.text(11,y,"Plate boundary (dotted where spreading)",fontsize=8.2,fontweight='bold',va='center'); y-=5.0
EX.text(0,y,"Shallow geothermal energy (ground-source heat pumps) can be used almost\neverywhere and is not mapped.",fontsize=7.2,color='#444',va='center',linespacing=1.25)
# ---------- Table 2: reserves by nation ----------
CK=fig.add_axes([0.035,0.018,0.355,0.292]); CK.set_xlim(0,100); CK.set_ylim(-6.2,100); CK.axis('off')
CK.text(0,99,"TABLE 2. GEOTHERMAL POWER BY NATION",fontsize=10.5,fontweight='bold',va='top')
CK.plot([0,100],[91,91],color=INK,lw=1.0); CK.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Nation','left'),(52,'Installed','right'),(70,'Producing fields','right'),(86,'All fields','right'),(100,'Potential','right')]:
    CK.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
CK.text(52,82.6,"MWe",fontsize=6.0,color='#555',ha='right',va='center'); CK.text(100,82.6,"MWe",fontsize=6.0,color='#555',ha='right',va='center')
NA={k:v for k,v in ST['nations'].items() if k!='Unattributed'}
cand=sorted(NA.items(),key=lambda kv:(-kv[1]['inst'],-kv[1]['pot']))[:28]
shown=set(k for k,_ in cand); other=dict(inst=0,pot=0,prod=0,n=0)
for k,v in ST['nations'].items():
    if k not in shown:
        for q in other: other[q]+=v[q]
rows=cand+[('Other nations and unclaimed areas',other)]
RS=min(3.1,75.0/len(rows)); FS=6.6 if RS>=3.0 else 6.1
for r,(k,v) in enumerate(rows):
    yy=79.0-r*RS
    CK.text(0,yy,k,fontsize=FS,va='center',color=INK)
    CK.text(52,yy,f"{v['inst']:,.0f}" if v['inst'] else '—',fontsize=FS,va='center',ha='right')
    CK.text(70,yy,f"{v['prod']}",fontsize=FS,va='center',ha='right'); CK.text(86,yy,f"{v['n']}",fontsize=FS,va='center',ha='right',color='#444')
    CK.text(100,yy,f"{v['pot']:,.0f}",fontsize=FS,va='center',ha='right')
yy=79.0-len(rows)*RS+RS*0.45; CK.plot([0,100],[yy,yy],color=INK,lw=0.5); yy-=2.2
CK.text(0,yy,"Eurth total",fontsize=7.4,va='center',fontweight='bold')
CK.text(52,yy,f"{ST['inst']:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold'); CK.text(70,yy,f"{ST['nprod']}",fontsize=7.4,va='center',ha='right',fontweight='bold')
CK.text(86,yy,f"{ST['nfields']}",fontsize=7.4,va='center',ha='right',fontweight='bold'); CK.text(100,yy,f"{ST['pot']:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold')
CK.plot([0,100],[yy-2.2,yy-2.2],color=INK,lw=1.0)
CK.text(0,yy-3.6,"Installed: electric capacity of the power plants in operation (2026). Potential: electric capacity the identified fields could sustain for 30 years. The installed total\n"
        "is the Earth's (about 16 GW) plus the Moritzhafen field of Rutenland; direct uses of low-enthalpy heat (district heating, greenhouses, spas) are not counted.",fontsize=5.8,color='#444',va='top',linespacing=1.3)
# ---------- Table 1: largest geothermal fields ----------
TB=fig.add_axes([0.405,0.035,0.345,0.275]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. LARGEST GEOTHERMAL FIELDS",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[91,91],color=INK,lw=1.0); TB.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'No.','left'),(4.5,'Field','left'),(26,'Nation','left'),(45,'System','left'),(73,'°C','right'),(86,'Installed','right'),(100,'Potential','right')]:
    TB.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
TB.text(100,82.6,"MWe",fontsize=6.0,color='#555',ha='right',va='center'); TB.text(86,82.6,"MWe",fontsize=6.0,color='#555',ha='right',va='center')
for r,f in enumerate(SEL):
    yy=78.5-r*4.3
    TB.text(0.5,yy,str(f['n']),fontsize=7.0,va='center',fontweight='bold',color='#0b4f8a')
    TB.text(4.5,yy,f['name'],fontsize=7.0,va='center',fontweight='bold')
    TB.text(26,yy,f['nation'] or 'Unclaimed',fontsize=6.9,va='center',color=INK if f['nation'] else '#777',fontstyle='normal' if f['nation'] else 'italic')
    TB.text(45,yy,ST['KIND'][f['kind']].split(' (')[0].split(',')[0]+(', Li' if f['li'] else ''),fontsize=6.9,va='center')
    TB.text(73,yy,f"{f['T']:.0f}",fontsize=7.0,va='center',ha='right')
    TB.text(86,yy,f"{f['inst']:,.0f}",fontsize=7.0,va='center',ha='right'); TB.text(100,yy,f"{f['pot']:,.0f}",fontsize=7.0,va='center',ha='right')
yb=78.5-len(SEL)*4.3+2.2; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,f"{ST['nfields']} geothermal fields are mapped, {ST['nprod']} of them producing. °C: estimated reservoir temperature.",fontsize=6.2,color='#444',va='top',linespacing=1.3)
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"GEOTHERMAL RESOURCES\nOF EURTH",fontsize=18,fontweight='bold',color=INK,va='top',linespacing=1.05); y-=0.042
fig.text(X0,y,"Temperature at 3 km, Geothermal Fields\nand Resource Areas",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Elena Varga-Ishikawa, Luca Takahashi Ferri,\nand Matteo Hayashi-Conti",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.006
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km. Temperature from\n"
       "the heat flow and sediment thickness of this series (IGS SIM 2026–5 and –12); fields from\n"
       "the volcanoes and geologic map (SIM 2026–2 and –8); temperature classes after the Ionian\n"
       "Geothermal Association (IGA-Ionio, 2021). Lithium brines: SIM 2026–13; radiogenic\n"
       "granites: SIM 2026–14b; aquifers: SIM 2026–16.")
fig.text(X0,y,NOTES,fontsize=6.1,color='#333',va='top',linespacing=1.3); y-=0.0080*(NOTES.count('\n')+1)+0.004
fig.text(X0,y,"REFERENCES CITED",fontsize=6.6,fontweight='bold',color='#333',va='top'); y-=0.0082
REFS=[
"IGA-Ionio, 2021, Geothermal power generation worldwide—Country update reports:\n   Ionian Geothermal Association, 214 p.",
"Lund-Ota, J.W., and Toth, A.N., 2021, Direct utilization of geothermal energy:\n   Geothermics, v. 90, 101915.",
"Stefansson-Mori, V., 2005, World geothermal assessment: Proceedings of the World\n   Geothermal Congress, Antalya-Ionio, 6 p.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.7,color='#333',va='top',linespacing=1.2); y-=0.0142
y-=0.001
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.005
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–15",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_geothermal_map_eurth.png',dpi=200,facecolor='white')
print('done')
