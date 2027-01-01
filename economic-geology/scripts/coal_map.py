import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
C=json.load(open('coalu.json')); BAS=C['BASINS']; DU=C['U']; DT=C['TH']; ST=C['ST']
RANK=np.load('coal_rank.npy'); PEAT=np.load('peat.npy')
LANDICE=(landm|ice)
RCOL={1:'#c9a66b',2:'#9c6b3c',3:'#5a4636',4:'#1f1f1f'}
RN={1:'Lignite',2:'Sub-bituminous',3:'Bituminous',4:'Anthracite'}
UCOL={'UNC':'#f2c200','SST':'#ffe14d','GRN':'#b8c934','CAL':'#ff9f1a','IOC':'#e5541b'}
TCOL={'PLC':'#d98bd9','CRB':'#8e24aa','VEN':'#5e35b1'}
SZ={1:3.0,2:5.0,3:8.0}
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
fig.text(0.985,0.983,"Scientific Investigations Map 2026–14b",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
Q=np.zeros((H,W,4),np.float32); Q[...,3]=1
Q[...,:3]=np.array([0.86,0.92,0.96]); Q[LANDICE,:3]=np.array([0.97,0.96,0.93]); Q[ice,:3]=1.0
for k,c in RCOL.items():
    m=RANK==k; Q[m,:3]=np.array([int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)])/255.
ax.imshow(Q,extent=(0,W,H,0),interpolation='nearest',zorder=0)
landtint=np.zeros((H,W,4))
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.22)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# basin outlines and peat
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,(RANK>0).astype(float),levels=[0.5],colors='#3b2a1a',linewidths=0.45,zorder=3)
plt.rcParams['hatch.linewidth']=0.45
plt.rcParams['hatch.color']='#6d5a2a'
ax.contourf(np.arange(W)+0.5,np.arange(H)+0.5,PEAT.astype(float),levels=[0.5,1.5],colors='none',hatches=['....'],zorder=3)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,PEAT.astype(float),levels=[0.5],colors='#6d5a2a',linewidths=0.4,zorder=3)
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
# uranium and thorium deposits
for cls in (1,2,3):
    for d in DT:
        if d['cls']==cls: ax.plot(d['x'],d['y'],marker='D',ms=SZ[cls]*0.85,mfc=TCOL[d['type']],mec='#1a1a1a',mew=0.35,zorder=6+cls*0.1)
    for d in DU:
        if d['cls']==cls: ax.plot(d['x'],d['y'],marker='o',ms=SZ[cls],mfc=UCOL[d['type']],mec='#1a1a1a',mew=0.35 if cls<3 else 0.6,zorder=6.5+cls*0.1)
# coal basin labels and Table 1 numbers
SEL=sorted(BAS,key=lambda b:-b['P1'])[:16]
for i,b in enumerate(SEL): b['n']=i+1
_boxes=[(1064,649,1086,671)]      # clear of Kalei's world-class uranium deposit
for b in SEL:
    t=f"{b['n']} {b['name'].replace(' Coal Basin','').replace(' Coalfield','')}"; w,h=8.6*len(t)+4,12
    for dx,dy,ha,va in ((10,-8,'left','bottom'),(10,8,'left','top'),(-10,-8,'right','bottom'),(-10,8,'right','top')):
        x0=b['cx']+dx if ha=='left' else b['cx']+dx-w; y0=b['cy']+dy-h if va=='bottom' else b['cy']+dy
        if not any(x0<q[2] and q[0]<x0+w and y0<q[3] and q[1]<y0+h for q in _boxes): break
    _boxes.append((x0,y0,x0+w,y0+h))
    ax.plot(b['cx'],b['cy'],marker='s',ms=2.6,mfc='white',mec='#1a1a1a',mew=0.5,zorder=8)
    ax.text(b['cx']+dx,b['cy']+dy,t,fontsize=4.8,color='#1a1a1a',fontweight='bold',path_effects=halo,zorder=8,va=va,ha=ha)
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
EX.text(0,93.5,"Coal basins, by rank of the coal mined",fontsize=9.5,fontstyle='italic',va='top'); y=88.6
for k,t2 in [(4,'Paleozoic coal measures folded or deeply buried'),(3,'Paleozoic and Mesozoic platform cover'),
             (2,'Mesozoic and buried Cenozoic basins'),(1,'Young Cenozoic foreland and rift basins')]:
    EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor=RCOL[k],edgecolor='#3b2a1a',lw=0.4)); EX.text(11,y,RN[k],fontsize=8.2,fontweight='bold',va='center'); EX.text(42,y,t2,fontsize=7.0,color='#444',va='center'); y-=3.7
EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor='white',edgecolor='#6d5a2a',lw=0.4,hatch='....')); EX.text(11,y,'Peatlands',fontsize=8.2,fontweight='bold',va='center'); EX.text(42,y,f"about {ST['peat_km2']/1e3:,.0f} thousand km², not counted as coal",fontsize=7.0,color='#444',va='center'); y-=3.7
EX.plot(4.5,y,marker='s',ms=4,mfc='white',mec='#1a1a1a',mew=0.6); EX.text(11,y,"Basin centre; numbers refer to Table 1",fontsize=8.2,fontweight='bold',va='center'); y-=5.4
EX.text(0,y+1.2,"Uranium deposits",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
for t,lab in ST['U_T'].items():
    EX.plot(4.5,y,marker='o',ms=6,mfc=UCOL[t],mec='#1a1a1a',mew=0.5); EX.text(11,y,lab,fontsize=7.8,fontweight='bold',va='center')
    EX.text(100,y,f"{ST['u']['types'][t]/1000:.2f} Mt U",fontsize=7.0,color='#444',va='center',ha='right'); y-=3.5
y-=1.4
EX.text(0,y+1.2,"Thorium deposits",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
for t,lab in ST['TH_T'].items():
    EX.plot(4.5,y,marker='D',ms=5.2,mfc=TCOL[t],mec='#1a1a1a',mew=0.5); EX.text(11,y,lab,fontsize=7.8,fontweight='bold',va='center')
    EX.text(100,y,f"{ST['th']['types'][t]/1000:.2f} Mt Th",fontsize=7.0,color='#444',va='center',ha='right'); y-=3.5
y-=0.6
EX.text(0,y,"Size gives the identified resources (2P) of the deposit:",fontsize=7.2,color='#444',va='center'); y-=4.0
for xx,cls,lab in [(1,3,'World-class'),(36,2,'Large'),(64,1,'Medium and small')]:
    EX.plot(xx+3,y,marker='o',ms=SZ[cls]*1.2,mfc='#dddddd',mec='#1a1a1a',mew=0.5); EX.text(xx+7.5,y,lab,fontsize=7.8,fontweight='bold',va='center')
y-=4.2
EX.text(0,y,"Thorium in monazite sands and carbonatites is a by-product of the heavy\nminerals and rare earths of SIM 2026–13; uranium of the Olympic Dam type\nis a by-product of copper.",fontsize=7.2,color='#444',va='center',linespacing=1.25); y-=7.0
EX.plot([1,8],[y,y],color=BC,lw=0.8); EX.text(11,y,"Plate boundary (dotted where spreading)",fontsize=8.2,fontweight='bold',va='center'); y-=5.6
EX.text(0,y+1.2,"Resource categories",fontsize=9.5,fontstyle='italic',va='top'); y-=4.6
for t1,t2 in [('1P','Coal: proved reserves. Uranium: reasonably assured, < 80 USD/kg'),('2P','Coal: proved + probable. U and Th: identified, < 130 USD/kg'),
              ('3P','Coal: + possible (resources). U and Th: identified, < 260 USD/kg')]:
    EX.text(1,y,t1,fontsize=8.2,fontweight='bold',va='center'); EX.text(9,y,t2,fontsize=7.1,color='#333',va='center'); y-=3.4
# ---------- Table 2: reserves by nation ----------
CK=fig.add_axes([0.035,0.018,0.355,0.292]); CK.set_xlim(0,100); CK.set_ylim(-6.2,100); CK.axis('off')
CK.text(0,99,"TABLE 2. COAL, URANIUM AND THORIUM BY NATION",fontsize=10.5,fontweight='bold',va='top')
CK.plot([0,100],[91,91],color=INK,lw=1.0); CK.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'Nation','left'),(40,'Coal 1P','right'),(52,'2P','right'),(64,'3P','right'),(75,'Hard coal','right'),(88,'Uranium','right'),(100,'Thorium','right')]:
    CK.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
CK.text(64,82.6,"billion tonnes",fontsize=6.0,color='#555',ha='right',va='center'); CK.text(75,82.6,"% of 1P",fontsize=6.0,color='#555',ha='right',va='center')
CK.text(100,82.6,"thousand t, 2P",fontsize=6.0,color='#555',ha='right',va='center')
NA={k:v for k,v in ST['nations'].items() if k!='Unattributed'}
score=lambda v:v['c1']/1074+v['u2']/6080+v['th2']/6400
cand=sorted(NA.items(),key=lambda kv:-score(kv[1]))[:28]
shown=set(k for k,_ in cand); other=dict(c1=0,c2=0,c3=0,hard=0,u2=0,th2=0)
for k,v in ST['nations'].items():
    if k not in shown:
        for q in other: other[q]+=v[q]
rows=cand+[('Other nations and unclaimed areas',other)]
RS=min(3.1,75.0/len(rows)); FS=6.6 if RS>=3.0 else 6.1
for r,(k,v) in enumerate(rows):
    yy=79.0-r*RS
    CK.text(0,yy,k,fontsize=FS,va='center',color=INK)
    for x,key in [(40,'c1'),(52,'c2'),(64,'c3')]: CK.text(x,yy,f"{v[key]:,.1f}" if v[key]>0.05 else '—',fontsize=FS,va='center',ha='right')
    CK.text(75,yy,f"{100*v['hard']/v['c1']:.0f}" if v['c1']>0.05 else '—',fontsize=FS,va='center',ha='right',color='#444')
    CK.text(88,yy,f"{v['u2']:,.0f}" if v['u2']>0.5 else '—',fontsize=FS,va='center',ha='right')
    CK.text(100,yy,f"{v['th2']:,.0f}" if v['th2']>0.5 else '—',fontsize=FS,va='center',ha='right')
yy=79.0-len(rows)*RS+RS*0.45; CK.plot([0,100],[yy,yy],color=INK,lw=0.5); yy-=2.2
CK.text(0,yy,"Eurth total",fontsize=7.4,va='center',fontweight='bold')
for x,key in [(40,'p1'),(52,'p2'),(64,'p3')]: CK.text(x,yy,f"{ST['coal'][key]:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold')
hard=ST['coal']['rank']['Bituminous']+ST['coal']['rank']['Anthracite']
CK.text(75,yy,f"{100*hard/ST['coal']['p1']:.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold')
CK.text(88,yy,f"{ST['u']['t2']:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold'); CK.text(100,yy,f"{ST['th']['t2']:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold')
CK.plot([0,100],[yy-2.2,yy-2.2],color=INK,lw=1.0)
# review C1, C5: the note's figures are read from the data (Poja's lore coal, set after the calibration, adds to the Earth's)
_un=ST['nations'].get('Unattributed',{})
_uc=100*_un.get('c1',0)/ST['coal']['p1']; _ut=100*_un.get('th2',0)/ST['th']['t2']
CK.text(0,yy-3.6,"Hard coal: bituminous and anthracite. Nations are ranked by their share of the three resources. Calibrated on the Earth (1,074 billion tonnes of coal proved, 6.08 million tonnes of uranium and 6.4 million\n"
        f"of thorium); with the lore of Poja, Kalei and Ionio, {ST['coal']['p1']:,.0f} billion tonnes of coal ({100*hard/ST['coal']['p1']:.0f}% hard) and {ST['u']['t2']/1000:.2f} million of uranium. Unclaimed land holds {_uc:.0f}% of the coal and {_ut:.0f}% of the thorium.",fontsize=5.8,color='#444',va='top',linespacing=1.3)
# ---------- Table 1: largest coal basins ----------
TB=fig.add_axes([0.405,0.035,0.345,0.275]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. LARGEST COAL BASINS",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[91,91],color=INK,lw=1.0); TB.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'No.','left'),(4.5,'Basin','left'),(32,'Nation','left'),(53,'Main rank','left'),(74,'1P','right'),(84,'2P','right'),(94,'3P','right')]:
    TB.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
TB.text(94,82.6,"billion tonnes",fontsize=6.0,color='#555',ha='right',va='center')
for r,b in enumerate(SEL):
    yy=78.5-r*4.3
    TB.text(0.5,yy,str(b['n']),fontsize=7.0,va='center',fontweight='bold',color='#0b4f8a')
    TB.text(4.5,yy,b['name'],fontsize=7.0,va='center',fontweight='bold')
    TB.text(32,yy,b['nation'] or 'Unclaimed',fontsize=6.9,va='center',color=INK if b['nation'] else '#777',fontstyle='normal' if b['nation'] else 'italic')
    TB.text(53,yy,RN[b['rank']],fontsize=6.9,va='center')
    for x,key in [(74,'P1'),(84,'P2'),(94,'P3')]: TB.text(x,yy,f"{b[key]:,.1f}",fontsize=7.0,va='center',ha='right')
yb=78.5-len(SEL)*4.3+2.2; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,f"{ST['nbasins']} coal basins are mapped. Basins shared by several nations are listed under the one that holds most of them;\n"
        "Table 2 splits them by area.",fontsize=6.2,color='#444',va='top',linespacing=1.3)
T3=None
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"COAL, URANIUM AND THORIUM\nOF EURTH",fontsize=18,fontweight='bold',color=INK,va='top',linespacing=1.05); y-=0.042
fig.text(X0,y,"Coal Basins and Rank, Uranium and\nThorium Deposits",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Mori Sartori, Kenji Lombardi Okada,\nand Elena Varga-Ishikawa",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.006
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km. Coal basins and\n"
       "rank from the geologic map, provinces and sediment thickness of this series (IGS SIM\n"
       "2026–8, –9 and –12); uranium and thorium after the deposit classification of the Ionian\n"
       "Atomic Energy Agency (IAEA-Ionio, 2022). Oil and gas are shown on SIM 2026–14a;\n"
       "other minerals on SIM 2026–13.")
fig.text(X0,y,NOTES,fontsize=6.1,color='#333',va='top',linespacing=1.3); y-=0.0080*(NOTES.count('\n')+1)+0.004
fig.text(X0,y,"REFERENCES CITED",fontsize=6.6,fontweight='bold',color='#333',va='top'); y-=0.0082
REFS=[
"IAEA-Ionio and NEA, 2022, Uranium 2022—Resources, production and demand (the\n   'Red Book'): Ionian Atomic Energy Agency, 532 p.",
"IAEA-Ionio, 2019, World thorium occurrences, deposits and resources: Ionian Atomic\n   Energy Agency TECDOC-1877, 164 p.",
"Ionian Standard 11760, 2005, Classification of coals: Ionian Standards Organization, 9 p.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.7,color='#333',va='top',linespacing=1.2); y-=0.0142
y-=0.001
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.005
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–14b",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_coal_uranium_map_eurth.png',dpi=200,facecolor='white')
print('done')
