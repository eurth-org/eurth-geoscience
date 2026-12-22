import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
D=json.load(open('volc.json'))
O=json.load(open('oilgas.json')); FIELDS=[f for f in O['FIELDS'] if not f.get('hidden')]; BASINS=O['BASINS']; BEN=O['BEN']; ST=O['ST']
STAT=np.load('oil_basins.npy'); SANDS=np.load('oil_sands.npy'); SHALE=np.load('oil_shale.npy')
LANDICE=(landm|ice)
FC={'oil':'#2e7d32','gas':'#d32f2f','mixed':'#f39c12'}
SZ={1:3.0,2:5.0,3:8.0}
BCOL={1:'#d9a35f',2:'#f1d5a6',3:'#d6d6d6'}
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
fig.text(0.985,0.983,"Scientific Investigations Map 2026–14a",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
Q=np.zeros((H,W,4),np.float32); Q[...,3]=1
Q[...,:3]=np.array([0.86,0.92,0.96]); Q[LANDICE,:3]=np.array([0.97,0.96,0.93]); Q[ice,:3]=1.0
for k,c in BCOL.items():
    m=STAT==k; Q[m,:3]=np.array([int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)])/255.
ax.imshow(Q,extent=(0,W,H,0),interpolation='nearest',zorder=0)
landtint=np.zeros((H,W,4))
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.22)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# basin outlines and unconventional plays
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,(STAT>0).astype(float),levels=[0.5],colors='#8a5a1e',linewidths=0.45,zorder=3)
plt.rcParams['hatch.linewidth']=0.45
plt.rcParams['hatch.color']='#5d3a12'
ax.contourf(np.arange(W)+0.5,np.arange(H)+0.5,SANDS.astype(float),levels=[0.5,1.5],colors='none',hatches=['\\\\\\\\'],zorder=3)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,SANDS.astype(float),levels=[0.5],colors='#5d3a12',linewidths=0.5,zorder=3)
plt.rcParams['hatch.color']='#4f6b1f'
ax.contourf(np.arange(W)+0.5,np.arange(H)+0.5,SHALE.astype(float),levels=[0.5,1.5],colors='none',hatches=['////'],zorder=3)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,SHALE.astype(float),levels=[0.5],colors='#4f6b1f',linewidths=0.5,zorder=3)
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
# fields
for cls in (1,2,3):
    for f in FIELDS:
        if f['cls']!=cls: continue
        ax.plot(f['x'],f['y'],marker='o',ms=SZ[cls],mfc=FC[f['fluid']],mec='#1a1a1a',mew=0.35 if cls<3 else 0.55,zorder=6+cls*0.1)
# supergiant labels and Table 1 numbers
TOP=sorted(FIELDS,key=lambda f:-f['p2'])
ion=sorted([f for f in FIELDS if f.get('ionio')],key=lambda f:-f['p2'])
SEL=TOP[:14]+[f for f in ion if f not in TOP[:14]][:1]
SEL=sorted(SEL,key=lambda f:-f['p2'])
for i,f in enumerate(SEL):
    f['n']=i+1
lab_pts=[]
for f in SEL:                                     # stagger labels that would collide
    near=[p for p in lab_pts if abs(p[0]-f['x'])<160 and abs(p[1]-f['y'])<60]
    left=False
    ty=(min(p[1] for p in near)-7-20*len(near)) if near else f['y']-7; tx=(min(p[0] for p in near)) if near else f['x']
    if near: ax.plot([f['x'],tx+9],[f['y'],ty+2],color='#333',lw=0.3,zorder=8)
    dy=ty-f['y']; f_x=tx
    ax.text(f_x+10,f['y']+dy,f"{f['n']} {f['name']}",fontsize=4.8,color='#1a1a1a',fontweight='bold',
            path_effects=halo,zorder=8,va='bottom',ha='right' if left else 'left')
    lab_pts.append((f['x'],f['y']))
# benchmark crude pricing points
for b in BEN:
    ax.plot(b['x'],b['y']+14,marker='*',ms=10,mfc='#ffd400',mec='#1a1a1a',mew=0.6,zorder=9)
    ax.text(b['x']-12,b['y']+30,b['name'].split(' (')[0],fontsize=5.6,fontweight='bold',fontstyle='italic',color='#6a1b9a',path_effects=halo,zorder=9,va='top',ha='right')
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
EX.text(0,93.5,"Petroleum basins",fontsize=9.5,fontstyle='italic',va='top'); y=88.6
for k,t1,t2 in [(1,'Producing basin','Onshore and continental shelf'),(2,'Prospective basin','Deep water and frontier areas'),(3,'Unexplored basin','Polar seas and ice-bound margins')]:
    EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor=BCOL[k],edgecolor='#8a5a1e',lw=0.4)); EX.text(11,y,t1,fontsize=8.2,fontweight='bold',va='center'); EX.text(50,y,t2,fontsize=7.0,color='#444',va='center'); y-=3.7
EX.text(0,y-0.5,"Unconventional plays (contingent resources, 2C)",fontsize=9.5,fontstyle='italic',va='top'); y-=5.4
EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor='white',edgecolor='#5d3a12',lw=0.4,hatch='\\\\\\\\')); EX.text(11,y,'Oil sands and extra-heavy oil',fontsize=8.2,fontweight='bold',va='center'); EX.text(58,y,f"about {ST['c2']['sands_gbbl']:.0f} billion barrels",fontsize=7.0,color='#444',va='center'); y-=3.7
EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor='white',edgecolor='#4f6b1f',lw=0.4,hatch='////')); EX.text(11,y,'Shale oil and shale gas',fontsize=8.2,fontweight='bold',va='center'); EX.text(58,y,f"{ST['c2']['shale_gbbl']:.0f} bn bbl, {ST['c2']['shale_tcm']:.0f} trillion m³",fontsize=7.0,color='#444',va='center'); y-=5.2
EX.text(0,y+1.2,"Giant oil and gas fields",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
for xx,fl,lab in [(1,'oil','Oil'),(30,'gas','Gas'),(59,'mixed','Oil and gas')]:
    EX.plot(xx+3,y,marker='o',ms=6,mfc=FC[fl],mec='#1a1a1a',mew=0.5); EX.text(xx+7,y,lab,fontsize=8.2,fontweight='bold',va='center')
y-=4.2
EX.text(0,y,"Size gives the proved plus probable (2P) reserves:",fontsize=7.2,color='#444',va='center'); y-=4.0
for xx,cls,lab in [(1,3,'Supergiant, > 10 Gboe'),(39,2,'Major, 2–10'),(70,1,'Giant, 0.5–2')]:
    EX.plot(xx+3,y,marker='o',ms=SZ[cls]*1.3,mfc='#bbbbbb',mec='#1a1a1a',mew=0.5); EX.text(xx+7.5,y,lab,fontsize=7.8,fontweight='bold',va='center')
y-=4.2
EX.text(0,y,"Fields are named after the nearest town or sea; numbers refer to Table 1.\nSmaller fields (about 35% of reserves) are not shown.",fontsize=7.2,color='#444',va='center',linespacing=1.25); y-=6.4
EX.plot(4.5,y,marker='*',ms=10,mfc='#ffd400',mec='#1a1a1a',mew=0.6); EX.text(11,y,"Benchmark crude pricing point (Table 3)",fontsize=8.2,fontweight='bold',va='center'); y-=4.0
EX.plot([1,8],[y,y],color=BC,lw=0.8); EX.text(11,y,"Plate boundary (dotted where spreading)",fontsize=8.2,fontweight='bold',va='center'); y-=5.6
EX.text(0,y+1.2,"Reserve categories (PRMS, 2018)",fontsize=9.5,fontstyle='italic',va='top'); y-=4.6
for t1,t2 in [('1P','Proved: at least 90% probability of recovery'),('2P','Proved + probable: about 50% (best estimate)'),
              ('3P','Proved + probable + possible: about 10%'),('2C','Contingent: discovered, not yet commercial')]:
    EX.text(1,y,t1,fontsize=8.2,fontweight='bold',va='center'); EX.text(9,y,t2,fontsize=7.4,color='#333',va='center'); y-=3.4
y-=1.6
EX.text(0,y+1.2,"Crude grades",fontsize=9.5,fontstyle='italic',va='top'); y-=4.6
EX.text(1,y,"IPI gravity (Ionian Petroleum Institute; 141.5 / specific gravity − 131.5):\nlight > 31.1°, medium 22.3–31.1°, heavy 10–22.3°, extra-heavy < 10°.\nSulphur: sweet < 0.5%, sour ≥ 0.5%.",fontsize=7.4,color='#333',va='center',linespacing=1.25)
# ---------- Table 2: reserves by nation ----------
CK=fig.add_axes([0.035,0.018,0.355,0.292]); CK.set_xlim(0,100); CK.set_ylim(-6.2,100); CK.axis('off')
CK.text(0,99,"TABLE 2. OIL RESERVES BY NATION: REPORTED AND IGS ASSESSMENT",fontsize=10.5,fontweight='bold',va='top')
CK.plot([0,100],[91,91],color=INK,lw=1.0); CK.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
cols=[(0,'Nation','left'),(42,'Reported 1P','right'),(57,'IGS 1P','right'),(70,'IGS 2P','right'),(83,'IGS 3P','right'),(100,'Gas 2P','right')]
for x,tx,ha in cols: CK.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
CK.text(83,82.6,"billion barrels of oil",fontsize=6.0,color='#555',ha='right',va='center'); CK.text(100,82.6,"trillion m³",fontsize=6.0,color='#555',ha='right',va='center')
NA=ST['nations']; RP=ST['reported']; Z=dict(o1=0,o2=0,o3=0,g2=0,n=0)
cand=[(k,NA.get(k,Z),RP[k][0]) for k in RP if (RP[k][0] or NA.get(k,Z)['o1']>0.5)]
# then the largest holders that report nothing, so no nation with sizeable reserves is hidden in "Other"
cand+=sorted([(k,v,None) for k,v in NA.items() if k not in RP and k!='Unattributed' and v['o1']>0.5],key=lambda r:-r[1]['o1'])[:max(0,28-len(cand))]
cand=sorted(cand,key=lambda r:-max(r[1]['o1'],r[2] or 0))[:28]
shown=set(k for k,_,_ in cand); other=dict(o1=0,o2=0,o3=0,g2=0)
for k,v in NA.items():
    if k not in shown:
        for q in other: other[q]+=v[q]
rows=cand+[('Other nations and unclaimed areas',other,None)]
RS=min(3.1,75.0/len(rows)); FS=6.6 if RS>=3.0 else 6.1                # row step and font size fit the rows to the table
for r,(k,v,rp) in enumerate(rows):
    yy=79.0-r*RS; bold='normal'; col=INK
    CK.text(0,yy,k,fontsize=FS,va='center',fontweight=bold,color=col)
    ex=lambda v: f"{v:.4f}".rstrip('0').rstrip('.')
    CK.text(42,yy,'—' if rp is None else ex(rp),fontsize=FS,va='center',ha='right',color='#555',fontstyle='italic')
    flag=rp is not None and (v['o1']<0.6*rp or v['o1']>1.6*rp)
    for x,key in [(57,'o1'),(70,'o2'),(83,'o3')]: CK.text(x,yy,(ex(v[key]) if (key=='o1' and rp is not None and abs(v[key]-rp)<0.01) else f"{v[key]:,.1f}"),fontsize=FS,va='center',ha='right',fontweight='bold' if (key=='o1' and flag) else 'normal',color='#b23b3b' if (key=='o1' and flag) else col)
    CK.text(100,yy,f"{v['g2']:,.1f}",fontsize=FS,va='center',ha='right',color=col)
yy=79.0-len(rows)*RS+RS*0.45; CK.plot([0,100],[yy,yy],color=INK,lw=0.5); yy-=2.2
CK.text(0,yy,"Eurth total",fontsize=7.4,va='center',fontweight='bold')
for x,key in [(57,'p1'),(70,'p2'),(83,'p3')]: CK.text(x,yy,f"{ST['oil'][key]:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold')
CK.text(100,yy,f"{ST['gas']['p2']:,.0f}",fontsize=7.4,va='center',ha='right',fontweight='bold')
CK.plot([0,100],[yy-2.2,yy-2.2],color=INK,lw=1.0)
CK.text(0,yy-3.6,"Reported: national declarations (Eurth wiki, 2018–2026), exact values. IGS: this assessment, including offshore zones to 200 nautical miles; in red\n"
        "differ from the reported ones by more than 60%. Totals include fields too small to show,\n"
        "calibrated on the Earth's (about 1 730 billion barrels of oil and 188 trillion m³ of gas proved); oil plus later lore discoveries, gas from each basin's geology.",fontsize=5.8,color='#444',va='top',linespacing=1.3)
# ---------- Table 1: largest fields ----------
TB=fig.add_axes([0.405,0.035,0.345,0.275]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. LARGEST OIL AND GAS FIELDS",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[91,91],color=INK,lw=1.0); TB.plot([0,100],[84.5,84.5],color=INK,lw=0.5)
for x,tx,ha in [(0,'No.','left'),(4.5,'Field','left'),(22,'Nation','left'),(39,'Type, grade','left'),(66,'1P','right'),(76,'2P','right'),(86,'3P','right'),(100,'IPI, S%','right')]:
    TB.text(x,87.7,tx,fontsize=7.4,fontweight='bold',va='center',ha=ha)
TB.text(86,82.6,"billion barrels of oil equivalent",fontsize=6.0,color='#555',ha='right',va='center')
for r,f in enumerate(SEL):
    yy=78.5-r*4.6; c=INK
    TB.text(0.5,yy,str(f['n']),fontsize=7.2,va='center',fontweight='bold',color='#0b4f8a')
    TB.text(4.5,yy,f['name'],fontsize=7.2,va='center',fontweight='bold',color=c)
    TB.text(22,yy,f['nation'] or 'Unclaimed',fontsize=7.0,va='center',color=c if f['nation'] else '#777',fontstyle='normal' if f['nation'] else 'italic')
    TB.text(39,yy,f"{f['fluid'].capitalize()}"+('' if f['fluid']=='gas' else f", {f['grade'].lower()}")+(', offshore' if f['off'] else ''),fontsize=7.0,va='center')
    for x,key in [(66,'p1'),(76,'p2'),(86,'p3')]: TB.text(x,yy,f"{f[key]/1000:,.1f}",fontsize=7.2,va='center',ha='right')
    TB.text(100,yy,'—' if f['fluid']=='gas' else f"{f['api']:.0f}°, {f['s']:.2f}",fontsize=7.0,va='center',ha='right')
yb=78.5-len(SEL)*4.6+2.3; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
TB.text(0,yb-2,f"{ST['nfields']} giant fields are shown: {ST['super']} supergiant, {ST['giants']-ST['super']} major and {ST['large']} giant. "
        "Gas is converted at 6.29 barrels\nof oil equivalent per thousand m³ (1 boe ≈ 159 m³ of gas).",fontsize=6.2,color='#444',va='top',linespacing=1.3)
# ---------- Table 3: benchmarks (title block column, above title) ----------
T3=fig.add_axes([0.765,0.27,0.22,0.075]); T3.set_xlim(0,100); T3.set_ylim(0,100); T3.axis('off')
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"OIL AND GAS OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Petroleum Basins, Giant Fields, Reserves\nand Benchmark Crudes",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Matteo Hayashi-Conti, Giulia Mori Sartori,\nand Kenji Lombardi Okada",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.005
fig.text(X0,y,"TABLE 3. BENCHMARK CRUDES",fontsize=7.4,fontweight='bold',color=INK,va='top'); y-=0.010
for x,tx in [(X0,'Benchmark'),(X0+0.083,'Earth analogue'),(X0+0.135,'IPI, S%'),(X0+0.168,'Origin')]:
    fig.text(x,y,tx,fontsize=6.3,fontweight='bold',color='#333',va='top')
y-=0.0085
for b in BEN:
    c=INK
    fig.text(X0,y,b['name'],fontsize=6.3,fontweight='bold',color='#6a1b9a',va='top'); fig.text(X0+0.083,y,b['like'].replace('Western Canadian Select','WCS'),fontsize=6.3,color='#333',va='top')
    fig.text(X0+0.135,y,f"{b['api']:.1f}°, {b['s']:.2f}",fontsize=6.3,color='#333',va='top'); fig.text(X0+0.168,y,b['where'].replace(' (Nuova Fortuna hub)',', Nuova Fortuna'),fontsize=6.3,color=c,va='top')
    y-=0.0085
y-=0.003
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.005
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km. Basins from the\n"
       "sediment thickness and geologic provinces of this series (IGS SIM 2026–9 and –12); reserves\n"
       "after the Petroleum Resources Management System (SPE-Ionio, 2018). Coal, uranium and\n"
       "thorium are shown on SIM 2026–14b.")
fig.text(X0,y,NOTES,fontsize=6.1,color='#333',va='top',linespacing=1.3); y-=0.0080*(NOTES.count('\n')+1)+0.004
fig.text(X0,y,"REFERENCES CITED",fontsize=6.6,fontweight='bold',color='#333',va='top'); y-=0.0082
REFS=[
"Halbouty-Mori, M.T., ed., 2003, Giant oil and gas fields of the decade 1990–1999: Ionian\n   Association of Petroleum Geologists Memoir 78, 340 p.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"IPI, 2019, Manual of Petroleum Measurement Standards, chapter 9—Density determination\n   (IPI gravity): Ionian Petroleum Institute, 48 p.",
"SPE-Ionio, 2018, Petroleum Resources Management System, revised June 2018: Society of\n   Petroleum Engineers of Ionio, 57 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.7,color='#333',va='top',linespacing=1.2); y-=0.0142
y-=0.001
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.005
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–14a",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_oil_gas_map_eurth.png',dpi=200,facecolor='white')
print('done')
