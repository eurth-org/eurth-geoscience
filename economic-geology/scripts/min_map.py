import numpy as np, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D
D=json.load(open('volc.json'))
M=json.load(open('minerals.json')); DEPS=M['DEPS']; COM=M['COM']; GROUPS=M['GROUPS']; PROVS=M['PROVS']; PCOL=M['PCOL']; MS=M['stats']
MP=np.load('metprov.npy'); NOD=np.load('nodules.npy')
LANDICE=(landm|ice)
# ---------- symbols ----------
GSH={'fer':'s','base':'o','prec':'D','crit':'h','fert':'p','ind':'^','salt':'v','gem':'*','con':'X'}
GSC={'fer':1.0,'base':1.05,'prec':0.85,'crit':1.05,'fert':1.05,'ind':1.0,'salt':1.0,'gem':1.45,'con':0.95}
CC={'Fe':'#8c2d19','Mn':'#5b3a29','Cr':'#2f6b4f','Ni':'#7fae8a','Co':'#2c4ea3','Mo':'#6f7b8c','W':'#3d3d3d','V':'#a45a9b','Ti':'#c9c9c9',
    'Cu':'#d9762b','Pb':'#5d6d7e','Zn':'#8fb3c9','Sn':'#e6e6e6','Al':'#e8a6a0',
    'Au':'#f2c200','Ag':'#b9c4cc','PGE':'#6c7bd1',
    'Li':'#33b5a5','REE':'#c2185b','Gr':'#262626','Nb':'#7e57c2','Ta':'#4a6fa5','Ga':'#9ccc65','Ge':'#ff8a65','Sb':'#8d6e63','Be':'#4dd0e1',
    'P':'#7cb342','K':'#e53935','S':'#fdd835',
    'F':'#9575cd','Ba':'#90a4ae','B':'#f48fb1','Tc':'#e0f2f1','Kln':'#fafafa','Fsp':'#ffccbc','Si':'#fff59d','Mgs':'#bcaaa4','Dt':'#eceff1',
    'NaCl':'#ffffff','Gy':'#d7ccc8','LiB':'#26a69a',
    'Dia':'#e1f5fe','Em':'#2e7d32','Rb':'#c62828','Jd':'#66bb6a',
    'Ls':'#cfd8dc','Mb':'#f5f5f5','Gn':'#a1887f','Cl':'#bf7a50','Bs':'#455a64','Hg':'#8e99a3','Pm':'#d7d2c4'}
SZ={1:2.6,2:4.0,3:6.4}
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
fig.text(0.985,0.983,"Scientific Investigations Map 2026–13",fontsize=13,color=INK,va='center',ha='right')
fig.text(0.985,0.970,"Sheet 1 of 1",fontsize=9.5,color='#555',va='center',ha='right')
# ---------- main map ----------
ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])
pal=np.array([[0,0,0]]+[[int(c[1:3],16),int(c[3:5],16),int(c[5:7],16)] for c in PCOL],np.float32)/255.
Q=np.zeros((H,W,4),np.float32)
Q[...,:3]=np.array([0.86,0.92,0.96]); Q[...,3]=1                       # ocean
Q[LANDICE,:3]=np.array([0.97,0.96,0.93])                                 # land outside provinces
Q[ice,:3]=1.0
pm=(MP>0)&LANDICE; Q[pm,:3]=pal[MP[pm]]
ax.imshow(Q,extent=(0,W,H,0),interpolation='nearest',zorder=0)
landtint=np.zeros((H,W,4))
if 'ODPI' not in globals(): landtint[LANDICE]=np.dstack([np.clip(NM*0.86+255*0.14,0,255)/255.,np.full((H,W),0.30)])[LANDICE]
ax.imshow(landtint,extent=(0,W,H,0),interpolation='nearest',zorder=1)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE.astype(float),levels=[0.5],colors='#1f2a33',linewidths=0.45,zorder=3)
# marine minerals
plt.rcParams['hatch.color']='#29506d'; plt.rcParams['hatch.linewidth']=0.35
ax.contourf(np.arange(W)+0.5,np.arange(H)+0.5,NOD.astype(float),levels=[0.5,1.5],colors=['#b7cde0'],hatches=['..'],zorder=2)
ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,NOD.astype(float),levels=[0.5],colors='#29506d',linewidths=0.4,zorder=2)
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
        ax.plot(seg[:,0],seg[:,1],color=BC,lw=0.6,ls=(0,(1.5,1.2)) if c=='D' else '-',alpha=0.8,zorder=4)
# marine deposits
for q in M['SMS']: ax.plot(q['x'],q['y'],marker='o',ms=3.2,mfc='#d9762b',mec='#222',mew=0.35,zorder=7)
for q in M['CRU']: ax.plot(q['x'],q['y'],marker='^',ms=3.4,mfc='#2c4ea3',mec='#222',mew=0.35,zorder=7)
# deposits
for cls in (1,2,3):
    for d in DEPS:
        if d['cls']!=cls: continue
        c0=d['coms'][0]; gk=COM[c0][1]
        ax.plot(d['x'],d['y'],marker=GSH[gk],ms=SZ[cls]*GSC[gk],mfc=CC[c0],mec='#1a1a1a',mew=0.35 if cls<3 else 0.5,zorder=6+cls*0.1)
# world-class deposit labels
WC=[d for d in DEPS if d['cls']==3]
_boxes=[]                                             # labels that would overlap an earlier one try other corners
for d in sorted(WC,key=lambda d:(d['y'],d['x'])):
    t='-'.join(d['coms'][:3]); w,h=8.2*len(t)+4,11
    for dx,dy,ha,va in ((9,-6,'left','bottom'),(9,6,'left','top'),(-9,-6,'right','bottom'),(-9,6,'right','top')):
        x0=d['x']+dx if ha=='left' else d['x']+dx-w; y0=d['y']+dy-h if va=='bottom' else d['y']+dy
        if not any(x0<b[2] and b[0]<x0+w and y0<b[3] and b[1]<y0+h for b in _boxes): break
    else: dx,dy,ha,va=9,-6,'left','bottom'; x0=d['x']+dx; y0=d['y']+dy-h
    _boxes.append((x0,y0,x0+w,y0+h))
    ax.text(d['x']+dx,d['y']+dy,t,fontsize=4.3,color='#1a1a1a',fontweight='bold',path_effects=halo,zorder=7,va=va,ha=ha)
# selected deposits (Table 1)
SEL=[]; used=set()
for gk in ['base','prec','fer','crit','gem','fert','salt']:
    cand=sorted([d for d in WC if COM[d['coms'][0]][1]==gk],key=lambda d:(-len(d['coms']),d['x']))
    for d in cand[:{'base':4,'prec':3,'fer':3,'crit':3}.get(gk,1)]:
        SEL.append(d)
bxs=sorted([d for d in WC if d['type']=='BAN'],key=lambda d:-len(d['coms']))[:1]
SEL=bxs+[d for d in SEL if d not in bxs][:15]
SEL=sorted(SEL,key=lambda d:(d['y']//500,d['x']))[:16]
for i,d in enumerate(SEL):
    d['n']=i+1
    ax.text(d['x']-10,d['y']+8,str(i+1),fontsize=5.6,color='white',fontweight='bold',ha='right',va='top',zorder=8,
            bbox=dict(boxstyle='circle,pad=0.18',fc='#0b4f8a',ec='none'))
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
EX.text(0,93.5,"Metallogenic provinces",fontsize=9.5,fontstyle='italic',va='top')
y=88.6
for nm,c in zip(PROVS,PCOL):
    EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor=c,edgecolor='#333',lw=0.4))
    EX.text(11,y,nm,fontsize=8.2,fontweight='bold',va='center'); y-=3.55
EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor=(0.97,0.96,0.93),edgecolor='#333',lw=0.4))
EX.text(11,y,"Land outside the main provinces",fontsize=8.2,va='center',color='#444'); y-=3.55
EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor='white',edgecolor='#333',lw=0.4))
EX.text(11,y,"Ice sheets (resources unknown)",fontsize=8.2,va='center',color='#444'); y-=5.2
EX.text(0,y+1.5,"Mineral deposits",fontsize=9.5,fontstyle='italic',va='top'); y-=4.6
EX.text(0,y,"Symbol shape gives the group, colour the main commodity\n(see Commodity symbols). Size gives the deposit class:",fontsize=7.2,color='#444',va='center',linespacing=1.25); y-=5.3
for xx,cls,lab in [(2,3,'World-class'),(36,2,'Medium'),(64,1,'Small')]:
    EX.plot(xx+2,y,marker='o',ms=SZ[cls]*1.6,mfc='#d9762b',mec='#1a1a1a',mew=0.5); EX.text(xx+6,y,lab,fontsize=8.2,fontweight='bold',va='center')
y-=4.2
EX.text(0,y,"World-class deposits are labelled with up to three commodities\n(for example Cu-Mo-Au); numbers refer to Table 1.",fontsize=7.2,color='#444',va='center',linespacing=1.25); y-=6.2
EX.text(0,y+1.5,"Marine minerals",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
EX.add_patch(Rectangle((1,y-1.5),7,3.0,facecolor='#b7cde0',edgecolor='#29506d',lw=0.4,hatch='..'))
EX.text(11,y,"Polymetallic nodule fields",fontsize=8.2,fontweight='bold',va='center'); EX.text(62,y,"Mn, Ni, Cu, Co on abyssal plains",fontsize=7.0,color='#444',va='center'); y-=4.0
EX.plot(4.5,y,marker='o',ms=4.5,mfc='#d9762b',mec='#222',mew=0.4); EX.text(11,y,"Seafloor massive sulphides",fontsize=8.2,fontweight='bold',va='center'); EX.text(62,y,"Cu, Zn, Au at ridge vents",fontsize=7.0,color='#444',va='center'); y-=4.0
EX.plot(4.5,y,marker='^',ms=4.8,mfc='#2c4ea3',mec='#222',mew=0.4); EX.text(11,y,"Cobalt-rich crusts",fontsize=8.2,fontweight='bold',va='center'); EX.text(62,y,"Co, Ni, Pt, REE on seamount chains",fontsize=7.0,color='#444',va='center'); y-=5.2
EX.text(0,y+1.5,"Other symbols",fontsize=9.5,fontstyle='italic',va='top'); y-=4.4
EX.plot([1,8],[y,y],color='#1f2a33',lw=0.6); EX.text(11,y,"Coastline",fontsize=8.2,fontweight='bold',va='center'); y-=3.8
EX.plot([1,8],[y,y],color=BC,lw=0.8); EX.text(11,y,"Plate boundary (dotted where spreading)",fontsize=8.2,fontweight='bold',va='center')
# ---------- Commodity symbols ----------
CK=fig.add_axes([0.035,0.035,0.355,0.275]); CK.set_xlim(0,100); CK.set_ylim(0,100); CK.axis('off')
CK.text(0,99,"COMMODITY SYMBOLS",fontsize=10.5,fontweight='bold',va='top')
CK.plot([0,100],[91,91],color=INK,lw=1.0)
y=86.5
for gk,gname in GROUPS:
    coms=[c for c,v in COM.items() if v[1]==gk]
    CK.plot(1.6,y,marker=GSH[gk],ms=7*GSC[gk],mfc='#ffffff',mec='#1a1a1a',mew=0.6)
    CK.text(4.5,y,gname,fontsize=7.8,fontweight='bold',va='center')
    x=31; yy=y
    for c in coms:
        lab=f"{c} {COM[c][0]}"; wdt=1.9+0.95*len(lab)*0.62
        if x+wdt>100: x=31; yy-=4.3
        CK.plot(x+0.9,yy,marker=GSH[gk],ms=5.2*GSC[gk],mfc=CC[c],mec='#1a1a1a',mew=0.4)
        CK.text(x+2.6,yy,lab,fontsize=6.6,va='center'); x+=wdt+2.2
    y=yy-6.2
    CK.plot([0,100],[y+3.1,y+3.1],color='#ccc',lw=0.4)
# ---------- Table 1 ----------
TB=fig.add_axes([0.405,0.035,0.345,0.275]); TB.set_xlim(0,100); TB.set_ylim(0,100); TB.axis('off')
TB.text(0,99,"TABLE 1. SELECTED WORLD-CLASS DEPOSITS",fontsize=10.5,fontweight='bold',va='top')
TB.plot([0,100],[91,91],color=INK,lw=1.0); TB.plot([0,100],[85,85],color=INK,lw=0.5)
for x,tx,ha in [(0,'No.','left'),(5,'Commodities','left'),(25,'Deposit type','left'),(64,'Geologic province','left'),(100,'Location','right')]:
    TB.text(x,88,tx,fontsize=7.6,fontweight='bold',va='center',ha=ha)
TYN=MS['types']
for r,d in enumerate(SEL):
    yy=81.5-r*4.45
    TB.text(0.5,yy,str(d['n']),fontsize=7.4,va='center',fontweight='bold',color='#0b4f8a')
    TB.text(5,yy,', '.join(d['coms'][:4]),fontsize=7.4,va='center',fontweight='bold')
    TB.text(25,yy,TYN[d['type']],fontsize=7.0,va='center')
    TB.text(64,yy,d['prov'],fontsize=7.0,va='center')
    TB.text(100,yy,f"{abs(d['lat']):.0f}°{'N' if d['lat']>=0 else 'S'} {abs(d['lon']):.0f}°{'E' if d['lon']>=0 else 'W'}",fontsize=7.2,va='center',ha='right')
yb=81.5-len(SEL)*4.45+2.2; TB.plot([0,100],[yb,yb],color=INK,lw=1.0)
G=MS['groups']; tot=[sum(G[k][i] for k in G) for i in range(3)]
TB.text(0,yb-2,f"{MS['n']} deposits are shown: {tot[2]} world-class, {tot[1]} medium and {tot[0]} small. The North Aurelian Bauxite Province holds about\n"
        f"{MS['bauxite_naur']:.0f}% of Eurth's bauxite resources. Commodities use the chemical symbol where one exists (PGE platinum-group elements,\n"
        "REE rare-earth elements); the province is the nearest one on IGS SIM 2026–9.",fontsize=6.4,color='#444',va='top',linespacing=1.3)
# ---------- title block ----------
X0=0.77; y=0.318
fig.text(X0,y,"MINERAL RESOURCES OF EURTH",fontsize=18,fontweight='bold',color=INK,va='top'); y-=0.021
fig.text(X0,y,"Metallogenic Provinces and Major\nMineral Deposits",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.032
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Elena Marchetti-Oyama, Lorenzo Kato Bellini,\nand Sakura Ferri Watanabe",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
NOTES=("Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\n"
       "Deposit types follow the descriptive mineral deposit models of Cox-Sato and\n"
       "Singer (1986). Deposits are placed from the geologic map, geologic provinces,\n"
       "volcanoes, heat flow and sediment thickness of this series (IGS SIM 2026–1\n"
       "to –12) and from climate for weathering deposits. Size classes after\n"
       "Singer-Ito (1995). Coal, uranium and thorium are shown on SIM 2026–14b;\n"
       "mineral and thermal waters on SIM 2026–16.")
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0082*(NOTES.count('\n')+1)+0.005
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"Cox-Sato, D.P., and Singer, D.A., eds., 1986, Mineral deposit models: Ionian Geological\n   Survey Bulletin 1693, 379 p.",
"Hein-Moretti, J.R., Mizell, K., Koschinsky, A., and Conrad, T.A., 2013, Deep-ocean mineral\n   deposits as a source of critical metals: Ore Geology Reviews of Ionio, v. 51.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
"Singer-Ito, D.A., 1995, World class base and precious metal deposits—A quantitative\n   analysis: Economic Geology of Ionio, v. 90.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.8,color='#333',va='top',linespacing=1.2); y-=0.0146
y-=0.002
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.5)); y-=0.006
fig.text(X0,y,"Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0",fontsize=7.4,fontweight='bold',color=INK,va='top')
fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012],transform=fig.transFigure,color=INK,lw=0.8))
fig.text(0.5,0.005,"IONIAN GEOLOGICAL SURVEY  ·  SCIENTIFIC INVESTIGATIONS MAP 2026–13",fontsize=7,color='#555',ha='center',va='center')
fig.savefig('igs_mineral_resources_map_eurth.png',dpi=200,facecolor='white')
print('done')
