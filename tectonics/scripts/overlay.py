import numpy as np, pickle
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
import matplotlib.patheffects as pe
from scipy import ndimage as ndi
from PIL import Image
exec(open('render_igs.py').read().split("# ---------- base:")[0])   # data, colours, helpers (vel_at, pole, VR...)
OW,OH=Image.open('newbase_src.png').size          # 8000 x 4000
DPI=200; S=2.4                                    # line/text scale vs. the sheet version
fig=plt.figure(figsize=(OW/DPI,OH/DPI),dpi=DPI)
fig.patch.set_alpha(0)
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis('off'); ax.patch.set_alpha(0)
halo=[pe.withStroke(linewidth=2.6*S,foreground='white')]
case=[pe.withStroke(linewidth=0,foreground='white')]
def runs(cls,minlen=22):
    c=list(cls); changed=True
    while changed:
        changed=False; i=0; R=[]
        while i<len(c):
            j=i
            while j<len(c) and c[j]==c[i]: j+=1
            R.append([i,j,c[i]]); i=j
        for k,(i,j,v) in enumerate(R):
            if j-i<minlen and len(R)>1:
                nb=R[k-1][2] if k>0 else R[k+1][2]
                if 0<k<len(R)-1 and (R[k+1][1]-R[k+1][0])>(R[k-1][1]-R[k-1][0]): nb=R[k+1][2]
                for q in range(i,j): c[q]=nb
                changed=True; break
    R=[];i=0
    while i<len(c):
        j=i
        while j<len(c) and c[j]==c[i]: j+=1
        R.append((i,j,c[i])); i=j
    return R
def snap(s):
    p=s['p']
    for end in (0,-1):
        for x,y,L in J:
            if s['a'] in L and s['b'] in L and np.hypot(p[end,0]-x,p[end,1]-y)<45: p[end]=(x,y)
def cased(xs,ys,col,lw,**kw):
    ax.plot(xs,ys,color='white',lw=lw+1.6*S,alpha=0.85,solid_capstyle='round',zorder=4)
    ax.plot(xs,ys,color=col,lw=lw,solid_capstyle='round',zorder=5,**kw)
records=[]
for s in out:
    if s['L']<40: continue
    snap(s); p,t,n,cls=s['p'],s['t'],s['n'],s['cls']
    for i,j,c in runs(cls):
        seg=p[i:min(j+1,len(p))]
        if len(seg)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        kind='K' if (c=='C' and ca>0.42 and cb>0.42) else c
        records.append((s['a'],s['b'],seg,kind)); xs,ys=seg[:,0],seg[:,1]
        if kind=='D':
            cased(xs,ys,COL['D'],3.8*S); ax.plot(xs,ys,color='white',lw=1.0*S,zorder=6)
        elif kind in('C','K'):
            col=COL[kind]; cased(xs,ys,col,2.0*S)
            over=1 if cb>=ca else -1; sides=[over] if kind=='C' else [1,-1]
            for q,m in enumerate(range(i+12,j,24)):
                if m>=len(p): break
                sg=sides[q%len(sides)]; c0=p[m]; tt=t[m]; nn=n[m]*sg; sz=24
                ax.add_patch(Polygon([c0-tt*sz/2,c0+tt*sz/2,c0+nn*sz*0.9],closed=True,facecolor=col,edgecolor='white',lw=0.5*S,zorder=6))
        elif kind=='T':
            cased(xs,ys,COL['T'],2.2*S)
            if j-i>70:
                for m in range(i+35,j-20,120):
                    d=np.sign(s['vt'][m]) or 1
                    for sg in (1,-1):
                        c0=p[m]+n[m]*sg*16-t[m]*sg*d*20; dv=t[m]*sg*d*40
                        tip=c0+dv; back=tip-t[m]*sg*d*13+n[m]*sg*8
                        for xa,ya in (([c0[0],tip[0]],[c0[1],tip[1]]),([tip[0],back[0]],[tip[1],back[1]])):
                            ax.plot(xa,ya,color=COL['T'],lw=1.2*S,zorder=6,path_effects=[pe.withStroke(linewidth=2.6*S,foreground='white')])
        else:
            cased(xs,ys,COL['U'],2.0*S,ls=(0,(4,2.5)))
# velocity field
bm=np.zeros(F.shape,bool); bm[:,1:]|=F[:,1:]!=F[:,:-1]; bm[1:,:]|=F[1:,:]!=F[:-1,:]
bd=ndi.distance_transform_edt(~bm)
LAB={2:[(265,925),(3850,960)],22:[(818,830)],13:[(1359,560)],12:[(1157,760)],18:[(1468,790)],87:[(1387,1600)],
     1:[(1800,190)],86:[(2000,1735)],14:[(1840,1130)],11:[(2470,900)],4:[(3220,640)],59:[(3250,1290)],48:[(1080,1180)]}
BIG={1,2,86,14,11,4,59,48}
gy,gx=np.mgrid[110:H-30:150,75:W:150]; gy=(gy+((gx//150)%2)*75).reshape(-1); gx=gx.reshape(-1)
keep=gy<H-30; gx,gy=gx[keep],gy[keep]; ok=bd[gy,gx]>45
for k,L in LAB.items():
    for (lx_,ly_) in L:
        bg=k in BIG; ok&=~((np.abs(gx-lx_)<(210 if bg else 115))&(np.abs(gy-ly_)<(60 if bg else 42)))
pk=F[gy,gx]
for k in NAMES:
    m=(pk==k)&ok
    if not m.any(): continue
    ve,vn=vel_at(OM[k],gx[m].astype(float),gy[m].astype(float))
    ax.quiver(gx[m],gy[m],ve*13,-vn*13,angles='xy',scale_units='xy',scale=1,color='#0a2a5c',width=0.0014,
              headwidth=4,headlength=4.5,headaxislength=4,pivot='middle',zorder=7,edgecolor='white',linewidth=0.5*S)
# labels
def spaced(s): return ' '.join(s.upper())
for k,L in LAB.items():
    for (x,y) in L:
        bg=k in BIG; nm=spaced(NAMES[k])+("  P L A T E" if bg else ""); dyn=16 if bg else 12
        if k==2 and x>3000: nm=spaced(NAMES[k])+"\nP L A T E"; dyn=48
        ax.text(x,y-dyn,nm,linespacing=1.1,ha='center',va='center',fontsize=(12.5 if bg else 7.6)*S,fontweight='bold',color='#222',path_effects=halo,zorder=8)
        a0,a1=VR[k]
        ax.text(x,y+(14 if bg else 9),(f"{a0:.1f}–{a1:.1f} cm/yr" if a1-a0>=0.15 else f"{a1:.1f} cm/yr"),ha='center',va='center',
                fontsize=(8.5 if bg else 6.5)*S,color='#222',fontstyle='italic',path_effects=halo,zorder=8)
ABBR={1:'AR',2:'TH',4:'EU',11:'AD',12:'PA',13:'HE',14:'DA',18:'AL',22:'TI',48:'AU',59:'MA',86:'AN',87:'HK'}
for k in NAMES:
    la,lo,w=pole(OM[k])
    x,y=(lo+180)/360*W,(90-la)/180*H
    ax.plot(x,y,marker='*',ms=11*S,mfc='white',mec=INK,mew=1.0*S,zorder=9)
    ax.text(x+22,y-14,ABBR[k],fontsize=7.5*S,fontweight='bold',color=INK,path_effects=halo,zorder=9)
for idx,(x,y,L) in enumerate(sorted(J,key=lambda j:(j[1]//200,j[0])),1):
    ax.add_patch(Circle((x,y),21,facecolor='white',edgecolor=INK,lw=1.2*S,zorder=9))
    ax.text(x,y+1,str(idx),ha='center',va='center',fontsize=7.5*S,fontweight='bold',zorder=10)
fig.savefig('eurth_tectonic_overlay.png',dpi=DPI,transparent=True)
# preview composite
ov=Image.open('eurth_tectonic_overlay.png').convert('RGBA'); print(ov.size)
bs=Image.open('newbase_src.png').convert('RGBA')
Image.alpha_composite(bs,ov).convert('RGB').save('eurth_overlay_preview.jpg',quality=90)
