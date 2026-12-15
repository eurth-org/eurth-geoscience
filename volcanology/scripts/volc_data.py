import numpy as np, pickle, json
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
rng=np.random.default_rng(7)
LANDM=landm|ice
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
def act(rate,hi,lo): return 'high' if rate>hi else ('moderate' if rate>lo else 'low')
V=[]      # volcanoes
RIDGE=[]  # oceanic ridge polylines with spreading rate
def far(x,y,d=34):
    return all(np.hypot(v['x']-x,v['y']-y)>d for v in V)
for s in out:
    if s['L']<40: continue
    p,t,n=s['p'],s['t'],s['n']
    for i,j,c in runs(s['cls']):
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        if c=='C' and not (ca>0.42 and cb>0.42):
            over=1 if cb>=ca else -1; op=s['b'] if over>0 else s['a']; dp=s['a'] if over>0 else s['b']
            for m in range(i+8,j-4,15):
                m2=min(j-1,max(i,m+int(rng.integers(-4,5))))
                d=rng.uniform(30,44)
                x,y=p[m2]+n[m2]*over*d
                xi,yi=int(x)%W,int(np.clip(y,0,H-1))
                if F[yi,xi]!=op or not far(x,y): continue
                rate=float(np.abs(s['vn'][max(i,m2-10):m2+10]).mean())
                V.append(dict(x=float(x),y=float(y),setting='arc',land=bool(LANDM[yi,xi]),activity=act(rate,4.5,2.0),
                              rate=rate,plate=NAMES[op],slab=NAMES[dp]))
        elif c=='D':
            seg=p[i:j]; onland=LANDM[np.clip(seg[:,1].astype(int),0,H-1),seg[:,0].astype(int)%W]
            rate=np.abs(s['vn'][i:j])
            RIDGE.append(dict(xy=seg.tolist(),rate=rate.tolist(),land=onland.tolist()))
            for m in range(i+6,j-3,14):
                k=m-i
                if onland[max(0,k-3):k+4].mean()>0.5:
                    jit=n[m]*rng.uniform(-10,10)
                    x,y=p[m]+jit
                    if not far(x,y,30): continue
                    V.append(dict(x=float(x),y=float(y),setting='rift',land=True,activity=act(float(rate[k]),4.0,1.5),
                                  rate=float(rate[k]),plate=NAMES[s['a']]+'/'+NAMES[s['b']],slab=''))
# ---- hotspots (lon, lat, name) ----
HS=[("HS1","Ring Atoll Hotspot",-149.0,-5.0),
    ("HS2","Central Europa Hotspot",106.0,25.7),
    ("HS3","South Adlantic Hotspot",33.8,-21.8),
    ("HS4","Mid-Adlantic Ridge Hotspot",5.9,-7.8),
    ("HS5","Antargic Hotspot",5.9,-73.5),
    ("HS6","Dhiive Hotspot",-98.73,-20.12),
    ("HS8","Sonnenland Plume",-0.28,38.47),
    ("HS9","Hodgson Hotspot",30.93,43.70)]
R_KM=6371.0
def xyz(lon,lat):
    l,f=np.radians(lon),np.radians(lat); return np.array([np.cos(f)*np.cos(l),np.cos(f)*np.sin(l),np.sin(f)])
def ll(v): v=v/np.linalg.norm(v); return np.degrees(np.arctan2(v[1],v[0])),np.degrees(np.arcsin(v[2]))
def rot(v,ax,ang):
    k=ax/np.linalg.norm(ax); return v*np.cos(ang)+np.cross(k,v)*np.sin(ang)+k*np.dot(k,v)*(1-np.cos(ang))
def topx(lon,lat): return (lon+180)/360*W,(90-lat)/180*H
HOT=[]
for code_,name,lon,lat in HS:
    x,y=topx(lon,lat); k=F[int(y),int(x)%W]; om=OM[k]; w=np.linalg.norm(om)
    track=[]; r0=xyz(lon,lat)
    for age in np.arange(0,(10.5 if code_=='HS8' else (25.5 if code_=='HS9' else 60.5)),0.5):
        rr=rot(r0,om,w*age)        # carried by plate motion since 'age' Myr
        lo,la=ll(rr); px,py=topx(lo,la)
        if F[int(np.clip(py,0,H-1)),int(px)%W]!=k: break
        track.append((float(age),float(px),float(py)))
    ve,vn=vel_at(om,x,y)
    HOT.append(dict(code=code_,name=name,lon=lon,lat=lat,x=x,y=y,plate=NAMES[k],speed=float(np.hypot(ve,vn)),
                    azim=float((np.degrees(np.arctan2(ve,vn))+360)%360),track=track,land=bool(LANDM[int(y),int(x)%W])))
    V.append(dict(x=x,y=y,setting='hotspot',land=bool(LANDM[int(y),int(x)%W]),activity='high',rate=0,plate=NAMES[k],slab=''))
# ===== feedback edits (Nova) =====
# 1) remove arc stratovolcano on the low coastal promontory (39.7S 53.7W)
V=[v for v in V if not (v['setting']=='arc' and abs(v['x']-1403)<3 and abs(v['y']-1441)<3)]
# 2) move the volcano to its north onto the offshore islet (~220 km from trench)
for v in V:
    if v['setting']=='arc' and abs(v['x']-1415)<3 and abs(v['y']-1408)<3:
        v['x'],v['y'],v['land']=1421.5,1427.5,True
# 3) LIP system: HS7 ridge-centred plume, track on Dolch-Adisi ending at the plateau (plume-head age)
inv={v_:k_ for k_,v_ in NAMES.items()}
kDA=inv['Dolch-Adisi']; om=OM[kDA]; w=np.linalg.norm(om)
hx,hy=2033.0,1491.0
hlon,hlat=hx/W*360-180,90-hy/H*180
r0=xyz(hlon,hlat); PLc=(1561.0,1490.0)
track=[]
for age in np.arange(0,80.5,0.5):
    lo,la=ll(rot(r0,om,w*age)); px,py=topx(lo,la)
    if F[int(np.clip(py,0,H-1)),int(px)%W]!=kDA and age>1: break
    track.append((float(age),float(px),float(py)))
dist=[np.hypot(px-PLc[0],py-PLc[1]) for _,px,py in track]
cut=int(np.argmin(dist)); LIPAGE=track[cut][0]; track=track[:cut+1]
ve,vn=vel_at(om,hx,hy)
HOT.append(dict(code='HS7',name='South Dolch Ridge Hotspot',lon=hlon,lat=hlat,x=hx,y=hy,plate='Dolch-Adisi',speed=float(np.hypot(ve,vn)),
                azim=float((np.degrees(np.arctan2(ve,vn))+360)%360),track=track,land=False,lip='LIP1'))
V.append(dict(x=hx,y=hy,setting='hotspot',land=False,activity='high',rate=0,plate='Adlantic/Dolch-Adisi',slab=''))
# plateau outline: irregular ellipse ~1300 x 800 km, elongated along the track (E-W)
rng2=np.random.default_rng(11)
th=np.linspace(0,2*np.pi,181)[:-1]
coslat=np.cos(np.radians(90-PLc[1]/H*180))
ax_=650/(10*coslat); ay_=400/10
noise=1+0.10*np.sin(3*th+0.7)+0.07*np.sin(5*th+2.1)+0.05*np.sin(8*th+0.3)
cx_,cy_=PLc[0]+15,PLc[1]+4
poly=[(float(cx_+ax_*noise[i]*np.cos(t)),float(cy_+ay_*noise[i]*np.sin(t))) for i,t in enumerate(th)]
LIP=dict(code='LIP1',name='Dolch Plateau',poly=poly,age=LIPAGE,area_km2=float(np.pi*650*400),
         center=(cx_,cy_))
# late-stage (rejuvenated) shield volcanism on the plateau islands
for (x,y) in ((1550.3,1484.9),(1572.9,1495.8)):
    V.append(dict(x=x,y=y,setting='plateau',land=True,activity='low',rate=0,plate='Dolch-Adisi',slab=''))
# 4) leaky transform (releasing bend) on the Dolch-Adisi–Antargic boundary: volcanic islets
for (x,y) in ((1500.5,1620.5),(1519.5,1608.5)):
    V.append(dict(x=x,y=y,setting='leaky',land=False,activity='moderate',rate=5.6,plate='Dolch-Adisi/Antargic',slab=''))
# 6) remove arc volcano at the Argic coastal border crossing (42.8N 38.6W), on request
V=[v for v in V if not (v['setting']=='arc' and abs(v['x']-1572)<3 and abs(v['y']-524)<3)]
# 7) move the arc volcano near Visagris onto the red-circle site (38.5N 40.5W), on request
for v in V:
    if v['setting']=='arc' and abs(v['x']-1556)<3 and abs(v['y']-566)<3:
        v['x'],v['y'],v['land']=1549.7,572.3,True
# 8) Verraine arc volcano on the highland belt (21.2N 110.4W), 325 km from the Thalassa-Tiauhain trench
V.append(dict(x=773.1,y=764.4,setting='arc',land=True,activity='high',rate=9.0,plate='Tiauhain',slab='Thalassa'))
# 9) remove the arc volcano just north of the Verraine volcano (22.9N 110.1W), on request
V=[v for v in V if not (v['setting']=='arc' and abs(v['x']-776)<3 and abs(v['y']-740)<3)]
# 10) Tavok: replace the arc volcano south of Lake Sinora with Mount Akila (low) and Sinora Caldera (moderate)
V=[v for v in V if not (v['setting']=='arc' and abs(v['x']/4000*360-180+84.6)<0.3 and abs(90-v['y']/2000*180+43.0)<0.3)]
V.append(dict(x=1047.2,y=1453.6,setting='arc',land=True,activity='low',rate=3.4,plate='Aurelian',slab='Thalassa'))
V.append(dict(x=1052.5,y=1466.0,setting='caldera',land=True,activity='moderate',rate=3.8,plate='Aurelian',slab='Thalassa'))
# 11) Sonnenland intraplate rifts (plume-assisted) and their volcanoes
IRIFT=[{"name": "central", "pts": [[1931.67, 575.98], [1934.51, 575.77], [1940.54, 575.2], [1954.37, 574.21], [1966.78, 577.33], [1971.6, 576.27], [1978.13, 575.13], [1984.72, 573.36], [1992.17, 571.66], [2004.37, 571.87], [2017.49, 570.03], [2021.04, 569.53], [2024.94, 568.96]], "solid": [1, 11]}, {"name": "south_a", "pts": [[1997.28, 613.22], [2001.18, 613.36], [2003.09, 613.5], [2011.82, 613.71], [2015.5, 613.78]], "solid": [1, 3]}, {"name": "south_b", "pts": [[2013.8, 606.27], [2017.92, 605.13], [2026.14, 602.79], [2032.03, 601.09], [2033.8, 600.59]], "solid": [1, 3]}]
V.append(dict(x=1940.54,y=575.2,setting='rift',land=True,activity='high',rate=0,plate='Dolch-Adisi',slab='',name='Westkluft'))
V.append(dict(x=1971.6,y=576.27,setting='rift',land=True,activity='moderate',rate=0,plate='Dolch-Adisi',slab='',name='Strumberg'))
V.append(dict(x=1984.72,y=573.36,setting='rift',land=True,activity='low',rate=0,plate='Dolch-Adisi',slab='',name='Schildberg'))
V.append(dict(x=2026.14,y=602.79,setting='rift',land=True,activity='moderate',rate=0,plate='Dolch-Adisi',slab='',name='Feurberg'))
V.append(dict(x=2003.09,y=613.5,setting='rift',land=True,activity='high',rate=0,plate='Dolch-Adisi',slab='',name='Aschenpalte'))
# 12) arc volcano on the northern half of the island off southern Argic (~58N 19E), ~210 km from the Argic-Adlantic trench
V.append(dict(x=2217.6,y=351.8,setting='arc',land=True,activity='high',rate=5.7,plate='Argic',slab='Adlantic'))
# 13) two more arc volcanoes along the volcanic belt of the same island
V.append(dict(x=2199.0,y=340.0,setting='arc',land=True,activity='moderate',rate=5.7,plate='Argic',slab='Adlantic'))
V.append(dict(x=2232.0,y=366.0,setting='arc',land=True,activity='high',rate=5.7,plate='Argic',slab='Adlantic'))
# 14) Ymutz Mizlan: off-axis volcanic field on the rift shoulder and a volcano at the SE rift tip (both low)
V.append(dict(x=1040.7,y=843.0,setting='rift',land=True,activity='low',rate=1.7,plate='Paran',slab=''))
V.append(dict(x=1088.0,y=896.0,setting='rift',land=True,activity='low',rate=1.2,plate='Paran',slab=''))
# 5) Bermuda-type extinct mid-plate volcano with carbonate cap, on a seafloor swell
V.append(dict(x=1710.0,y=1342.0,setting='extinct',land=True,activity='extinct',rate=0,plate='Dolch-Adisi',slab='',code='BT1'))
RISE=dict(code='BT1',center=(1710.0,1342.0),a_km=500.0,b_km=300.0)
print('LIP age',LIPAGE,'Myr; track points',len(track))
# 13) Mt Larun (Kalei): intraplate volcano above the stagnant Thalassa slab, ~1300 km behind the trench (Paektu analogue)
V.append(dict(x=1054.13,y=675.89,setting='intraplate',land=True,activity='low',rate=4.7,plate='Paran',slab='Thalassa',code='IP1',name='Mt Larun'))
json.dump(dict(V=V,RIDGE=RIDGE,HOT=HOT,LIP=LIP,RISE=RISE,IRIFT=IRIFT),open('volc.json','w'))
from collections import Counter
print(len(V),Counter((v['setting'],v['activity']) for v in V))
print(Counter((v['setting'],v['land']) for v in V))
for h in HOT: print(h['code'],h['name'],h['plate'],round(h['speed'],1),round(h['azim']),'track Myr',h['track'][-1][0] if h['track'] else None)
# 14) Tazuaq plateau volcano (rift-flank volcanic plateau, added 14-12-2026)
# appended directly to volc.json: x=995.35, y=775.0, setting rift, land, activity low
