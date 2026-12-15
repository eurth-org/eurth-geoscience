import numpy as np, json
from scipy import ndimage as ndi
from skimage.graph import MCP_Geometric
exec(open('render_igs_flat.py').read().split("# ---------- figure & frame")[0])
D=json.load(open('volc.json'))
S=4; gh,gw=H//S,W//S
LI=(landm|ice)
landc=ndi.zoom(LI.astype(np.uint8),1/S,order=0)[:gh,:gw].astype(bool)
sea=~landc
PAD=260
seaP=np.concatenate([sea[:,-PAD:],sea,sea[:,:PAD]],1)
lat=90-(np.arange(gh)+0.5)/gh*180
kmx=(10*S*np.cos(np.radians(lat))).clip(4)[:,None]*np.ones((1,gw+2*PAD))
cost=np.where(seaP,1.0,np.inf)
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
SRC=[]
zones=json.load(open('seis_zones.json'))
Mz={(z['name'],z['type']):z['M'] for z in zones}
for s in out:
    if s['L']<40: continue
    A,B=NAMES[s['a']],NAMES[s['b']]
    for i,j,c in runs(s['cls']):
        if c!='C' or j-i<6: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        if ca>0.42 and cb>0.42: continue
        over=1 if cb>=ca else -1
        name=f"{B if over>0 else A} / {A if over>0 else B}"
        M=Mz.get((name,'Subduction megathrust'),8.5)
        p=s['p'][i:j]; n_=s['n'][i:j]
        pts=p-n_*over*4        # seaward side of trench
        SRC.append(dict(name=name,kind='Megathrust',M=M,pts=pts.tolist(),A0=float(np.clip(7*10**(0.5*(M-9)),1,12)),d0=180.0))
for v in D['V']:
    if v['setting']=='arc' and not v['land'] and v['activity']=='high':
        SRC.append(dict(name='Submarine arc volcano',kind='Volcanic',M=0,pts=[[v['x'],v['y']]],A0=2.5,d0=25.0))
for h in D['HOT']:
    if h['code']=='HS9':
        SRC.append(dict(name='Mt Hodgson caldera (Llalta)',kind='Volcanic',M=0,pts=[[h['x'],h['y']]],A0=9.0,d0=45.0))
print('sources',len(SRC))
AMP=np.zeros((gh,gw)); WHO=np.full((gh,gw),-1)
for k,sr in enumerate(SRC):
    pts=np.array(sr['pts'])
    r=np.clip((pts[:,1]/S).astype(int),0,gh-1); c=((pts[:,0]/S).astype(int)%gw)+PAD
    ok=seaP[r,c]
    if not ok.any():
        # nudge to nearest sea cell
        _,(iy,ix)=ndi.distance_transform_edt(~seaP,return_indices=True); r,c=iy[r,c],ix[r,c]
    else: r,c=r[ok],c[ok]
    m=MCP_Geometric(cost*1.0,fully_connected=True)
    cum,_=m.find_costs(list(zip(r,c)))
    dkm=cum*np.sqrt(kmx*10*S)          # approx cell length (geometric mean of x/y km)
    d=dkm[:,PAD:PAD+gw]
    # combine wrapped copies
    left=dkm[:,gw:gw+PAD]; right=dkm[:,PAD:2*PAD]
    d[:,:PAD]=np.minimum(d[:,:PAD],dkm[:,gw+PAD:gw+2*PAD])
    d[:,-PAD:]=np.minimum(d[:,-PAD:],dkm[:,:PAD])
    a=sr['A0']*np.sqrt(sr['d0']/(sr['d0']+d))*np.exp(-d/4000)
    a=np.where(np.isfinite(a),a,0)
    upd=a>AMP; AMP=np.where(upd,a,AMP); WHO=np.where(upd,k,WHO)
AMP=ndi.gaussian_filter(AMP,0.8,mode=('nearest','wrap'))*sea
np.save('tsu_amp.npy',AMP); np.save('tsu_sea.npy',sea)
# coastal run-up (Green's law + shoaling): ~3x offshore amplitude, capped
coast=ndi.binary_dilation(landc,iterations=1)&sea
RUN=np.where(coast,np.clip(AMP*3.0,0,40),np.nan)
np.save('tsu_runup.npy',RUN)
json.dump([dict(name=s['name'],kind=s['kind'],M=s['M'],A0=s['A0'],n=len(s['pts'])) for s in SRC],open('tsu_sources.json','w'))
cr=RUN[np.isfinite(RUN)]
print('coastal runup m: p50 %.1f p90 %.1f max %.1f'%tuple(np.percentile(cr,[50,90,100])))
