import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np, pickle, json
src=open(WORK + '/render_igs_flat.py').read()
i0=src.index('def runs'); i1=src.index('records=[]')
out,J,NAMES,FAM,VEL=pickle.load(open(WORK + '/cls_e.pkl','rb'))
exec(src[i0:i1])
segs=[]
for s in out:
    if s['L']<40: continue
    snap(s); p,t,n,cls=s['p'],s['t'],s['n'],s['cls']
    for i,j,c in runs(cls):
        idx=np.arange(i,min(j+1,len(p)))
        if len(idx)<2: continue
        ca=s['ca'][i:j].mean(); cb=s['cb'][i:j].mean()
        kind='K' if (c=='C' and ca>0.42 and cb>0.42) else c
        over=1 if cb>=ca else -1
        segs.append(dict(kind=kind,p=p[idx],n=n[idx],over=over,vn=s['vn'][idx],vt=s['vt'][idx],a=NAMES.get(s['a']),b=NAMES.get(s['b'])))
pickle.dump(segs,open('segs.pkl','wb'))
from collections import Counter; print(Counter(s['kind'] for s in segs))
