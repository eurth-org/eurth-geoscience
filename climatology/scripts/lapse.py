import numpy as np
from scipy import ndimage as ndi
from collections import Counter
from classes import C,IDX as I
cur=np.load('cls1.npy'); d=np.load('diff2.npy'); E=np.load('E_mod.npy'); land=np.load('land.npy')
H,W=cur.shape
alat=np.abs(np.repeat((90-(np.arange(H)+0.5)/H*180)[:,None],W,1))
R=ndi.binary_dilation(d,iterations=3)&land
ys,xs=np.where(R); s=(slice(ys.min(),ys.max()+1),slice(xs.min(),xs.max()+1))
c=cur[s].copy(); e=E[s]; a=alat[s]; r=R[s]; new=c.copy()
def rule(frm,cond,to):
    m=r&(new==I[frm])&cond; new[m]=I[to]
rule('BWh',e>900,'BSh'); rule('BSh',e>1300,'BSk'); rule('BWh',e>1500,'BSk')
rule('Cwa',e>1200,'Cwb'); rule('Aw/As',e>1300,'Cwb')
rule('Dfa',e>800,'Dfb'); rule('Dfb',e>1000,'Dfc'); rule('Dfc',(a>=65)&(e>900),'ET')
rule('Csa',e>900,'Csb'); rule('Csb',e>1600,'Csc')
ch=new!=c
chs=ndi.binary_opening(ch,structure=np.ones((3,3)))
new[ch&~chs]=c[ch&~chs]
print('changed',(new!=c).sum(), Counter((C[x][0],C[y][0]) for x,y in zip(c[new!=c].tolist(),new[new!=c].tolist())).most_common())
out=cur.copy(); out[s]=new; out[cur==-1]=-1
np.save('cls2.npy',out)
