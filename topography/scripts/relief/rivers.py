import os; WORK = os.environ.get('EURTH_WORK', 'work')   # the cartographers' working files (PSD layers), not in the repository: see README
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from hydro import priority_flood, d8, accumulate
H,W=2000,4000
e=np.load('e_final.npy').astype(np.float64); land=np.load('land4k.npy'); ice=np.load('ice4k.npy')
wet=np.load('wet4k.npy'); arid=np.load('arid4k.npy')
riv8=np.array(Image.open(WORK + '/psd2/lay/new_rivers.png'))
old4=np.load('riv_old4k.npy')
sea=~land
f=priority_flood(e,sea|ice,1e-3); rec=d8(f,sea|ice)
runoff=np.clip(wet-0.12,0,None)**1.4
runoff[ice]=0
acc=accumulate(f,rec,runoff)
buf=ndi.binary_dilation(old4,iterations=3)
cand=land&~ice&(acc>0)
pa=acc[cand]
for T in [20,30,40,60]:
    s=((acc>T)&cand&~buf).sum(); print('T',T,'new cells',s)
T=30
stream=(acc>T)&cand
# drop streams that are too close to the coast to matter (tiny coastal gullies) and tiny networks
newc=stream&~buf
lab,k=ndi.label(newc,structure=np.ones((3,3))); sz=ndi.sum(newc,lab,range(1,k+1))
keep=np.isin(lab,1+np.where(sz>=10)[0])
print('new stream cells kept',keep.sum(),'networks',(sz>=10).sum())
# meander offsets: smooth noise fields (8k px units)
rng=np.random.default_rng(3)
mx=ndi.gaussian_filter(rng.standard_normal((H,W)),1.2,mode='wrap'); my=ndi.gaussian_filter(rng.standard_normal((H,W)),1.2,mode='wrap')
mx*=1.6/mx.std(); my*=1.6/my.std()
def pt(i):
    y,x=divmod(i,W); return (2*x+1+mx[y,x], 2*y+1+my[y,x])
img_major=Image.new('L',(2*W,2*H),0); img_minor=Image.new('L',(2*W,2*H),0)
dM=ImageDraw.Draw(img_major); dm=ImageDraw.Draw(img_minor)
ys,xs=np.nonzero(keep)
for y,x in zip(ys,xs):
    i=y*W+x; r=rec[i]
    if r<0: continue
    ry,rx=divmod(r,W)
    if not land[ry,rx]: 
        # river mouth: extend to the coast pixel
        pass
    (x0,y0),(x1,y1)=pt(i),pt(r)
    if abs(x1-x0)>100: continue
    # midpoint with a lateral wiggle for meanders
    mxp=(x0+x1)/2+(my[y,x]-my[ry,rx])*0.6; myp=(y0+y1)/2-(mx[y,x]-mx[ry,rx])*0.6
    d=dM if acc[y,x]>T*6 else dm
    d.line([(x0,y0),(mxp,myp),(x1,y1)],fill=255,width=1)
major=np.array(img_major)>0; minor=(np.array(img_minor)>0)&~major
land8=np.array(Image.open(WORK + '/psd2/lay/t_0-50m.png'))[...,3]>127
lake8=riv8[...,3]>0
major&=land8; minor&=land8
# never draw over existing rivers/lakes
major&=~lake8; minor&=~lake8
out=riv8.copy()
col=np.array([69,135,201],np.uint8)
out[major]=np.r_[col,255]; out[minor]=np.r_[col,110]
# corrections: existing rivers entirely inside hyper-arid deserts become intermittent (wadi) streams
lab8=np.load('rivlab.npy'); w8=np.repeat(np.repeat(wet,2,0),2,1)
ids=np.arange(1,lab8.max()+1); mxw=ndi.maximum(w8,lab8,ids); sz8=ndi.sum(lab8>0,lab8,ids)
e8=np.repeat(np.repeat(e,2,0),2,1); mxe=ndi.maximum(e8,lab8,ids)
wadi=ids[(mxw<0.1)&(mxe<2000)]
wm=np.isin(lab8,wadi)
out[wm,3]=np.minimum(out[wm,3],80)
print('wadi components',len(wadi),'px',wm.sum())
Image.fromarray(out).save('rivers_new8k.png')
np.save('acc_runoff.npy',acc.astype(np.float32))
print('existing px',(riv8[...,3]>0).sum(),'new major',major.sum(),'new minor',minor.sum())
