import numpy as np, numba as nb, heapq
@nb.njit(cache=True)
def priority_flood(e, sea, eps):
    H,W=e.shape
    out=e.copy(); done=np.zeros((H,W),np.bool_)
    # heap arrays
    cap=H*W
    hv=np.empty(cap,np.float64); hi=np.empty(cap,np.int64); n=0
    def push(hv,hi,n,v,i):
        k=n; hv[k]=v; hi[k]=i
        while k>0:
            p=(k-1)//2
            if hv[p]>hv[k]:
                hv[p],hv[k]=hv[k],hv[p]; hi[p],hi[k]=hi[k],hi[p]; k=p
            else: break
        return n+1
    for y in range(H):
        for x in range(W):
            if sea[y,x]:
                done[y,x]=True
    for y in range(H):
        for x in range(W):
            if not sea[y,x]:
                b=False
                for dy in (-1,0,1):
                    for dx in (-1,0,1):
                        yy=y+dy; xx=(x+dx)%W
                        if yy<0 or yy>=H: continue
                        if sea[yy,xx]: b=True
                if b:
                    done[y,x]=True; n=push(hv,hi,n,out[y,x],y*W+x)
    while n>0:
        v=hv[0]; i=hi[0]
        n-=1; hv[0]=hv[n]; hi[0]=hi[n]
        k=0
        while True:
            l=2*k+1; r=l+1; s=k
            if l<n and hv[l]<hv[s]: s=l
            if r<n and hv[r]<hv[s]: s=r
            if s==k: break
            hv[s],hv[k]=hv[k],hv[s]; hi[s],hi[k]=hi[k],hi[s]; k=s
        y=i//W; x=i%W
        for dy in (-1,0,1):
            for dx in (-1,0,1):
                if dy==0 and dx==0: continue
                yy=y+dy; xx=(x+dx)%W
                if yy<0 or yy>=H or done[yy,xx]: continue
                done[yy,xx]=True
                if out[yy,xx]<=v+eps: out[yy,xx]=v+eps
                n=push(hv,hi,n,out[yy,xx],yy*W+xx)
    return out
@nb.njit(cache=True)
def d8(e, sea):
    H,W=e.shape; rec=-np.ones(H*W,np.int64)
    for y in range(H):
        for x in range(W):
            if sea[y,x]: continue
            best=0.0; bi=-1
            for dy in (-1,0,1):
                for dx in (-1,0,1):
                    if dy==0 and dx==0: continue
                    yy=y+dy; xx=(x+dx)%W
                    if yy<0 or yy>=H: continue
                    dist=1.41421356 if dx!=0 and dy!=0 else 1.0
                    s=(e[y,x]-e[yy,xx])/dist
                    if s>best: best=s; bi=yy*W+xx
            rec[y*W+x]=bi
    return rec
def accumulate(e, rec, w):
    H,W=e.shape
    order=np.argsort(-e.ravel(),kind='stable')
    return _acc(order,rec,w.ravel().astype(np.float64)).reshape(H,W)
@nb.njit(cache=True)
def _acc(order,rec,w):
    a=w.copy()
    for i in order:
        r=rec[i]
        if r>=0: a[r]+=a[i]
    return a
@nb.njit(cache=True)
def priority_carve(e, sea, eps):
    """Priority-Flood with breaching: pits are drained by lowering a channel along the
    flood path instead of filling them flat (avoids parallel flow lines on filled flats)."""
    H,W=e.shape
    out=e.copy(); done=np.zeros((H,W),np.bool_); par=-np.ones(H*W,np.int64)
    cap=H*W
    hv=np.empty(cap,np.float64); hi=np.empty(cap,np.int64); n=0
    for y in range(H):
        for x in range(W):
            if sea[y,x]: done[y,x]=True
    for y in range(H):
        for x in range(W):
            if not sea[y,x]:
                b=False
                for dy in (-1,0,1):
                    for dx in (-1,0,1):
                        yy=y+dy; xx=(x+dx)%W
                        if yy<0 or yy>=H: continue
                        if sea[yy,xx]: b=True
                if b:
                    done[y,x]=True
                    k=n; hv[k]=out[y,x]; hi[k]=y*W+x; n+=1
                    while k>0:
                        p=(k-1)//2
                        if hv[p]>hv[k]:
                            t=hv[p]; hv[p]=hv[k]; hv[k]=t; ti=hi[p]; hi[p]=hi[k]; hi[k]=ti; k=p
                        else: break
    while n>0:
        v=hv[0]; i=hi[0]
        n-=1; hv[0]=hv[n]; hi[0]=hi[n]
        k=0
        while True:
            l=2*k+1; r=l+1; s=k
            if l<n and hv[l]<hv[s]: s=l
            if r<n and hv[r]<hv[s]: s=r
            if s==k: break
            t=hv[s]; hv[s]=hv[k]; hv[k]=t; ti=hi[s]; hi[s]=hi[k]; hi[k]=ti; k=s
        y=i//W; x=i%W
        cur=out[y,x]
        for dy in (-1,0,1):
            for dx in (-1,0,1):
                if dy==0 and dx==0: continue
                yy=y+dy; xx=(x+dx)%W
                if yy<0 or yy>=H or done[yy,xx]: continue
                done[yy,xx]=True
                j=yy*W+xx; par[j]=i
                if out[yy,xx]<=cur:
                    # breach: lower the path back toward the outlet so the pit drains
                    lvl=out[yy,xx]
                    c=i
                    while c>=0:
                        cy=c//W; cx=c%W
                        lvl-=eps
                        if out[cy,cx]<=lvl: break
                        out[cy,cx]=lvl
                        c=par[c]
                k=n; hv[k]=out[yy,xx]; hi[k]=j; n+=1
                while k>0:
                    p=(k-1)//2
                    if hv[p]>hv[k]:
                        t=hv[p]; hv[p]=hv[k]; hv[k]=t; ti=hi[p]; hi[p]=hi[k]; hi[k]=ti; k=p
                    else: break
    return out
