import numpy as np
def lum(c): return 0.3*c[...,0]+0.59*c[...,1]+0.11*c[...,2]
def clipc(c):
    l=lum(c)[...,None]; n=c.min(-1,keepdims=True); x=c.max(-1,keepdims=True)
    c=np.where(n<0,l+(c-l)*l/np.maximum(l-n,1e-6),c)
    c=np.where(x>1,l+(c-l)*(1-l)/np.maximum(x-l,1e-6),c)
    return c
def color_blend(base,blend):
    """Photoshop 'Color' mode: hue+saturation of blend, luminosity of base (values 0..1)."""
    d=lum(base)-lum(blend)
    return clipc(blend+d[...,None])
