import numpy as np, sys
from PIL import Image
from scipy import ndimage as ndi
from psd_tools import PSDImage
W,H=8000,4000
def river_fx(rgba):
    """Emulate the layer's ColorOverlay (197,240,253) + 1 px outside Stroke (81,132,200)."""
    a=rgba[...,3].astype(np.float32)/255.
    m=a>0
    out=np.zeros((H,W,4),np.float32)
    edge=m&~ndi.binary_erosion(m,structure=np.ones((3,3)),border_value=1)
    out[m,:3]=(197,240,253); out[m,3]=a[m]
    out[edge,:3]=(81,132,200)
    # stroke also on the inside edge of the shape (Photoshop strokes antialias across the edge)
    return out
def render(psd_path, groups=None, hide=()):
    p=PSDImage.open(psd_path)
    C=np.zeros((H,W,3),np.float32)
    def blend(rgb,al,x0,y0):
        h,w=al.shape
        xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
        if xe<=xs or ye<=ys: return
        a=al[ys-y0:ye-y0,xs-x0:xe-x0,None]; c=rgb[ys-y0:ye-y0,xs-x0:xe-x0]
        C[ys:ye,xs:xe]=c*a+C[ys:ye,xs:xe]*(1-a)
    def visit(l,op):
        if not l.visible or l.name in hide: return
        o=op*l.opacity/255.
        if l.is_group():
            for c in l: visit(c,o)
            return
        if l.bbox==(0,0,0,0): return
        if l.name=='Rivers and Lakes':
            im=l.topil().convert('RGBA'); full=np.zeros((H,W,4),np.uint8)
            x0,y0=l.offset; a=np.asarray(im); h,w=a.shape[:2]
            xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
            full[ys:ye,xs:xe]=a[ys-y0:ye-y0,xs-x0:xe-x0]
            fx=river_fx(full); blend(fx[...,:3],fx[...,3]*o,0,0); return
        try: im=l.topil()
        except Exception: return
        if im is None: return
        a=np.asarray(im.convert('RGBA')).astype(np.float32)
        x0,y0=l.offset
        from psd_tools.constants import BlendMode
        if l.blend_mode==BlendMode.COLOR:
            from cblend import color_blend
            h,w=a.shape[:2]; xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
            base=C[ys:ye,xs:xe]/255.; bl=a[ys-y0:ye-y0,xs-x0:xe-x0]
            al=bl[...,3:]/255.*o
            C[ys:ye,xs:xe]=(color_blend(base,bl[...,:3]/255.)*al+base*(1-al))*255.
            return
        blend(a[...,:3],a[...,3]/255.*o,x0,y0)
    for l in p:
        if groups is None or l.name in groups: visit(l,1.0)
    return C
def transmission(psd_path, groups):
    p=PSDImage.open(psd_path); F=np.ones((H,W),np.float32)
    def visit(l,op):
        if not l.visible: return
        o=op*l.opacity/255.
        if l.is_group():
            for c in l: visit(c,o)
            return
        if l.bbox==(0,0,0,0): return
        try: im=l.topil()
        except Exception: return
        if im is None: return
        fo=l.tagged_blocks.get_data(b'iOpa') if l.tagged_blocks else None
        a=np.asarray(im.convert('RGBA'))[...,3].astype(np.float32)/255.*o
        x0,y0=l.offset; h,w=a.shape
        xs,ys=max(x0,0),max(y0,0); xe,ye=min(x0+w,W),min(y0+h,H)
        if xe>xs and ye>ys: F[ys:ye,xs:xe]*=1-a[ys-y0:ye-y0,xs-x0:xe-x0]
    for l in p:
        if l.name in groups: visit(l,1.0)
    return F
if __name__=='__main__':
    C=render(sys.argv[1])
    np.save(sys.argv[2],np.clip(C+0.5,0,255).astype(np.uint8))
