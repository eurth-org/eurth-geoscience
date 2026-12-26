TAGINFRA='''
import matplotlib.axes, os
LAYERS={}; _seen=[set(fig.findobj())]; _cur=[None]
def tag(name):
    now=set(fig.findobj()); new=now-_seen[0]
    if _cur[0] is not None: LAYERS.setdefault(_cur[0],[]).extend(new)
    _seen[0]=now; _cur[0]=name
def export(outdir,dpi):
    tag(None); os.makedirs(outdir,exist_ok=True); fig.patch.set_alpha(0)
    # ticks and labels belong to the layer of their axis, also those made while another layer was drawn (E42)
    for axis in [x for ax_ in fig.axes for x in (ax_.xaxis,ax_.yaxis)]:
        home=next((n for n,L in LAYERS.items() if axis in L),None)
        if home is None: continue
        part=set(axis.findobj())
        for n in LAYERS: LAYERS[n]=[a for a in LAYERS[n] if a not in part]
        LAYERS[home].extend(part)
    allA=[a for L in LAYERS.values() for a in L if not isinstance(a,matplotlib.axes.Axes)]
    shown={a for a in allA if a.get_visible()}      # what the sheet hides (tick grid lines, second labels) stays hidden (E42)
    for name,arts in LAYERS.items():
        S_=set(arts)&shown
        for a in allA: a.set_visible(a in S_)
        fig.savefig(f'{outdir}/{name}.png',dpi=dpi,transparent=True)
        print('layer',name,len(arts),flush=True)
'''
def rep(s,a,b,count=1):
    assert s.count(a)>=1,a
    return s.replace(a,b,count)
# ---------------- sheet ----------------
s=open('render_igs_flat.py').read()
s=rep(s,"# flat USGS-style base (no relief)","BASE_REL=np.clip(NM*0.86+255*0.14,0,255).astype(np.uint8)\n# flat USGS-style base (no relief)")
s=rep(s,"base[shedge]=[150,190,220]\n","base[shedge]=[150,190,220]\nBASE_FLAT=base\n")
s=rep(s,"fig=plt.figure(figsize=(FW,FH),dpi=200)\n","fig=plt.figure(figsize=(FW,FH),dpi=200)\n"+TAGINFRA+"tag('header')\n")
s=rep(s,"# ---------- main map ----------","tag('frame')")
s=rep(s,"ax.imshow(base,extent=(0,W,H,0),interpolation='lanczos')",
 "tag('base_rel_main'); ax.imshow(BASE_REL,extent=(0,W,H,0),interpolation='lanczos')\ntag('base_flat_main'); ax.imshow(BASE_FLAT,extent=(0,W,H,0),interpolation='lanczos')\ntag('frame')")
s=rep(s,"        records.append((s['a'],s['b'],seg,kind))\n        xs,ys=seg[:,0],seg[:,1]\n",
        "        records.append((s['a'],s['b'],seg,kind))\n        xs,ys=seg[:,0],seg[:,1]\n        tag('B_'+kind)\n")
s=rep(s,"lay=Image.fromarray(base.copy()); dr=ImageDraw.Draw(lay)","tag('misc')\nlay=Image.new('RGBA',(W,H),(0,0,0,0)); dr=ImageDraw.Draw(lay)")
s=rep(s,"dr.line(pts,fill=RGBC[kind],","dr.line(pts,fill=RGBC[kind]+(255,),")
s=rep(s,"lay=np.array(lay)\n","LAYB=np.array(lay)\n")
s=rep(s,"# velocity field (rates in cm/yr)","tag('vectors')")
s=rep(s,"        ax.text(x,y-dyn,nm,","        tag('names')\n        ax.text(x,y-dyn,nm,")
s=rep(s,"        a0,a1=VR[k]\n        ax.text(x,y+(14","        tag('speeds')\n        a0,a1=VR[k]\n        ax.text(x,y+(14")
s=rep(s,"ABBR={1:'AR'","tag('poles')\nABBR={1:'AR'")
s=rep(s,"# triple junctions\n","tag('junctions')\n")
s=rep(s,"    ia=fig.add_axes(rect); N=900; R=1.0; LIM=45","    P='N' if north else 'S'; tag(P+'_grat'); ia=fig.add_axes(rect); N=900; R=1.0; LIM=45")
s=rep(s,"""    img=lay[py,px].copy(); img[r>1]=255
    ia.imshow(img,extent=(-1,1,-1,1),interpolation='lanczos')""","""    out_=r>1
    for nm_,B in (('_base_rel',BASE_REL),('_base_flat',BASE_FLAT)):
        im_=np.dstack([B[py,px],np.where(out_,0,255).astype(np.uint8)])
        tag(P+nm_); ia.imshow(im_,extent=(-1,1,-1,1),interpolation='lanczos')
    bi=LAYB[py,px].copy(); bi[out_]=0
    tag(P+'_bounds'); ia.imshow(bi,extent=(-1,1,-1,1),interpolation='lanczos')
    tag(P+'_grat')""")
s=rep(s,"    # velocity arrows","    tag(P+'_vectors')")
s=rep(s,"    # poles in this hemisphere","    tag(P+'_poles')")
s=rep(s,"    # plate names for main polar plate","    tag(P+'_labels')")
s=rep(s,'fig.text(0.775,0.915-2*hh-0.04,"Azimuthal','tag(\'caption\')\nfig.text(0.775,0.915-2*hh-0.04,"Azimuthal')
s=rep(s,"# scale bar (true at equator: 10 km per source pixel)","tag('scalebar')")
s=rep(s,"# ---------- EXPLANATION ----------","tag('explanation')")
s=rep(s,'EX.text(0,1,"Base: tan = land','tag(\'exnote_flat\')\nEX.text(0,1,"Base: tan = land')
s=rep(s,"blue = deep ocean.\",fontsize=7.6,color='#444',va='bottom')\n",
        "blue = deep ocean.\",fontsize=7.6,color='#444',va='bottom')\ntag('exnote_rel')\nEX.text(0,1,\"Base: Eurth physical map — shaded relief on land, continental shelves in pale blue.\",fontsize=7.6,color='#444',va='bottom')\ntag('explanation')\n")
s=rep(s,"# ---------- Euler pole table ----------","tag('table1')")
s=rep(s,"# ---------- triple junction table ----------","tag('table2')")
# review E22: the notes of the relief sheet are read from it (they were made from the flat sheet's and said another method)
_nr=next(l for l in open('render_igs.py').read().split('\n') if l.startswith('NOTES='))
s=rep(s,"# ---------- title block (in-world) ----------","tag('title')\nNOTES_REL"+_nr[5:])
s=rep(s,"fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3);",
        "tag('notes_flat'); fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); tag('notes_rel'); fig.text(X0,y,NOTES_REL,fontsize=6.4,color='#333',va='top',linespacing=1.3); tag('title');")
s=rep(s,"fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]","tag('footer')\nfig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]")
s=rep(s,"fig.savefig('igs_tectonic_map_eurth_flat.png',dpi=200,facecolor='white')","export('layers_sheet',200)")
open('sheet_layers.py','w').write(s)
# ---------------- overlay ----------------
o=open('overlay.py').read()
o=rep(o,"ax.patch.set_alpha(0)\n","ax.patch.set_alpha(0)\n"+TAGINFRA)
o=rep(o,"records.append((s['a'],s['b'],seg,kind)); xs,ys=seg[:,0],seg[:,1]\n","records.append((s['a'],s['b'],seg,kind)); xs,ys=seg[:,0],seg[:,1]\n        tag('B_'+kind)\n")
o=rep(o,"# velocity field\n","tag('vectors')\n")
o=rep(o,"        ax.text(x,y-dyn,nm,","        tag('names')\n        ax.text(x,y-dyn,nm,")
o=rep(o,"        a0,a1=VR[k]\n","        tag('speeds')\n        a0,a1=VR[k]\n")
o=rep(o,"ABBR={1:'AR'","tag('poles')\nABBR={1:'AR'")
o=rep(o,"for idx,(x,y,L) in enumerate(sorted(J","tag('junctions')\nfor idx,(x,y,L) in enumerate(sorted(J")
a=o.index("fig.savefig('eurth_tectonic_overlay.png'")
o=o[:a]+"export('layers_overlay',DPI)\n"
open('overlay_layers.py','w').write(o)
print('ok')
