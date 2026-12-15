INFRA=open('make_layered.py').read().split("TAGINFRA='''")[1].split("'''")[0]
INFRA=INFRA.replace("    allA=[a for L in LAYERS.values() for a in L if not isinstance(a,matplotlib.axes.Axes)]\n","""    import matplotlib.axis as _mx
    axkids=set()
    for A in fig.findobj(lambda o: isinstance(o,_mx.Axis)):
        axkids|=set(A.findobj())-{A}
    allA=[a for L in LAYERS.values() for a in L if not isinstance(a,matplotlib.axes.Axes) and a not in axkids]
""")
src=open('volcano_map.py').read()
def rep(s,a,b):
    assert a in s,a; return s.replace(a,b,1)
def tag_map(s):
    s=rep(s,"# volcanic-activity density (glow)","tag('glow')")
    s=rep(s,"# tectonic context (subdued)","tag('tectonics')")
    s=rep(s,"# spreading-ridge volcanism: width ~ spreading rate","tag('ridges')")
    s=rep(s,"# large igneous province (oceanic plateau)","tag('lip')")
    s=rep(s,"# Bermuda-type swell and extinct capped volcano","tag('swell')")
    s=rep(s,"# intraplate rifts (Sonnenland): solid where active, dashed at the dying tips","tag('irift')")
    s=rep(s,"# hotspot tracks","tag('tracks')")
    s=rep(s,"for v in VOL:\n    fc=ACOL[v['activity']]","for v in VOL:\n    tag('V_'+v['setting'])\n    fc=ACOL[v['activity']]")
    s=rep(s,"for h in HOT:\n    ax.add_patch(Circle((h['x'],h['y']),9,","tag('hotspots')\nfor h in HOT:\n    ax.add_patch(Circle((h['x'],h['y']),9,")
    s=rep(s,"for q in EXT:","tag('extinct')\nfor q in EXT:")
    s=rep(s,"# plate names (small, grey) for orientation","tag('platenames')")
    return s
# ---------- sheet ----------
s=src
s=rep(s,"fig=plt.figure(figsize=(FW,FH),dpi=200)\n","fig=plt.figure(figsize=(FW,FH),dpi=200)\n"+INFRA+"tag('header')\n")
s=rep(s,"# ---------- main map ----------","tag('frame')")
s=rep(s,"ax.imshow(BASE,extent=(0,W,H,0),interpolation='lanczos')","tag('base'); ax.imshow(BASE,extent=(0,W,H,0),interpolation='lanczos'); tag('frame')")
s=tag_map(s)
s=rep(s,"# scale bar","tag('scalebar')")
s=rep(s,"# ---------- EXPLANATION (right column) ----------","tag('explanation')")
s=rep(s,"# ---------- Table 1: hotspots ----------","tag('table1')")
s=rep(s,"# ---------- Table 2: census ----------","tag('table2')")
s=rep(s,"# ---------- Notes ----------","tag('notes')")
s=rep(s,"# ---------- title block ----------","tag('title')")
s=rep(s,"fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]","tag('footer')\nfig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]")
s=rep(s,"fig.savefig('igs_volcanic_activity_map_eurth.png',dpi=200,facecolor='white')","export('layers_volc_sheet',200)")
open('volc_sheet_layers.py','w').write(s)
# ---------- overlay (8000x4000, same visual scale as sheet) ----------
o=src
a=o.index("fig=plt.figure(figsize=(FW,FH),dpi=200)"); b=o.index("# volcanic-activity density (glow)")
DPI=200*8000/(0.705*FW*200) if False else None
o=o[:a]+"""SCALE=8000/(0.705*FW*200)
ODPI=200*SCALE
fig=plt.figure(figsize=(8000/ODPI,4000/ODPI),dpi=ODPI)
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis('off')
"""+INFRA+"\n"+o[b:]
o=tag_map(o)
c=o.index("# scale bar")
o=o[:c]+"ax.set_xlim(0,W); ax.set_ylim(H,0)\nexport('layers_volc_overlay',ODPI)\n"
open('volc_overlay_layers.py','w').write(o)
print('ok')
