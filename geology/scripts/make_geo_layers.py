_t=open('make_volc_layers.py').read().split("src=open('volcano_map.py')")[0]
exec(_t)
def rep(s,a,b):
    assert a in s,a; return s.replace(a,b,1)
src=open('geology_map.py').read()
def tag_map(s):
    s=rep(s,"ax.imshow(GRGB,","tag('units'); ax.imshow(GRGB,")
    s=rep(s,"# unit contacts","tag('contacts')")
    s=rep(s,"# coastline","tag('coast')")
    s=rep(s,"BC='#111111'","tag('boundaries'); BC='#111111'")
    s=rep(s,"# volcanoes","tag('volcanoes')")
    s=rep(s,"# unit symbols on large polygons","tag('unitlabels')")
    return s
s=src
s=rep(s,"fig=plt.figure(figsize=(FW,FH),dpi=200)\n","fig=plt.figure(figsize=(FW,FH),dpi=200)\n"+INFRA+"tag('header')\n")
s=rep(s,"# ---------- main map ----------","tag('frame')")
s=tag_map(s)
s=rep(s,"ax.set_xlim(0,W); ax.set_ylim(H,0)\nfor lon in","tag('frame')\nax.set_xlim(0,W); ax.set_ylim(H,0)\nfor lon in")
s=rep(s,"# scale bar","tag('scalebar')")
s=rep(s,"# ---------- EXPLANATION ----------","tag('explanation')")
s=rep(s,"# ---------- Table 1: map units by area ----------","tag('table1')")
s=rep(s,"# ---------- Table 2: geologic time scale ----------","tag('table2')")
s=rep(s,"# ---------- Notes ----------","tag('notes')")
s=rep(s,"# ---------- title block ----------","tag('title')")
s=rep(s,"fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]","tag('footer')\nfig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]")
s=rep(s,"fig.savefig('igs_geologic_map_eurth.png',dpi=200,facecolor='white')","export('layers_geo_sheet',200)")
open('geo_sheet_layers.py','w').write(s)
o=src
a=o.index("fig=plt.figure(figsize=(FW,FH),dpi=200)"); b=o.index("# ---------- main map ----------")
c=o.index("ax.set_xlim(0,W); ax.set_ylim(H,0)\nfor lon in")
d=o.index("# plate boundaries (major faults)"); e=o.index("# scale bar")
o=o[:a]+"""SCALE=8000/(0.705*FW*200)
ODPI=200*SCALE
fig=plt.figure(figsize=(8000/ODPI,4000/ODPI),dpi=ODPI)
ax=fig.add_axes([0,0,1,1]); ax.axis('off')
"""+INFRA+"\n"+o[b:c].replace("ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])\n","")+"\n"+o[d:e]
o=tag_map(o)
o=o+"ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis('off')\nexport('layers_geo_overlay',ODPI)\n"
open('geo_overlay_layers.py','w').write(o)
print('ok')
