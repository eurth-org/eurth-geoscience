_t=open('make_volc_layers.py').read().split("src=open('volcano_map.py')")[0]
exec(_t)
def rep(s,a,b):
    assert a in s,a; return s.replace(a,b,1)
src=open('hydro_map.py').read()
def tag_map(s):
    s=rep(s,"ax.imshow(Q,extent=","tag('heat'); ax.imshow(Q,extent=")
    s=rep(s,"landtint=np.zeros((H,W,4))","tag('landtint'); landtint=np.zeros((H,W,4))")
    s=rep(s,"ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE","tag('coast'); ax.contour(np.arange(W)+0.5,np.arange(H)+0.5,LANDICE")
    s=rep(s,"# brackish groundwater and aquifer-system boundaries\n","tag('plays')\n")
    s=rep(s,"BC='#6b7783'","tag('boundaries'); BC='#6b7783'")
    s=rep(s,"# springs and seawater intrusion\n","tag('fields')\n")
    s=rep(s,"# aquifer system labels and Table 1 numbers","tag('labels')")
    return s
s=src
s=rep(s,"fig=plt.figure(figsize=(FW,FH),dpi=200)\n","fig=plt.figure(figsize=(FW,FH),dpi=200)\n"+INFRA+"tag('header')\n")
s=rep(s,"# ---------- main map ----------","tag('frame')")
s=tag_map(s)
s=rep(s,"ax.set_xlim(0,W); ax.set_ylim(H,0)\nfor lon in","tag('frame')\nax.set_xlim(0,W); ax.set_ylim(H,0)\nfor lon in")
s=rep(s,"# scale bar","tag('scalebar')")
s=rep(s,"# ---------- EXPLANATION ----------","tag('explanation')")
s=rep(s,"# ---------- Table 2: reserves by nation ----------","tag('table2')")
s=rep(s,"# ---------- Table 1: major aquifer systems ----------","tag('table1')")
s=rep(s,"# ---------- title block ----------","tag('title')")
s=rep(s,"fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]","tag('footer')\nfig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]")
s=rep(s,"fig.savefig('igs_hydrogeology_map_eurth.png',dpi=200,facecolor='white')","export('layers_hydro_sheet',200)")
open('hydro_sheet_layers.py','w').write(s)
o=src
a=o.index("fig=plt.figure(figsize=(FW,FH),dpi=200)"); b=o.index("# ---------- main map ----------")
c=o.index("ax.set_xticks(")
o=o[:a]+"""SCALE=8000/(0.705*FW*200)
ODPI=200*SCALE
fig=plt.figure(figsize=(8000/ODPI,4000/ODPI),dpi=ODPI)
ax=fig.add_axes([0,0,1,1]); ax.axis('off')
"""+INFRA+"\n"+o[b:c].replace("ax=fig.add_axes([0.035,0.415,0.705,0.705*FW/FH/2])\n","")+"\n"+o[o.index("# plate boundaries (thin, for context)"):o.index("# scale bar")]
o=o.replace("for lon in range(-180,181,30): ax.axvline((lon+180)/360*W,color='#4a5a68',lw=0.35,alpha=0.45,zorder=2)\n","")
o=o.replace("for lat in range(-90,91,30): ax.axhline((90-lat)/180*H,color='#4a5a68',lw=0.35,alpha=0.45,zorder=2)\n","")
o=tag_map(o)
o=o+"ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis('off')\nexport('layers_hydro_overlay',ODPI)\n"
open('hydro_overlay_layers.py','w').write(o)
print('ok')
