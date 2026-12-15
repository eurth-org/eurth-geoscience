import re,sys
BLOCK=r'''# ---------- title block (in-world) ----------
X0=0.77; y=0.258
fig.text(X0,y,"TECTONIC MAP OF EURTH",fontsize=20,fontweight='bold',color=INK,va='top'); y-=0.022
fig.text(X0,y,"Plate Boundaries, Euler Poles, Plate Velocities,\nand Triple Junctions",fontsize=12,color=INK,va='top',linespacing=1.2); y-=0.034
fig.text(X0,y,"By",fontsize=8.6,color='#333',va='top')
fig.text(X0+0.011,y,"Giulia Matsumoto-Rinaldi, Kenji Ferraro, Sara Hayashi,\nand Lorenzo Takeda Bianchi",fontsize=8.6,color=INK,fontweight='bold',va='top',linespacing=1.25); y-=0.022
fig.text(X0,y,"Prepared in cooperation with the Ionian Academy of Sciences",fontsize=7.6,fontstyle='italic',color='#333',va='top'); y-=0.011
fig.text(X0,y,"2026",fontsize=7.6,color='#333',va='top'); y-=0.009
fig.add_artist(plt.Line2D([X0,0.985],[y,y],transform=fig.transFigure,color=INK,lw=0.8)); y-=0.004
fig.text(X0,y,NOTES,fontsize=6.4,color='#333',va='top',linespacing=1.3); y-=0.0102*NOTES.count('\n')+0.012
fig.text(X0,y,"REFERENCES CITED",fontsize=6.8,fontweight='bold',color='#333',va='top'); y-=0.0085
REFS=[
"De Marchi, C., Sato-Gordini, R., and Argenti, D., 2010, Geologically current plate motions—\n   The IONVEL model: Geophysical Journal of the Ionian Astronomical Society, v. 181, p. 1–80.",
"Fortunato, D., and Ueda, S., 1975, On the relative importance of the driving forces of plate\n   motion: Geophysical Journal of the Ionian Astronomical Society, v. 43, p. 163–200.",
"Kobayashi-Ferrante, A., and Russo, M., 2019, IGS global coastline and continental-shelf\n   database, version 3: Ionian Geological Survey Data Series 1147.",
"Mancini, D.P., and Morimoto, T., 1969, Evolution and stability of triple junctions: Annals of the\n   Ionian Academy of Sciences, v. 224, p. 125–133.",
"Morimoto, T., 1968, Rigid crustal blocks and their rotation about Euler poles: Ionian Journal of\n   Geophysical Research, v. 73, p. 1959–1982.",
"Sanada, G.P., 1987, Map projections—A working manual: Ionian Geological Survey\n   Professional Paper 1395, 383 p.",
]
for r_ in REFS:
    fig.text(X0,y,r_,fontsize=5.9,color='#333',va='top',linespacing=1.22); y-=0.0152
y-=0.002
fig.text(X0,y,"Suggested citation:",fontsize=6.6,fontweight='bold',color='#333',va='top'); y-=0.0085
fig.text(X0,y,("Matsumoto-Rinaldi, G., Ferraro, K., Hayashi, S., and Takeda Bianchi, L., 2026, Tectonic map\n"
               "of Eurth—Plate boundaries, Euler poles, plate velocities, and triple junctions: Ionian\n"
               "Geological Survey Scientific Investigations Map 2026–1, 1 sheet."),fontsize=6.2,color='#333',va='top',linespacing=1.25)
'''
NOTES_RELIEF=('Equirectangular projection (Sanada, 1987); sphere of radius 6 371 km.\\n'
 'Shaded-relief base, coastlines, and shelf limits from the IGS global coastline\\n'
 'database, version 3 (Kobayashi-Ferrante and Russo, 2019).\\n'
 'Euler poles from least-squares inversion of plate-motion directions (Morimoto,\\n'
 '1968; De Marchi and others, 2010); plate speeds scaled to driving forces after\\n'
 'Fortunato and Ueda (1975). Boundary segments are classified as transform where\\n'
 'relative motion is within 35° of the boundary trend. Triple-junction notation\\n'
 'after Mancini and Morimoto (1969).')
NOTES_FLAT=NOTES_RELIEF.replace('Shaded-relief base, coastlines, and shelf limits','Coastlines, ice limits, and shelf limits')
for fn,notes in (('render_igs.py',NOTES_RELIEF),('render_igs_flat.py',NOTES_FLAT)):
    s=open(fn).read()
    a=s.index('# ---------- title block'); b=s.index("fig.add_artist(plt.Line2D([0.0,1],[0.012,0.012]")
    s=s[:a]+'NOTES="'+notes+'"\n'+BLOCK+s[b:]
    old='"Poles fitted by least squares to the prescribed motion direction and to speeds\\nfrom v = 1.5 + 16·SP + 2.5·RP − 2.5·CF − 3·CC. Argic and Antargic (polar caps):\\ndirection prescribed at the plate centroid. Values are model-derived and hypothetical."'
    assert old in s,fn
    s=s.replace(old,'"Poles from least-squares inversion of plate-motion directions (Morimoto, 1968);\\nspeeds v = 1.5 + 16·SP + 2.5·RP − 2.5·CF − 3·CC after Fortunato and Ueda (1975).\\nArgic and Antargic (polar caps): direction prescribed at the plate centroid."')
    open(fn,'w').write(s)
print('ok')
