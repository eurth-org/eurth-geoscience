from psd_tools import PSDImage
from PIL import Image
import numpy as np, os
def load(d,k):
    p=f'{d}/{k}.png'
    if not os.path.exists(p): return None
    im=Image.open(p).convert('RGBA'); bb=im.getchannel('A').getbbox()
    if bb is None: return None
    return im.crop(bb),bb
def add(parent,d,item):
    # item: (layer_name, key) or (group_name, [items], visible, open)
    if isinstance(item[1],list):
        name,items=item[0],item[1]; vis=item[2] if len(item)>2 else True
        g=parent.create_group(name=name,open_folder=item[3] if len(item)>3 else False)
        for it in reversed(items): add(g,d,it)        # items listed top -> bottom
        g.visible=vis; return
    name,key=item
    r=load(d,key)
    if r is None: print('  (empty, skipped)',name); return
    im,bb=r
    parent.create_pixel_layer(im,name=name,top=bb[1],left=bb[0])
def build(path,size,d,tree):
    # the sheet PSDs (4800 x 3400) can be left out while maps are checked: EURTH_NO_SHEET_PSD=1, or a file .no_sheet_psd in
    # the build folder; the overlay PSDs are always made (the overlay PNG is flattened from them)
    if tuple(size)==(4800,3400) and (os.environ.get('EURTH_NO_SHEET_PSD')=='1' or os.path.exists('.no_sheet_psd')):
        print('sheet PSD skipped',path); return
    psd=PSDImage.new('RGB',size,color=(255,255,255))
    for it in reversed(tree): add(psd,d,it)
    from psd_tools.constants import Compression
    psd._record.image_data.compression=Compression.RLE
    psd.save(path); print('saved',path,os.path.getsize(path)//1024//1024,'MB')

BOUNDS=[('Divergent boundaries (ridges, rifts)','B_D'),('Subduction zones','B_C'),('Continental collision','B_K'),
        ('Transform boundaries','B_T'),('Low relative motion','B_U')]
# ---------- 1) overlay ----------
build('Eurth_Tectonic_Overlay.psd',(8000,4000),'layers_overlay',[
  ('TECTONIC OVERLAY',[
     ('Triple junctions','junctions'),
     ('Euler poles','poles'),
     ('Labels',[('Plate names','names'),('Plate speeds (cm-yr)','speeds')],True,True),
     ('Plate velocity vectors','vectors'),
     ('Plate boundaries',BOUNDS,True,True),
  ],True,True),
])
# white background for the sheet
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_sheet/bg.png')
def inset(P,title):
    return (title,[('Labels','%s_labels'%P),('Euler poles','%s_poles'%P),('Velocity vectors','%s_vectors'%P),
                   ('Plate boundaries','%s_bounds'%P),('Graticule and title','%s_grat'%P)],True,False)
build('Eurth_Tectonic_Map_IGS_Relief_Flat.psd',(4800,3400),'layers_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),
                   ('Explanation','explanation'),('Table 1 - Euler poles','table1'),('Table 2 - Triple junctions','table2'),
                   ('Scale bar','scalebar'),('Polar inset caption','caption')],True,False),
  ('MAIN MAP - TECTONICS',[('Triple junctions','junctions'),('Euler poles','poles'),
                   ('Labels',[('Plate names','names'),('Plate speeds (cm-yr)','speeds')],True,False),
                   ('Plate velocity vectors','vectors'),('Plate boundaries',BOUNDS,True,False)],True,True),
  ('POLAR INSETS',[inset('N','North polar region'),inset('S','South polar region')],True,False),
  ('Map frame and graticule','frame'),
  ('VERSION - RELIEF',[('Title-block notes (relief)','notes_rel'),('Explanation base note (relief)','exnote_rel'),
                   ('North inset base (relief)','N_base_rel'),('South inset base (relief)','S_base_rel'),
                   ('Main map base (relief)','base_rel_main')],True,True),
  ('VERSION - FLAT',[('Title-block notes (flat)','notes_flat'),('Explanation base note (flat)','exnote_flat'),
                   ('North inset base (flat)','N_base_flat'),('South inset base (flat)','S_base_flat'),
                   ('Main map base (flat)','base_flat_main')],False,True),
  ('Background','bg'),
])
