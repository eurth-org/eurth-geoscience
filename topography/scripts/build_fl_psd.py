exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Cities in and out of the flood zones','names'),('Rivers','isolines'),('Coastlines','coast')]
build('Eurth_Flood_Hazard_Overlay.psd',(8000,4000),'layers_fl_overlay',[('FLOOD HAZARD OVERLAY',MAP+[('Flood zones, 100 and 500 years (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_fl_sheet/bg.png')
build('Eurth_Flood_Hazard_Map_IGS.psd',(4800,3400),'layers_fl_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Greatest river floods','table1'),('Table 2 - Flood-prone land by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - CAUSES, GROWTH FACTOR, STORM SURGE',[('Small maps','smallmaps')],True,False),
  ('MAP A - FLOOD HAZARD',MAP+[('Ocean','landtint'),('Map frame and graticule','frame'),('Flood zones','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('type','Flood_Cause','Causes of the floods (70%)'),('growth','Flood_Growth','Flood growth factor (70%)'),('surge','Storm_Surge','Storm surge of 100 years (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_fl_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
