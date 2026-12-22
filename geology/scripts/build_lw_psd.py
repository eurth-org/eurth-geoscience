exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Lake names','names'),('Rivers and lake shores','isolines'),('Coastlines','coast')]
build('Eurth_Lakes_Wetlands_Overlay.psd',(8000,4000),'layers_lw_overlay',[('LAKES AND WETLANDS OVERLAY',MAP+[('Lakes by origin and wetlands (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_lw_sheet/bg.png')
build('Eurth_Lakes_Wetlands_Map_IGS.psd',(4800,3400),'layers_lw_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Largest lakes','table1'),('Table 2 - Lakes and wetlands by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - WETLAND SHARE, PEAT CARBON, LAKES BY ORIGIN',[('Small maps','smallmaps')],True,False),
  ('MAP A - LAKES AND WETLANDS',MAP+[('Ocean','landtint'),('Map frame and graticule','frame'),('Lakes and wetlands','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('frac','Wetland_Share','Share of land under lakes and wetlands (70%)'),('peat','Peatland_Carbon','Carbon in the peatlands (70%)'),('origin','Lake_Origin','Lakes by origin (90%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_lw_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
