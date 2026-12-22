exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Edges of the urban areas','isolines'),('Coastlines','coast')]
build('Eurth_Land_Cover_Overlay.psd',(8000,4000),'layers_lc_overlay',[('LAND COVER OVERLAY',MAP+[('Land cover and land use (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_lc_sheet/bg.png')
build('Eurth_Land_Cover_Map_IGS.psd',(4800,3400),'layers_lc_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Land cover of Eurth','table1'),('Table 2 - Farmland and forest by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - POPULATION, HUMAN FOOTPRINT, FOREST COVER',[('Small maps','smallmaps')],True,False),
  ('MAP A - LAND COVER AND LAND USE',MAP+[('Ocean','landtint'),('Map frame and graticule','frame'),('Land cover','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('dens','Population_Density','Population density (70%)'),('foot','Human_Footprint','Human footprint (70%)'),('tree','Forest_Cover','Forest cover (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_lc_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
