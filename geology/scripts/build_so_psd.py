exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Soil boundaries','boundaries'),('Coastlines','coast')]
build('Eurth_Soils_Overlay.psd',(8000,4000),'layers_so_overlay',[('SOIL ORDERS OVERLAY',MAP+[('Soil orders (USDA Soil Taxonomy)','heat')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_so_sheet/bg.png')
build('Eurth_Soils_Map_IGS.psd',(4800,3400),'layers_so_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Soil orders','table1'),('Table 2 - Farmland by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - SUITABILITY, ORGANIC CARBON, MOISTURE REGIMES',[('Small maps','smallmaps')],True,False),
  ('MAP A - SOIL ORDERS',MAP+[('Map frame and graticule','frame'),('Soil orders','heat'),('Relief and ocean','landtint')],True,True),
  ('Background','bg')])
for key,name,title in (('suit','Agricultural_Suitability','Agricultural suitability (70%)'),('soc','Soil_Carbon','Soil organic carbon (70%)'),('moisture','Soil_Moisture_Regimes','Soil moisture regimes (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_so_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
