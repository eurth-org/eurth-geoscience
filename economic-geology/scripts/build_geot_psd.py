exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Field labels (Table 1)','labels'),('Geothermal fields and surface manifestations','fields'),
     ('Plate boundaries','boundaries'),('Resource areas (aquifers, EGS, geopressured)','plays'),('Coastlines','coast')]
build('Eurth_Geothermal_Overlay.psd',(8000,4000),'layers_geot_overlay',[('GEOTHERMAL RESOURCES OVERLAY',MAP+[('Temperature at 3 km (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_geot_sheet/bg.png')
build('Eurth_Geothermal_Map_IGS.psd',(4800,3400),'layers_geot_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Largest geothermal fields','table1'),('Table 2 - Geothermal power by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - GEOTHERMAL RESOURCES',MAP+[('Relief (land, 22%)','landtint'),('Map frame and graticule','frame'),('Temperature at 3 km','heat')],True,True),
  ('Background','bg')])
