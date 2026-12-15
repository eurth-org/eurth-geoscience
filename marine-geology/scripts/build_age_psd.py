exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Plate boundaries','boundaries'),('Isochrons (20 Myr)','isolines'),('Coastlines','coast')]
build('Eurth_Ocean_Floor_Age_Overlay.psd',(8000,4000),'layers_age_overlay',[('OCEAN FLOOR AGE OVERLAY',MAP+[('Ocean floor age (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_age_sheet/bg.png')
build('Eurth_Ocean_Floor_Age_Map_IGS.psd',(4800,3400),'layers_age_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Spreading ridges','table1'),('Table 2 - Oceanic crust by plate','table2'),
                   ('Ocean-floor provinces text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - OCEAN FLOOR AGE',MAP+[('Land and continental crust','landtint'),('Map frame and graticule','frame'),('Ocean floor age','heat')],True,True),
  ('Background','bg')])
