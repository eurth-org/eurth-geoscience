exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Reference coastal cities','cities'),('2025 Kagerou tsunami source','historical'),('Tsunami sources','sources'),('Plate boundaries','boundaries'),
     ('Coastlines','coast'),('Coastal run-up','runup'),('Offshore isolines','isolines')]
build('Eurth_Tsunami_Hazard_Overlay.psd',(8000,4000),'layers_tsu_overlay',[('TSUNAMI HAZARD OVERLAY',MAP+[('Offshore wave height (60%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_tsu_sheet/bg.png')
build('Eurth_Tsunami_Hazard_Map_IGS.psd',(4800,3400),'layers_tsu_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Tsunami sources','table1'),('Table 2 - Coastal cities','table2'),
                   ('Tsunami provinces text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - TSUNAMI HAZARD',MAP+[('Map frame and graticule','frame'),('Land','landtint'),('Offshore wave height','heat')],True,True),
  ('Background','bg')])
