exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Plate boundaries','boundaries'),('Moho depth contours (10 km)','isolines'),('Coastlines','coast')]
build('Eurth_Crustal_Thickness_Overlay.psd',(8000,4000),'layers_moho_overlay',[('CRUSTAL THICKNESS OVERLAY',MAP+[('Crustal thickness (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_moho_sheet/bg.png')
build('Eurth_Crustal_Thickness_Map_IGS.psd',(4800,3400),'layers_moho_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Crustal thickness by province','table1'),('Table 2 - Thickest crust','table2'),
                   ('The crust of Eurth text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - CRUSTAL THICKNESS',MAP+[('Relief (land, 28%)','landtint'),('Map frame and graticule','frame'),('Crustal thickness','heat')],True,True),
  ('Background','bg')])
