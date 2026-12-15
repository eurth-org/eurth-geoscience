exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Plate boundaries','boundaries'),('Thickness contours (1, 5, 10 km)','isolines'),('Coastlines','coast')]
build('Eurth_Sediment_Thickness_Overlay.psd',(8000,4000),'layers_sed_overlay',[('SEDIMENT THICKNESS OVERLAY',MAP+[('Sediment thickness (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_sed_sheet/bg.png')
build('Eurth_Sediment_Thickness_Map_IGS.psd',(4800,3400),'layers_sed_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Sediment by setting','table1'),('Table 2 - Thickest sediment','table2'),
                   ('Where sediment gathers text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - SEDIMENT THICKNESS',MAP+[('Relief (land, 28%)','landtint'),('Map frame and graticule','frame'),('Sediment thickness','heat')],True,True),
  ('Background','bg')])
