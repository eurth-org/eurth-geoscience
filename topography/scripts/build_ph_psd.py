exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Province numbers and section letters','labels'),('Division boundaries','divisions'),('Province boundaries','provinces'),('Section boundaries','sections'),('Coastlines','coast')]
build('Eurth_Physiographic_Provinces_Overlay.psd',(8000,4000),'layers_ph_overlay',[('PHYSIOGRAPHIC PROVINCES OVERLAY',MAP+[('Provinces by kind (60%)','heat')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_ph_sheet/bg.png')
build('Eurth_Physiographic_Provinces_Map_IGS.psd',(4800,3400),'layers_ph_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('List of divisions, provinces and sections','table1'),('Scale bar','scalebar')],True,False),
  ('MAP - PHYSIOGRAPHIC DIVISIONS, PROVINCES AND SECTIONS',MAP+[('Ocean','sea'),('Map frame and graticule','frame'),('Provinces by kind (shaded relief)','heat')],True,True),
  ('Background','bg')])
