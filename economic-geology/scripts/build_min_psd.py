exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Table 1 deposit numbers','numbers'),('World-class deposit labels','labels'),('Mineral deposits','deposits'),
     ('Marine deposits (sulphides, crusts)','marinedep'),('Plate boundaries','boundaries'),('Coastlines','coast'),
     ('Polymetallic nodule fields','marine')]
build('Eurth_Mineral_Resources_Overlay.psd',(8000,4000),'layers_min_overlay',[('MINERAL RESOURCES OVERLAY',MAP+[('Metallogenic provinces (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_min_sheet/bg.png')
build('Eurth_Mineral_Resources_Map_IGS.psd',(4800,3400),'layers_min_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Commodity symbols','commodities'),('Table 1 - Selected world-class deposits','table1'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - MINERAL RESOURCES',MAP+[('Relief (land, 30%)','landtint'),('Map frame and graticule','frame'),('Metallogenic provinces','heat')],True,True),
  ('Background','bg')])
