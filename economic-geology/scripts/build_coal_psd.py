exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Coal basin labels (Table 1)','labels'),('Uranium and thorium deposits','fields'),
     ('Plate boundaries','boundaries'),('Basin outlines and peatlands','plays'),('Coastlines','coast')]
build('Eurth_Coal_Uranium_Overlay.psd',(8000,4000),'layers_coal_overlay',[('COAL, URANIUM AND THORIUM OVERLAY',MAP+[('Coal basins by rank (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_coal_sheet/bg.png')
build('Eurth_Coal_Uranium_Map_IGS.psd',(4800,3400),'layers_coal_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Largest coal basins','table1'),('Table 2 - Coal, uranium and thorium by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - COAL, URANIUM AND THORIUM',MAP+[('Relief (land, 22%)','landtint'),('Map frame and graticule','frame'),('Coal basins by rank','heat')],True,True),
  ('Background','bg')])
