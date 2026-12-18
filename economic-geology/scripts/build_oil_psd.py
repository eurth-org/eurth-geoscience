exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Benchmark crude pricing points','benchmarks'),('Field labels (Table 1)','labels'),('Giant oil and gas fields','fields'),
     ('Plate boundaries','boundaries'),('Basin outlines and unconventional plays','plays'),('Coastlines','coast')]
build('Eurth_Oil_Gas_Overlay.psd',(8000,4000),'layers_oil_overlay',[('OIL AND GAS OVERLAY',MAP+[('Petroleum basins (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_oil_sheet/bg.png')
build('Eurth_Oil_Gas_Map_IGS.psd',(4800,3400),'layers_oil_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block and Table 3 - Benchmark crudes','title'),('Explanation','explanation'),
                   ('Table 1 - Largest fields','table1'),('Table 2 - Reserves by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - OIL AND GAS',MAP+[('Relief (land, 22%)','landtint'),('Map frame and graticule','frame'),('Petroleum basins','heat')],True,True),
  ('Background','bg')])
