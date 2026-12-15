exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Volcanoes','volcanoes'),('Province numbers','numbers'),('Plate boundaries and major faults','boundaries'),('Coastlines','coast'),('Province boundaries','contacts')]
build('Eurth_Geologic_Provinces_Overlay.psd',(8000,4000),'layers_prov_overlay',[('GEOLOGIC PROVINCES OVERLAY',[x for x in MAP if x[1]!='coast']+[('Geologic provinces (70%)','units_70')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_prov_sheet/bg.png')
build('Eurth_Geologic_Provinces_Map_IGS.psd',(4800,3400),'layers_prov_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Map units by area','table1'),('Table 2 - Geologic time scale','table2'),
                   ('Geologic provinces text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - GEOLOGIC PROVINCES',MAP+[('Map frame and graticule','frame'),('Geologic provinces','units')],True,True),
  ('Background','bg')])
