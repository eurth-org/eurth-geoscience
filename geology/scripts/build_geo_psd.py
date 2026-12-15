exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Volcanoes','volcanoes'),('Map unit labels','unitlabels'),('Plate boundaries and major faults','boundaries'),('Coastlines','coast'),('Geologic contacts','contacts')]
build('Eurth_Geologic_Overlay.psd',(8000,4000),'layers_geo_overlay',[('GEOLOGIC OVERLAY',[x for x in MAP if x[1]!='coast']+[('Geologic map units (70%)','units_70')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_geo_sheet/bg.png')
build('Eurth_Geologic_Map_IGS.psd',(4800,3400),'layers_geo_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Map units by area','table1'),('Table 2 - Geologic time scale','table2'),
                   ('Geologic provinces text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - GEOLOGY',MAP+[('Map frame and graticule','frame'),('Geologic map units','units')],True,True),
  ('Background','bg')])
