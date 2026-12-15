exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
from psd_tools import PSDImage
MAP=[('Plate names','platenames'),('Reference cities (table 2)','cities'),('2025 Kagerou eurthquake','historical'),('Earthquake epicentres','epicentres'),
     ('Plate boundaries','boundaries'),('PGA isolines','isolines'),('Coastlines','coast')]
build('Eurth_Seismic_Hazard_Overlay.psd',(8000,4000),'layers_sz_overlay',[('SEISMIC HAZARD OVERLAY',MAP+[('Seismic hazard PGA (60%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_sz_sheet/bg.png')
build('Eurth_Seismic_Hazard_Map_IGS.psd',(4800,3400),'layers_sz_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Seismic source zones','table1'),('Table 2 - Reference cities','table2'),
                   ('Seismic provinces text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - SEISMICITY AND HAZARD',MAP+[('Map frame and graticule','frame'),('Ocean wash','landtint'),('Seismic hazard PGA','heat')],True,True),
  ('Background','bg')])
