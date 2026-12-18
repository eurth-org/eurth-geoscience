exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Aquifer system labels (Table 1)','labels'),('Springs and seawater intrusion','fields'),
     ('Plate boundaries','boundaries'),('Brackish groundwater and aquifer-system boundaries','plays'),('Coastlines','coast')]
build('Eurth_Hydrogeology_Overlay.psd',(8000,4000),'layers_hydro_overlay',[('HYDROGEOLOGY OVERLAY',MAP+[('Aquifer classes (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_hydro_sheet/bg.png')
build('Eurth_Hydrogeology_Map_IGS.psd',(4800,3400),'layers_hydro_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Major aquifer systems','table1'),('Table 2 - Groundwater by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - HYDROGEOLOGY',MAP+[('Relief (land, 22%)','landtint'),('Map frame and graticule','frame'),('Aquifer classes (IAH/UNESCO)','heat')],True,True),
  ('Background','bg')])
