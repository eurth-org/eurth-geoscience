exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
from psd_tools import PSDImage
MAP=[('Plate names','platenames'),('Geothermal areas (G1–G10)','geothermal'),('Hotspots','hotspots'),
     ('Plate boundaries','boundaries'),('Heat-flow isolines','isolines'),('Coastlines','coast')]
build('Eurth_Heat_Flow_Overlay.psd',(8000,4000),'layers_hf_overlay',[('HEAT FLOW OVERLAY',MAP+[('Heat flow (mW/m2)','heat')],True,True)])
p=PSDImage.open('Eurth_Heat_Flow_Overlay.psd')
for l in p.descendants():
    if l.name=='Heat flow (mW/m2)': l.opacity=140
p.save('Eurth_Heat_Flow_Overlay.psd')
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_hf_sheet/bg.png')
build('Eurth_Heat_Flow_Map_IGS.psd',(4800,3400),'layers_hf_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Heat flow by plate','table1'),('Table 2 - Geothermal areas','table2'),
                   ('Heat-flow provinces text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - HEAT FLOW',MAP+[('Map frame and graticule','frame'),('Land tint','landtint'),('Heat flow (mW/m2)','heat')],True,True),
  ('Background','bg')])
