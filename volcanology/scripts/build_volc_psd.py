exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),
     ('VOLCANOES',[('Hotspots (HS1–HS9)','hotspots'),('Extinct Bermuda-type volcano (BT1)','extinct'),
                   ('Arc volcanoes','V_arc'),('Arc calderas','V_caldera'),('Rift volcanoes','V_rift'),
                   ('Leaky-transform volcanoes','V_leaky'),('Late-stage plateau shields','V_plateau'),('Intraplate volcano (IP1, Mt Larun)','V_intraplate')],True,True),
     ('Hotspot tracks','tracks'),
     ('VOLCANIC PROVINCES',[('Oceanic plateau LIP1','lip'),('Mid-plate seafloor swell','swell')],True,False),
     ('Intraplate rifts','irift'),
     ('Spreading-ridge volcanism','ridges'),
     ('Tectonic context','tectonics'),
     ('Volcanic activity density (glow)','glow')]
build('Eurth_Volcanic_Overlay.psd',(8000,4000),'layers_volc_overlay',[('VOLCANIC OVERLAY',MAP,True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_volc_sheet/bg.png')
build('Eurth_Volcanic_Activity_Map_IGS.psd',(4800,3400),'layers_volc_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Active hotspots','table1'),('Table 2 - Volcano census','table2'),
                   ('Volcanic settings text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - VOLCANISM',MAP,True,True),
  ('Map frame and graticule','frame'),
  ('Base map (relief)','base'),
  ('Background','bg')])
