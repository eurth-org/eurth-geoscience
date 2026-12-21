exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Volcano numbers (table 1)','numbers'),('Volcanoes by threat level','volcanoes'),('Pyroclastic-flow zones and lahar paths','zones'),('Plate boundaries','boundaries'),('Coastlines','coast')]
build('Eurth_Volcanic_Hazard_Overlay.psd',(8000,4000),'layers_vh_overlay',[('VOLCANIC HAZARD OVERLAY',MAP+[('Annual probability of 1 cm of ash (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_vh_sheet/bg.png')
build('Eurth_Volcanic_Hazard_Map_IGS.psd',(4800,3400),'layers_vh_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Volcanoes with a very high threat','table1'),('Table 2 - Air routes exposed to ash','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - ASH ALOFT AND AIR ROUTES, HAZARD ZONES OF TWO VOLCANOES',[('Small maps','smallmaps')],True,False),
  ('MAP A - THREAT RANKING AND ASHFALL',MAP+[('Map frame and graticule','frame'),('Relief and ocean wash','landtint'),('Annual probability of 1 cm of ash','heat')],True,True),
  ('Background','bg')])
build('Eurth_Volcanic_Ash_Aviation_Overlay.psd',(8000,4000),'layers_vh_aloft',[('VOLCANIC ASH AND AIR ROUTES OVERLAY',[('Air routes (red: 0.1 day a year or more)','routes'),('Days a year with ash at cruise altitude (70%)','heat_overlay')],True,True)])
