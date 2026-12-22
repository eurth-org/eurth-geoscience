exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Basin numbers','names'),('Saline groundwater, rivers, transboundary aquifers','isolines'),('Coastlines','coast')]
build('Eurth_Groundwater_Resources_Overlay.psd',(8000,4000),'layers_gw_overlay',[('GROUNDWATER RESOURCES OVERLAY',MAP+[('Hydrogeological settings and recharge (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_gw_sheet/bg.png')
build('Eurth_Groundwater_Resources_Map_IGS_IOAA.psd',(4800,3400),'layers_gw_sheet',[
  ('SHEET LAYOUT',[('Header','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Major groundwater basins','table1'),('Table 2 - Renewable groundwater by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - RECHARGE, PER PERSON, TRANSBOUNDARY AQUIFERS',[('Small maps','smallmaps')],True,False),
  ('MAP A - GROUNDWATER RESOURCES',MAP+[('Ocean','landtint'),('Map frame and graticule','frame'),('Hydrogeological settings and recharge','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('rech','Groundwater_Recharge','Groundwater recharge (70%)'),('percap','Groundwater_Per_Person','Renewable groundwater per person (70%)'),('trans','Transboundary_Aquifers','Transboundary aquifer systems (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_gw_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
