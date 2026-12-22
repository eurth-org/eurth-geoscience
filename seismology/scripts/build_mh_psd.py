exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Most exposed cities','names'),('Multi-hazard hotspots','isolines'),('Coastlines','coast')]
build('Eurth_Multihazard_Overlay.psd',(8000,4000),'layers_mh_overlay',[('MULTI-HAZARD OVERLAY',MAP+[('Multi-hazard index (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_mh_sheet/bg.png')
build('Eurth_Multihazard_Map_IGS.psd',(4800,3400),'layers_mh_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Most exposed cities','table1'),('Table 2 - People at risk by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - NUMBER OF HAZARDS, MAIN HAZARD, PEOPLE EXPOSED',[('Small maps','smallmaps')],True,False),
  ('MAP A - MULTI-HAZARD INDEX',MAP+[('Ocean','landtint'),('Map frame and graticule','frame'),('Multi-hazard index','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('nhigh','Number_Of_Hazards','Number of high hazards (70%)'),('dominant','Main_Hazard','Main hazard (70%)'),('exposed','People_Exposed','People exposed (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_mh_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
