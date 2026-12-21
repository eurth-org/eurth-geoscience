exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Cities in table 1','cities'),('Active faults (SIM 2026-17b)','faults'),('Coastlines','coast')]
build('Eurth_Landslide_Susceptibility_Overlay.psd',(8000,4000),'layers_gf_overlay',[('LANDSLIDE SUSCEPTIBILITY OVERLAY',MAP+[('Landslide susceptibility (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_gf_sheet/bg.png')
build('Eurth_Ground_Failure_Map_IGS.psd',(4800,3400),'layers_gf_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Cities with the fastest subsidence','table1'),('Table 2 - Nations most exposed','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - EARTHQUAKE LANDSLIDES, SUBSIDENCE, LIQUEFACTION',[('Small maps','smallmaps')],True,False),
  ('MAP A - LANDSLIDE SUSCEPTIBILITY',MAP+[('Map frame and graticule','frame'),('Relief and ocean','landtint'),('Landslide susceptibility','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('eq_landslide','Earthquake_Landslides','Earthquake-triggered landslides (70%)'),('subsidence','Subsidence','Land subsidence (70%)'),('liquefaction','Liquefaction','Liquefaction (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_gf_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
