exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Numbers of the largest reaches','names'),('Rivers and hydropower reaches','isolines'),('Coastlines','coast')]
build('Eurth_Hydropower_Overlay.psd',(8000,4000),'layers_hp_overlay',[('HYDROPOWER OVERLAY',MAP+[('Gross hydropower potential (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_hp_sheet/bg.png')
build('Eurth_Hydropower_Map_IGS.psd',(4800,3400),'layers_hp_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Largest hydropower reaches','table1'),('Table 2 - Potential by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - BASINS, PUMPED STORAGE, REGIME',[('Small maps','smallmaps')],True,False),
  ('MAP A - GROSS HYDROPOWER POTENTIAL',MAP+[('Ocean','landtint'),('Map frame and graticule','frame'),('Gross potential','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('basins','Hydropower_Basins','Technical potential by basin (70%)'),('pumped','Pumped_Storage','Pumped-storage terrain (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_hp_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
