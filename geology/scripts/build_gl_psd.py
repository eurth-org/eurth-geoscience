exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Glacial landforms (ice limit, moraines, drumlins, eskers, lake names)','landforms'),('Coastlines','coast')]
build('Eurth_Permafrost_Glacial_Overlay.psd',(8000,4000),'layers_gl_overlay',[('PERMAFROST AND GLACIAL GEOLOGY OVERLAY',MAP+[('Permafrost, subsea permafrost, glaciers, glacial lakes','heat')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_gl_sheet/bg.png')
build('Eurth_Permafrost_Glacial_Map_IGS.psd',(4800,3400),'layers_gl_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Ice sheets of the last glacial maximum','table1'),('Table 2 - Permafrost by nation','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - ICE SHEETS, GROUND ICE, ACTIVE LAYER',[('Small maps','smallmaps')],True,False),
  ('MAP A - PERMAFROST AND GLACIAL GEOLOGY',MAP+[('Map frame and graticule','frame'),('Permafrost, glaciers, lakes','heat'),('Relief and ocean','landtint')],True,True),
  ('Background','bg')])
for key,name,title in (('lgm_thk','LGM_Ice_Thickness','Ice thickness at the glacial maximum (70%)'),('ground_ice','Ground_Ice','Ground-ice content (70%)'),('active_layer','Active_Layer','Active-layer thickness (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_gl_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
