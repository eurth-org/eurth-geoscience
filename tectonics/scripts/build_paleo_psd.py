exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Lines of the later break-up, palaeo-equator, names','names'),('Edge of the shallow seas','isolines'),('Coastlines','coast')]
build('Eurth_Palaeogeography_Overlay.psd',(8000,4000),'layers_paleo_overlay',[('PALAEOGEOGRAPHY 200 MA OVERLAY',MAP+[('Palaeogeography 200 Ma (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_paleo_sheet/bg.png')
build('Eurth_Palaeogeography_Map_IGS.psd',(4800,3400),'layers_paleo_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Break-up of the supercontinent','table1'),('Table 2 - Palaeolatitude','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - 300, 100 AND 50 MILLION YEARS AGO',[('Small maps','smallmaps')],True,False),
  ('MAP A - 200 MILLION YEARS AGO',MAP+[('Map frame and graticule','frame'),('Palaeogeography','heat')],True,True),
  ('Background','bg')])
for t,title in ((300,'Palaeogeography 300 Ma (70%)'),(100,'Palaeogeography 100 Ma (70%)'),(50,'Palaeogeography 50 Ma (70%)')):
    build(f'Eurth_Palaeogeography_{t}Ma_Overlay.psd',(8000,4000),f'layers_paleo_{t}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
