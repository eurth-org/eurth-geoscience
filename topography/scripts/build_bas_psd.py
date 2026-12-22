exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('River names and basin numbers','names'),('Drainage divides and rivers by discharge','isolines'),('Coastlines','coast')]
build('Eurth_River_Basins_Overlay.psd',(8000,4000),'layers_bas_overlay',[('RIVER BASINS OVERLAY',MAP+[('Major river basins, endorheic drainage (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_bas_sheet/bg.png')
build('Eurth_River_Basins_Map_IGS.psd',(4800,3400),'layers_bas_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Largest rivers by discharge','table1'),('Table 2 - River water to each ocean','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - RUNOFF, RIVER REGIMES, OCEAN DRAINAGE',[('Small maps','smallmaps')],True,False),
  ('MAP A - RIVER BASINS AND DISCHARGE',MAP+[('Ocean','landtint'),('Map frame and graticule','frame'),('River basins','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('runoff','Runoff','Mean annual runoff (70%)'),('regime','River_Regimes','River regimes (70%)'),('drain','Ocean_Drainage','Ocean drainage (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_bas_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
