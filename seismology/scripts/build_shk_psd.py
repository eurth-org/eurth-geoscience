exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('National capitals (table 1)','capitals'),('Plate boundaries','boundaries'),('PGA isolines','isolines'),('Coastlines','coast')]
build('Eurth_Expected_Shaking_Overlay.psd',(8000,4000),'layers_shk_overlay',[('EXPECTED SHAKING OVERLAY - PGA 2% IN 50 YEARS',MAP+[('PGA, 2% in 50 years (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_shk_sheet/bg.png')
build('Eurth_Expected_Shaking_Map_IGS.psd',(4800,3400),'layers_shk_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - National capitals','table1'),('Table 2 - Nations most exposed','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - PGA 10%, SA 0.2 s AND SA 1.0 s',[('Small maps','smallmaps')],True,False),
  ('MAP A - PGA, 2% IN 50 YEARS',MAP+[('Map frame and graticule','frame'),('Relief and ocean wash','landtint'),('Peak ground acceleration','heat')],True,True),
  ('Background','bg')])
# maps B, C, D as overlays of their own
for key,name,title in (('pga475','PGA475','PGA, 10% in 50 years (70%)'),('sa02_2475','SA02','SA 0.2 s, 2% in 50 years (70%)'),('sa10_2475','SA10','SA 1.0 s, 2% in 50 years (70%)')):
    build(f'Eurth_Expected_Shaking_{name}_Overlay.psd',(8000,4000),f'layers_shk_{key}',[(f'EXPECTED SHAKING OVERLAY - {title[:-6].upper()}',[(title,'heat_overlay')],True,True)])
