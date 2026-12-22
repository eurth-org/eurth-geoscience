exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Names of undersea features and oceans','names'),('Ridges, trenches, fracture zones, seamounts','features'),('Depth contours (200 m, every 1 000 m)','isolines'),('Coastlines','coast')]
build('Eurth_Bathymetry_Overlay.psd',(8000,4000),'layers_bathy_overlay',[('BATHYMETRY OVERLAY',MAP+[('Bathymetry (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_bathy_sheet/bg.png')
build('Eurth_Bathymetry_Map_IGS.psd',(4800,3400),'layers_bathy_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Deepest trenches','table1'),('Table 2 - Oceans','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - GEOMORPHIC PROVINCES, GRADIENT, RESIDUAL DEPTH',[('Small maps','smallmaps')],True,False),
  ('MAP A - BATHYMETRY',MAP+[('Land (relief)','landtint'),('Map frame and graticule','frame'),('Bathymetry','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('geo','Seafloor_Provinces','Seafloor geomorphic provinces (70%)'),('grad','Seafloor_Gradient','Seafloor gradient (70%)'),('res','Residual_Depth','Residual depth of the ocean floor (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_bathy_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
