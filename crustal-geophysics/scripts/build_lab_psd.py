exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Hotspots and deepest roots','hotspots'),('Plate boundaries','boundaries'),('LAB depth contours (50 km) and cratonic edge','isolines'),('Coastlines','coast')]
build('Eurth_Lithospheric_Thickness_Overlay.psd',(8000,4000),'layers_lab_overlay',[('LITHOSPHERIC THICKNESS OVERLAY',MAP+[('Lithospheric thickness (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_lab_sheet/bg.png')
build('Eurth_Lithospheric_Thickness_Map_IGS.psd',(4800,3400),'layers_lab_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Thickness by province','table1'),('Table 2 - Deepest roots','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - MANTLE LID, ELASTIC THICKNESS, TEMPERATURE AT 100 KM',[('Small maps','smallmaps')],True,False),
  ('MAP A - LITHOSPHERIC THICKNESS',MAP+[('Relief (land, 28%)','landtint'),('Map frame and graticule','frame'),('Lithospheric thickness','heat')],True,True),
  ('Background','bg')])
for key,name,title in (('mantle','Lithospheric_Mantle','Lithospheric mantle thickness (70%)'),('te','Elastic_Thickness','Effective elastic thickness (70%)'),('t100','Temperature_100km','Temperature at 100 km depth (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_lab_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
