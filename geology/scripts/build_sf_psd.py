exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Main caves (table 1)','caves'),('Coastlines','coast')]
build('Eurth_Surficial_Geology_Overlay.psd',(8000,4000),'layers_sf_overlay',[('SURFICIAL GEOLOGY OVERLAY',MAP+[('Surficial materials (70%)','heat')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_sf_sheet/bg.png')
build('Eurth_Surficial_Geology_Map_IGS.psd',(4800,3400),'layers_sf_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Main caves','table1'),('Table 2 - Surficial materials of the land','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - KARST AND CAVES, DEPTH TO BEDROCK, QUATERNARY THICKNESS',[('Small maps','smallmaps')],True,False),
  ('MAP A - SURFICIAL MATERIALS',MAP+[('Map frame and graticule','frame'),('Relief and ocean','landtint'),('Surficial materials','heat')],True,True),
  ('Background','bg')])
build('Eurth_Karst_Caves_Overlay.psd',(8000,4000),'layers_sf_karst',[('KARST AND CAVES OVERLAY',[('Main caves','caves'),('Karst (75%)','heat_overlay')],True,True)])
for key,name,title in (('depth_bedrock','Depth_To_Bedrock','Depth to bedrock (70%)'),('quat','Quaternary_Thickness','Thickness of the Quaternary deposits (70%)')):
    build(f'Eurth_{name}_Overlay.psd',(8000,4000),f'layers_sf_{key}',[(f'{title[:-6].upper()} OVERLAY',[(title,'heat_overlay')],True,True)])
