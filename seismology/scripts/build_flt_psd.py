exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
build('Eurth_Faults_Overlay.psd',(8000,4000),'layers_flt_overlay',[('QUATERNARY FAULTS OVERLAY',[('Fault numbers (table 1)','faultnums'),('Quaternary faults and folds','faults'),('Plate boundaries','boundaries')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_flt_sheet/bg.png')
build('Eurth_Faults_Site_Conditions_Map_IGS.psd',(4800,3400),'layers_flt_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Major active faults','table1'),('Table 2 - Shaking at the surface in capitals','table2'),('Scale bar','scalebar')],True,False),
  ('MAPS B, C, D - Vs30, SITE AMPLIFICATION, SURFACE PGA',[('Small maps','smallmaps')],True,False),
  ('MAP A - QUATERNARY FAULTS AND FOLDS',[('Plate names','platenames'),('Fault numbers (table 1)','faultnums'),('Quaternary faults and folds','faults'),
     ('Plate boundaries','boundaries'),('Coastlines','coast'),('Map frame and graticule','frame'),('Relief','relief')],True,True),
  ('Background','bg')])
for key,name,title in (('vs30','Vs30','Vs30 site classes (70%)'),('fpga','Amplification','Site amplification F_PGA (70%)'),('surf','Surface_PGA','PGA at the surface, 2% in 50 years (70%)')):
    build(f'Eurth_Site_{name}_Overlay.psd',(8000,4000),f'layers_flt_{key}',[(f'SITE CONDITIONS OVERLAY - {title[:-6].upper()}',[(title,'heat_overlay')],True,True)])
