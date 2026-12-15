exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Plate boundaries','boundaries'),('Anomaly contours (±100 mGal)','isolines'),('Coastlines','coast')]
build('Eurth_Gravity_Anomaly_Overlay.psd',(8000,4000),'layers_grav_overlay',[('GRAVITY ANOMALY OVERLAY',MAP+[('Free-air gravity anomaly (70%)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_grav_sheet/bg.png')
build('Eurth_Gravity_Anomaly_Map_IGS.psd',(4800,3400),'layers_grav_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation','explanation'),
                   ('Table 1 - Anomaly by feature','table1'),('Table 2 - Strongest anomalies','table2'),
                   ('Reading the anomalies text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - GRAVITY ANOMALIES',MAP+[('Relief (land, 28%)','landtint'),('Map frame and graticule','frame'),('Free-air gravity anomaly','heat')],True,True),
  ('Background','bg')])
