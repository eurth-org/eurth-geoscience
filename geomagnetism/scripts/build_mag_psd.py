exec(open('build_psd.py').read().split("BOUNDS=[")[0])
from PIL import Image
MAP=[('Plate names','platenames'),('Plate boundaries','boundaries'),('Key isochrons (84, 121, 160 Myr)','isolines'),('Coastlines','coast')]
build('Eurth_Magnetic_Anomaly_Overlay.psd',(8000,4000),'layers_mag_overlay',[('MAGNETIC ANOMALY OVERLAY',MAP+[('Magnetic anomaly (70% sea, 25% land)','heat_overlay')],True,True)])
Image.new('RGBA',(4800,3400),(255,255,255,255)).save('layers_mag_sheet/bg.png')
build('Eurth_Magnetic_Anomaly_Map_IGS.psd',(4800,3400),'layers_mag_sheet',[
  ('SHEET LAYOUT',[('Header (IGS)','header'),('Footer','footer'),('Title block','title'),('Explanation and IGPTS','explanation'),
                   ('Table 1 - Polarity time scale','table1'),('Table 2 - Stripe spacing','table2'),
                   ('Magnetic lineations text','notes'),('Scale bar','scalebar')],True,False),
  ('MAIN MAP - MAGNETIC ANOMALIES',MAP+[('Land wash','landtint'),('Map frame and graticule','frame'),('Magnetic anomaly (nT)','heat')],True,True),
  ('Background','bg')])
