"""Layered PSD files of the IOAA plates (sheet 4800 x 3400 and overlays 8000 x 4000), from the layer PNGs
written by ioaa_p1a_map.py and ioaa_p1b_map.py through ioaa_layers.export()."""
import os
from PIL import Image
exec(open('build_psd.py' if os.path.exists('build_psd.py') else '../build_psd.py').read().split("BOUNDS=[")[0])
PLATES = {'1a': ('Plate_1a_Temperature_Annual', ('ANNUAL MEAN TEMPERATURE', 'ANNUAL RANGE'),
                 (('ann', 'Annual mean'), ('range', 'Annual range'))),
          '1b': ('Plate_1b_Temperature_Jan_Jul', ('JANUARY MEAN TEMPERATURE', 'JULY MEAN TEMPERATURE'),
                 (('jan', 'January'), ('jul', 'July'))),
          '1c': ('Plate_1c_Temperature_Extremes', ('MEAN DAILY MAXIMUM, WARMEST MONTH', 'MEAN DAILY MINIMUM, COLDEST MONTH'),
                 (('tmax', 'Mean daily maximum'), ('tmin', 'Mean daily minimum')))}
def panel(P, title, vis_open, line='Isotherms'):
    return (title, [('Isotherm labels' if line == 'Isotherms' else 'Range labels', P+'labels'), (line, P+'iso'), ('Coastlines', P+'coast'),
                    ('Graticule', P+'grid'), ('Map frame and coordinates', P+'frame'), ('Colour fill', P+'fill')], True, vis_open)
for k, (name, (ta, tb), ovs) in PLATES.items():
    d = f'layers_ioaa{k}_sheet'
    if not os.path.isdir(d): continue
    Image.new('RGBA', (4800, 3400), (255, 255, 255, 255)).save(f'{d}/bg.png')
    build(f'IOAA_{name}_Map.psd', (4800, 3400), d, [
        ('SHEET LAYOUT', [('Header (IOAA)', 'header'), ('Footer', 'footer'), ('Title block', 'title'),
                          ('D. Planetary values', 'table'), ('C. Temperature by latitude', 'profile'),
                          ('Panel titles and colour bars', 'legend'), ('Other', 'misc')], True, False),
        panel('A_', 'MAP A - ' + ta, True), panel('B_', 'MAP B - ' + tb, False, 'Lines of equal range' if k == '1a' else 'Isotherms'),
        ('Background', 'bg')])
    for key, lab in ovs:
        build(f'IOAA_{name}_{key.capitalize()}_Overlay.psd', (8000, 4000), f'layers_ioaa{k}_{key}_overlay', [
            (f'{lab.upper()} OVERLAY', [('Isotherm labels', 'labels'), ('Bold isotherm', 'bold'), ('Isotherms', 'iso'),
                                         ('Colour fill (70%)', 'fill')], True, True)])
