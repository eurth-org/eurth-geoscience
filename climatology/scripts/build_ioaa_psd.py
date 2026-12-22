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
PLATES['3a'] = ('Plate_3a_Pressure_ITCZ', ('MEAN SEA-LEVEL PRESSURE, JANUARY', 'MEAN SEA-LEVEL PRESSURE, JULY'),
                 (('jan', 'January'), ('jul', 'July')))
def panel3(P, title, vis_open):
    return (title, [('Centres of action (H, L)', P+'centres'), ('ITCZ', P+'itcz'), ('Isobar labels', P+'labels'), ('Isobars', P+'iso'),
                    ('Coastlines', P+'coast'), ('Graticule', P+'grid'), ('Map frame and coordinates', P+'frame'),
                    ('Ground above 1500 m', P+'mask'), ('Colour fill', P+'fill')], True, vis_open)
PLATES['3b'] = ('Plate_3b_Surface_Winds', ('SURFACE WINDS, JANUARY', 'SURFACE WINDS, JULY'), (('jan', 'January'), ('jul', 'July')))
def panel3b(P, title, vis_open):
    return (title, [('ITCZ', P+'itcz'), ('Streamlines', P+'stream'), ('Coastlines', P+'coast'), ('Graticule', P+'grid'),
                    ('Map frame and coordinates', P+'frame'), ('Mean wind speed', P+'fill')], True, vis_open)
OVL = {'5a': [('Fill (70%)', 'fill')],
       '22_habitats': [('Marine and coastal habitats (70%)', 'fill')],
       '22_bleaching': [('Bleaching heat stress 2026 (70%)', 'fill')],
       '22_species': [('Coral species (70%)', 'fill')],
       '22_productivity': [('Ocean productivity (70%)', 'fill')],
       '22_pressure': [('Human pressure (70%)', 'fill')],
       '21_speed': [('Wind speed at 100 m (70%)', 'fill')],
       '21_power': [('Wind power density (70%)', 'fill')],
       '21_capacity': [('Capacity factor (70%)', 'fill')],
       '21_offshore': [('Offshore wind foundations (70%)', 'fill')],
       '20_danger': [('Fire danger days', 'fill')],
       '20_burned': [('Burned area', 'fill')],
       '19_storms': [('Sandstorm days', 'fill')],
       '19_aod': [('Dust optical depth', 'fill')],
       '16_rise': [('Relative sea-level rise (coast)', 'fill')],
       '16_flood': [('Land under +1 m and below 10 m', 'fill')],
       '16_cvi': [('Coastal vulnerability index', 'fill')],
       '15_m2': [('Amphidromic points', 'amph'), ('Co-tidal lines', 'iso'), ('M2 amplitude', 'fill')],
       '15_range': [('Coastal spring range', 'fill')],
       '14_hdd': [('Heating degree days (70%)', 'fill')],
       '14_cdd': [('Cooling degree days (70%)', 'fill')],
       '14_zones': [('Plant hardiness zones (70%)', 'fill')],
       '12_temperature': [('Temperature anomaly 2026 (60%)', 'fill')],
       '12_precipitation': [('Precipitation 2026 (60%)', 'fill')],
       '11_paleogeography': [('Ice sheets, exposed shelves, pluvial lakes', 'fill')],
       '11_cooling': [('Glacial cooling (60%)', 'fill')],
       '18_ozone': [('Total ozone (60%)', 'fill')],
       '18_uv_january': [('UV index January (60%)', 'fill')],
       '18_uv_july': [('UV index July (60%)', 'fill')],
       '17_kp': [('Auroral oval edges (Kp 2, 5, 7, 9)', 'ovals'), ('Kp for aurora overhead', 'fill')],
       '17_nights': [('Aurora nights', 'fill')],
       '17_grid': [('Power grid risk (70%)', 'fill')],
       '9a_peak_month': [('Peak month (70%)', 'fill')],
       '9a_ingredients_january': [('Ingredients January (70%)', 'fill')],
       '9a_ingredients_july': [('Ingredients July (70%)', 'fill')],
       '9b_environment_january': [('Severe storm environment January (70%)', 'fill')],
       '9b_environment_july': [('Severe storm environment July (70%)', 'fill')],
       '10a_potential_intensity': [('Potential intensity (70%)', 'fill')],
       '10a_shear': [('Vertical wind shear (70%)', 'fill')],
       '10a_strongest': [('Strongest storm in a century (70%)', 'fill')],
       '10b_wind100': [('100-year wind (70%)', 'fill')],
       '11_glacial_biomes': [('Glacial biomes (70%)', 'fill')],
       '11_glacial_permafrost': [('Glacial permafrost (70%)', 'fill')],
       '11_holocene': [('Holocene optimum (70%)', 'fill')],
       '12_oscillation': [('Oriental Oscillation (70%)', 'fill')],
       '14_gdd': [('Growing degree days (70%)', 'fill')],
       '14_frost_free': [('Frost-free season (70%)', 'fill')],
       '15_tide_type': [('Tide type (70%)', 'fill')],
       '15_currents': [('Tidal currents (70%)', 'fill')],
       '15_k1': [('Diurnal tide K1 (70%)', 'fill')],
       '16_land_motion': [('Vertical land motion (70%)', 'fill')],
       '16_waves': [('Waves (70%)', 'fill')],
       '18_extreme_uv': [('Extreme UV days (70%)', 'fill')],
       '19_sources': [('Dust sources (70%)', 'fill')],
       '19_season': [('Sandstorm season (70%)', 'fill')],
       '19_deposition': [('Dust deposition (70%)', 'fill')],
       '20_regime': [('Fire regime (70%)', 'fill')],
       '20_season': [('Fire season (70%)', 'fill')],
       '20_return_interval': [('Fire return interval (70%)', 'fill')],
       '17_gps': [('GPS and radio scintillation (70%)', 'fill')],
       '13_irradiation': [('Irradiation (70%)', 'fill')],
       '13_sunshine': [('Sunshine hours (70%)', 'fill')],
       '13_pvout': [('Photovoltaic output (70%)', 'fill')],
       '10b_hurricanes': [('Hurricane return period', 'fill')],
       '10b_major': [('Major hurricane return period', 'fill')],
       '10b_surge': [('100-year surge and surge zone', 'fill')],
       '10a_genesis': [('Basin names', 'labels'), ('Basins', 'basins'), ('Genesis density (70%)', 'fill')],
       '10a_tracks': [('Tracks (10 years)', 'tracks'), ('Track density (70%)', 'fill')],
       '9b_lightning': [('Lightning (70%)', 'fill')],
       '9b_hail': [('Large hail days (70%)', 'fill')],
       '9b_wind': [('Derecho corridor names', 'labels'), ('Derecho corridors and tracks', 'corr'), ('Damaging wind days (70%)', 'fill')],
       '9a_days': [('Tornado days (70%)', 'fill')],
       '9a_significant': [('Significant tornado days (70%)', 'fill')],
       '9a_alleys': [('Alley names', 'labels'), ('Tornado alleys', 'alleys')],
       '8b_march': [('Ice edge limits (1 in 10, 9 in 10)', 'limits'), ('Median ice edge (15 %)', 'edge'), ('Sea ice concentration', 'fill')],
       '8b_september': [('Ice edge limits (1 in 10, 9 in 10)', 'limits'), ('Median ice edge (15 %)', 'edge'), ('Sea ice concentration', 'fill')],
       '8b_permafrost': [('Permafrost and glaciers (70%)', 'fill')],
       '8b_icebergs': [('Icebergs (70%)', 'fill')],
       '8a_january': [('Snow cover in January (70%)', 'fill')],
       '8a_july': [('Snow cover in July (70%)', 'fill')],
       '8a_days': [('Days with snow on the ground (70%)', 'fill')],
       '8a_depth': [('Mean maximum snow depth (70%)', 'fill')],
       '8a_snowline': [('Snow line (70%)', 'fill')],

       '7b_frequency': [('Severe drought frequency (70%)', 'fill')],
       '7b_balance': [('Water balance (70%)', 'fill')],
       '7a_aridity': [('Aridity classes (70%)', 'fill')],
       '7a_risk': [('Desertification risk (75%)', 'fill')],
       '6_biomes': [('Mangroves', 'mangrove'), ('Biomes (70%)', 'fill')],
       '6_ecoregions': [('Ecoregion names', 'num'), ('Protected areas', 'protected'), ('Coral reefs and kelp', 'marine'), ('Ecoregion boundaries', 'eco')],
       '5b_groups': [('Group boundaries', 'bnd'), ('Main groups (70%)', 'fill')],
       '5b_transitions': [('Transition belts', 'belt')],
       '2c_recharge': [('Recharge (70%)', 'fill')],
       '2c_aquifers': [('System numbers', 'num'), ('System outlines', 'sys'), ('Renewal time (70%)', 'fill')],
       '2b': [('Fill (70%)', 'fill')],
       '2a_precipitation': [('Isohyet labels', 'labels'), ('Isohyets', 'iso'), ('Precipitation (70%)', 'fill')],
       '2a_aridity': [('Aridity classes (70%)', 'fill')],
       '4c_salinity': [('Isohaline labels', 'labels'), ('Isohalines', 'iso'), ('Salinity (70%)', 'fill')],
       '4c_deep': [('Sources of deep water', 'sources'), ('Deep western boundary currents', 'paths'), ('Depth (60%)', 'fill')],
       '4c_fisheries': [('Fishing grounds', 'grounds'), ('Primary production (70%)', 'fill')],
       '4b_currents': [('Gyre centres', 'gyres'), ('Current chart', 'chart'), ('Sverdrup transport (55%)', 'fill')],
       '4b_upwelling': [('Upwelling numbers', 'upwn'), ('Ocean fronts', 'fronts'), ('Equatorial upwelling', 'equ'), ('Coastal upwelling', 'upw')],
       '4a': [('Isotherm labels', 'labels'), ('26.5 °C isotherm', 'bold'), ('Isotherms', 'iso'), ('SST (70%)', 'fill')],
       '4a_anom': [('Current chart', 'chart'), ('SST anomaly (70%)', 'fill')],
       '3c': [('Jet stream axes', 'jets'), ('Streamlines', 'stream'), ('Storm tracks', 'tracks'), ('Wind speed at 250 hPa (60%)', 'fill')],
       '3c_wind100': [('Technical potential areas', 'potential'), ('Wind speed at 100 m (70%)', 'fill')],
       '3b': [('Local winds (numbers)', 'local'), ('Monsoon areas', 'monsoon'), ('ITCZ', 'itcz'), ('Streamlines', 'stream'),
              ('Mean wind speed (60%)', 'fill')],
       '3a': [('Centres of action (H, L)', 'centres'), ('ITCZ', 'itcz'), ('Isobar labels', 'labels'), ('1012 hPa isobar', 'bold'),
              ('Isobars', 'iso'), ('Colour fill (70%)', 'fill')],
       '1x': [('Isotherm labels', 'labels'), ('Bold isotherm', 'bold'), ('Isotherms', 'iso'), ('Colour fill (70%)', 'fill')]}
PLATES['3c'] = ('Plate_3c_Upper_Wind_Energy', ('WINDS AT 250 hPa, JANUARY', 'WINDS AT 250 hPa, JULY'),
                 (('jan', 'January 250 hPa'), ('jul', 'July 250 hPa'), ('wind100', 'Wind at 100 m')))
def panel3c(P, title, vis_open):
    return (title, [('Jet stream axes', P+'jets'), ('Streamlines', P+'stream'), ('Storm tracks', P+'tracks'), ('Isotach labels', P+'labels'),
                    ('Isotachs', P+'iso'), ('Coastlines', P+'coast'), ('Graticule', P+'grid'), ('Map frame and coordinates', P+'frame'),
                    ('Wind speed at 250 hPa', P+'fill')], True, vis_open)
PLATES['4a'] = ('Plate_4a_SST', ('ANNUAL MEAN SST', 'ANOMALY AND CURRENTS'),
                 (('ann', 'Annual SST'), ('feb', 'February SST'), ('aug', 'August SST'), ('anom', 'SST anomaly')))
def panels4a():
    A = ('MAP A - ANNUAL MEAN SST', [('Land', 'A_land'), ('26.5 °C isotherm', 'A_iso265'), ('Isotherm labels', 'A_labels'), ('Isotherms', 'A_iso'),
         ('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'), ('SST', 'A_fill')], True, True)
    B = ('MAP B - ANOMALY AND CURRENTS', [('Current chart', 'B_chart'), ('Coastlines', 'B_coast'), ('Graticule', 'B_grid'),
         ('Map frame and coordinates', 'B_frame'), ('Land', 'B_land'), ('SST anomaly', 'B_fill')], True, False)
    C = [(f'MAP {p} - ' + t, [('Coastlines', f'{p}_coast'), ('Land', f'{p}_land'), ('Sea at the freezing point', f'{p}_ice'),
         ('26.5 °C isotherm', f'{p}_iso265'), ('Isotherms', f'{p}_iso'), ('SST', f'{p}_fill')], True, False) for p, t in (('C', 'FEBRUARY'), ('D', 'AUGUST'))]
    return [A, B] + C
PLATES['4b'] = ('Plate_4b_Currents', ('SURFACE CURRENTS AND GYRES', 'UPWELLING AND OCEAN FRONTS'),
                 (('currents', 'Currents and gyres'), ('upwelling', 'Upwelling and fronts')))
def panels4b():
    A = ('MAP A - SURFACE CURRENTS AND GYRES', [('Gyre centres', 'A_gyres'), ('Current chart', 'A_chart'), ('Coastlines', 'A_coast'),
         ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'), ('Land', 'A_land'), ('Sverdrup transport lines', 'A_iso'),
         ('Sverdrup transport', 'A_fill')], True, True)
    B = ('MAP B - UPWELLING AND OCEAN FRONTS', [('Upwelling numbers', 'B_upwn'), ('Ocean fronts', 'B_fronts'), ('Equatorial upwelling', 'B_equ'),
         ('Coastal upwelling', 'B_upw'), ('Coastlines', 'B_coast'), ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'),
         ('Land', 'B_land'), ('Annual SST (background)', 'B_fill')], True, False)
    return [A, B]
PLATES['4c'] = ('Plate_4c_Deep_Salinity_Fisheries', ('SEA SURFACE SALINITY', 'DEEP CIRCULATION'),
                 (('salinity', 'Salinity'), ('deep', 'Deep circulation'), ('fisheries', 'Fisheries')))
def panels4c():
    A = ('MAP A - SEA SURFACE SALINITY', [('Land', 'A_land'), ('Isohaline labels', 'A_labels'), ('Isohalines', 'A_iso'), ('Coastlines', 'A_coast'),
         ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'), ('Salinity', 'A_fill')], True, True)
    B = ('MAP B - DEEP CIRCULATION', [('Sources of deep water', 'B_sources'), ('Deep western boundary currents', 'B_paths'), ('Coastlines', 'B_coast'),
         ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'), ('Land', 'B_land'), ('Depth', 'B_fill')], True, False)
    return [A, B]
PLATES['2a'] = ('Plate_2a_Precipitation_Annual', ('ANNUAL PRECIPITATION', 'ARIDITY'),
                 (('precipitation', 'Annual precipitation'), ('aridity', 'Aridity')))
def panels2a():
    A = ('MAP A - ANNUAL PRECIPITATION', [('Isohyet labels', 'A_labels'), ('Isohyets', 'A_iso'), ('Coastlines', 'A_coast'), ('Graticule', 'A_grid'),
         ('Map frame and coordinates', 'A_frame'), ('Precipitation', 'A_fill')], True, True)
    B = ('MAP B - ARIDITY', [('Coastlines', 'B_coast'), ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'), ('Aridity classes', 'B_fill')], True, False)
    return [A, B]
PLATES['2b'] = ('Plate_2b_Precipitation_Seasonality', ('SEASONALITY', 'WETTEST MONTH'),
                 (('si', 'Seasonality index'), ('wet', 'Wettest month'), ('jan', 'January precipitation'), ('jul', 'July precipitation')))
def panels2b():
    A = ('MAP A - SEASONALITY OF PRECIPITATION', [('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'),
         ('Seasonality index', 'A_fill')], True, True)
    B = ('MAP B - WETTEST MONTH', [('Coastlines', 'B_coast'), ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'),
         ('No marked rainy season (hatching)', 'B_even'), ('Wettest month', 'B_fill')], True, False)
    C = [(f'MAP {p} - ' + t, [('Coastlines', f'{p}_coast'), ('Precipitation', f'{p}_fill')], True, False) for p, t in (('C', 'JANUARY'), ('D', 'JULY'))]
    return [A, B] + C
PLATES['2c'] = ('Plate_2c_Groundwater_Recharge', ('GROUNDWATER RECHARGE', 'AQUIFER RENEWAL'),
                 (('recharge', 'Groundwater recharge'), ('aquifers', 'Aquifer renewal')))
def panels2c():
    A = ('MAP A - GROUNDWATER RECHARGE', [('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'), ('Sea', 'A_sea'),
         ('Recharge', 'A_fill')], True, True)
    B = ('MAP B - RENEWAL OF THE AQUIFER SYSTEMS', [('System numbers', 'B_num'), ('System outlines', 'B_sys'), ('Coastlines', 'B_coast'),
         ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'), ('Renewal time', 'B_fill')], True, False)
    return [A, B]
PLATES['5a'] = ('Plate_5a_Koppen_1991_2020', ('KOPPEN-GEIGER CLIMATES', ''), (('koppen', 'Koppen-Geiger'),))
def panels5a():
    A = ('MAP - KOPPEN-GEIGER CLIMATES 1991-2020', [('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'),
         ('Climate classes', 'A_fill')], True, True)
    return [A]
PLATES['5b'] = ('Plate_5b_Groups_Transitions', ('MAIN CLIMATE GROUPS', 'TRANSITION BELTS'), (('groups', 'Main groups'), ('transitions', 'Transitions')))
def panels5b():
    A = ('MAP A - MAIN CLIMATE GROUPS 1991-2020', [('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'),
         ('Group boundaries', 'A_bnd'), ('Main groups', 'A_fill')], True, True)
    B = ('MAP B - TRANSITION BELTS WITH +2 C', [('Coastlines', 'B_coast'), ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'),
         ('Transition belts', 'B_belt'), ('Main groups (pale)', 'B_fill')], True, False)
    return [A, B]
PLATES['6'] = ('Plate_6_Biomes_Ecoregions', ('BIOMES', 'ECOREGIONS'), (('biomes', 'Biomes'), ('ecoregions', 'Ecoregions')))
def panels6():
    A = ('MAP A - TERRESTRIAL BIOMES', [('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'),
         ('Mangroves', 'A_mangrove'), ('Biomes', 'A_fill')], True, True)
    B = ('MAP B - ECOREGIONS AND MARINE BIOMES', [('Ecoregion numbers', 'B_num'), ('Protected areas', 'B_protected'), ('Coastlines', 'B_coast'),
         ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'), ('Mangroves', 'B_mangrove'), ('Coral reefs and kelp', 'B_marine'),
         ('Ecoregion boundaries', 'B_eco'), ('Biomes (pale)', 'B_fill')], True, False)
    return [A, B]
PLATES['7a'] = ('Plate_7a_Aridity', ('ARIDITY INDEX', 'DESERTIFICATION RISK'), (('aridity', 'Aridity index'), ('risk', 'Desertification risk')))
def panels7a():
    A = ('MAP A - ARIDITY INDEX (UNEP)', [('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'),
         ('Aridity classes', 'A_fill')], True, True)
    B = ('MAP B - RISK OF DESERTIFICATION', [('Coastlines', 'B_coast'), ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'),
         ('Risk classes', 'B_fill'), ('Land, hyper-arid and not rated', 'B_base')], True, False)
    return [A, B]
PLATES['7b'] = ('Plate_7b_Drought', ('SEVERE DROUGHTS', 'WATER BALANCE'), (('frequency', 'Severe droughts'), ('balance', 'Water balance')))
def panels7b():
    A = ('MAP A - FREQUENCY OF SEVERE DROUGHTS', [('Coastlines', 'A_coast'), ('Graticule', 'A_grid'), ('Map frame and coordinates', 'A_frame'),
         ('Frequency', 'A_fill')], True, True)
    B = ('MAP B - ANNUAL WATER BALANCE', [('Coastlines', 'B_coast'), ('Graticule', 'B_grid'), ('Map frame and coordinates', 'B_frame'),
         ('Water balance', 'B_fill')], True, False)
    return [A, B]
PLATES['8a'] = ('Plate_8a_Snow', ('SNOW JANUARY', 'SNOW JULY'), (('january', 'Snow January'), ('july', 'Snow July'), ('days', 'Snow days'),
                 ('depth', 'Snow depth'), ('snowline', 'Snow line')))
def panels8a():
    def mp(p, t, fill, extra=()):
        return (f'MAP {p} - {t}', list(extra) + [('Permanent snow and ice outline', f'{p}_perm'), ('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, p == 'A')
    return [mp('A', 'SNOW COVER IN JANUARY', 'Probability'), mp('B', 'SNOW COVER IN JULY', 'Probability'),
            mp('C', 'DAYS WITH SNOW ON THE GROUND', 'Days'), mp('D', 'MEAN MAXIMUM SNOW DEPTH', 'Depth'),
            mp('E', 'PERMANENT SNOW LINE', 'Snow line', [('Snow line heights of the ranges, km', 'E_labels')])]
PLATES['8b'] = ('Plate_8b_Ice', ('SEA ICE MARCH', 'SEA ICE SEPTEMBER'), (('march', 'Sea ice March'), ('september', 'Sea ice September'),
                 ('permafrost', 'Permafrost'), ('icebergs', 'Icebergs')))
def panels8b():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Permanent snow and ice outline', f'{p}_perm'), ('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    ice = lambda p: [('Ice edge limits (1 in 10, 9 in 10)', f'{p}_limits'), ('Median ice edge (15 %)', f'{p}_edge')]
    C = ('MAP C - ANTARGIS ICE SHEET', [('Flow lines', 'C_flow'), ('Contour labels', 'C_labels'), ('Surface contours', 'C_iso'), ('Coastline', 'C_coast'),
         ('Graticule', 'C_grid'), ('Map frame and coordinates', 'C_frame'), ('Ice thickness', 'C_fill')], True, False)
    return [mp('A', 'SEA ICE IN MARCH', 'Sea ice concentration', ice('A'), True), mp('B', 'SEA ICE IN SEPTEMBER', 'Sea ice concentration', ice('B')), C,
            mp('D', 'PERMAFROST AND GLACIERS', 'Permafrost and glaciers'), mp('E', 'ICEBERGS', 'Icebergs', [('Greatest sea ice edge', 'E_edge')])]
PLATES['9a'] = ('Plate_9a_Tornadoes', ('TORNADO DAYS', 'SIGNIFICANT TORNADOES'), (('days', 'Tornado days'), ('significant', 'Significant tornadoes'),
                 ('alleys', 'Tornado alleys'), ('peak_month', 'Peak month'), ('ingredients_january', 'Ingredients January'), ('ingredients_july', 'Ingredients July')))
def panels9a():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'TORNADO DAYS', 'Tornado days', [('Alley names', 'A_labels'), ('Tornado alleys', 'A_alleys')], True),
            mp('B', 'SIGNIFICANT TORNADOES', 'EF2+ tornado days', [('Tornado alleys', 'B_alleys')]),
            mp('C', 'PEAK MONTH', 'Peak month', [('Tornado alleys', 'C_alleys')]),
            mp('D', 'INGREDIENTS IN JANUARY', 'CAPE', [('0-6 km shear', 'D_iso')]), mp('E', 'INGREDIENTS IN JULY', 'CAPE', [('0-6 km shear', 'E_iso')])]
PLATES['9b'] = ('Plate_9b_Hail_Wind_Lightning', ('LIGHTNING', 'LARGE HAIL'), (('lightning', 'Lightning'), ('hail', 'Large hail'), ('wind', 'Damaging winds'), ('environment_january', 'Severe storm environment January'), ('environment_july', 'Severe storm environment July')))
def panels9b():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'LIGHTNING', 'Flash density', [('Hotspots', 'A_labels')], True), mp('B', 'LARGE HAIL', 'Large hail days'),
            mp('C', 'DAMAGING WINDS AND DERECHOS', 'Damaging wind days', [('Derecho tracks', 'C_arrows'), ('Derecho corridors', 'C_corr')]),
            mp('D', 'SEVERE STORM ENVIRONMENT JANUARY', 'CAPE x shear', [('20,000 line', 'D_iso')]),
            mp('E', 'SEVERE STORM ENVIRONMENT JULY', 'CAPE x shear', [('20,000 line', 'E_iso')])]
PLATES['10a'] = ('Plate_10a_Cyclone_Basins_Tracks', ('BASINS AND GENESIS', 'TRACKS'), (('genesis', 'Genesis and basins'), ('tracks', 'Tracks'), ('potential_intensity', 'Potential intensity'), ('shear', 'Vertical wind shear'), ('strongest', 'Strongest storm in a century')))
def panels10a():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'BASINS AND GENESIS', 'Genesis density', [('Basin names', 'A_labels'), ('Basins', 'A_basins'), ('26.5 C isotherm', 'A_iso')], True),
            mp('B', 'TRACKS AND TRACK DENSITY', 'Track density', [('Tracks (10 years)', 'B_tracks')]),
            mp('C', 'POTENTIAL INTENSITY', 'Potential intensity'), mp('D', 'VERTICAL WIND SHEAR', 'Shear'), mp('E', 'STRONGEST STORM IN A CENTURY', 'Category')]
PLATES['10b'] = ('Plate_10b_Cyclone_Impacts_Risk', ('HURRICANES', 'MAJOR HURRICANES'), (('hurricanes', 'Hurricane return period'), ('major', 'Major hurricane return period'),
                  ('surge', 'Storm surge'), ('wind100', '100-year wind')))
def panels10b():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'HURRICANES RETURN PERIOD', 'Return period', [('Basins', 'A_basins')], True), mp('B', 'MAJOR HURRICANES RETURN PERIOD', 'Return period', [('Basins', 'B_basins')]),
            mp('C', 'STORM SURGE', 'Surge'), ('CHART D - ACCUMULATED CYCLONE ENERGY', [('Chart frame', 'D_frame'), ('Bars', 'D_fill')], True, False),
            mp('E', '100-YEAR WIND', 'Wind')]
PLATES['13'] = ('Plate_13_Solar', ('IRRADIATION', 'SUNSHINE'), (('irradiation', 'Irradiation'), ('sunshine', 'Sunshine hours'), ('pvout', 'Photovoltaic output')))
def panels13():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'GLOBAL HORIZONTAL IRRADIATION', 'Irradiation', (), True), mp('B', 'SUNSHINE HOURS', 'Sunshine hours'),
            mp('C', 'PHOTOVOLTAIC OUTPUT', 'PVOUT', [('Land suited to solar farms', 'C_suit')]),
            mp('D', 'DAILY IRRADIATION JUNE', 'Irradiation'), mp('E', 'DAILY IRRADIATION DECEMBER', 'Irradiation')]
PLATES['17'] = ('Plate_17_Space_Weather', ('AURORA KP', 'AURORA NIGHTS'), (('kp', 'Kp for aurora overhead'), ('nights', 'Aurora nights'), ('grid', 'Power grid risk'), ('gps', 'GPS and radio')))
def panels17():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Magnetic coordinates and poles', f'{p}_mag'), ('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    E = ('MAP E - NORTHERN AURORAL OVAL', [('Coastlines', 'E_coast'), ('Graticule', 'E_grid'), ('Map frame and coordinates', 'E_frame'), ('Oval', 'E_fill')], True, False)
    return [mp('A', 'KP FOR AURORA OVERHEAD', 'Kp', [('Oval edges', 'A_ovals')], True), mp('B', 'AURORA NIGHTS', 'Nights'),
            mp('C', 'POWER GRIDS', 'Risk'), mp('D', 'GPS AND RADIO', 'Scintillation'), E]
PLATES['18'] = ('Plate_18_Ozone_UV', ('OZONE', 'UV JANUARY'), (('ozone', 'Total ozone'), ('uv_january', 'UV index January'), ('uv_july', 'UV index July'), ('extreme_uv', 'Extreme UV days')))
def panels18():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    E = ('MAP E - ANTARGIS OZONE HOLE', [('220 DU line', 'E_iso'), ('Coastlines', 'E_coast'), ('Graticule', 'E_grid'), ('Map frame and coordinates', 'E_frame'), ('Ozone in October', 'E_fill')], True, False)
    return [mp('A', 'TOTAL OZONE', 'Ozone', [('Isoline labels', 'A_labels'), ('Isolines', 'A_iso')], True), mp('B', 'UV INDEX JANUARY', 'UV index'),
            mp('C', 'UV INDEX JULY', 'UV index'), mp('D', 'EXTREME UV DAYS', 'Days'), E]
PLATES['11'] = ('Plate_11_Glacial_Maximum', ('PALEOGEOGRAPHY', 'COOLING'), (('paleogeography', 'Paleogeography'), ('cooling', 'Glacial cooling'), ('glacial_biomes', 'Glacial biomes'), ('glacial_permafrost', 'Glacial permafrost'), ('holocene', 'Holocene optimum')))
def panels11():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'EURTH 21,000 YEARS AGO', 'Paleogeography', [('Names, land bridges, lakes', 'A_labels'), ('Coast of today', 'A_today')], True),
            mp('B', 'GLACIAL COOLING', 'Cooling', [('Ice-sheet margin', 'B_ice')]), mp('C', 'GLACIAL BIOMES', 'Biomes'), mp('D', 'GLACIAL PERMAFROST', 'Permafrost'),
            mp('E', 'HOLOCENE OPTIMUM', 'Summer anomaly', [('Green deserts', 'E_green')])]
PLATES['12'] = ('Plate_12_State_of_Climate_2026', ('TEMPERATURE 2026', 'PRECIPITATION 2026'), (('temperature', 'Temperature anomaly 2026'), ('precipitation', 'Precipitation 2026'), ('oscillation', 'Oriental Oscillation')))
def panels12():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'TEMPERATURE 2026', 'Anomaly', [('Notable events', 'A_events')], True), mp('B', 'PRECIPITATION 2026', 'Per cent of normal'),
            ('CHART C - GLOBAL TEMPERATURE 1850-2026', [('Chart frame', 'C_frame'), ('Bars and mean', 'C_fill')], True, False),
            mp('D', 'ORIENTAL OSCILLATION LATE 2026', 'SST anomaly', [('Index box', 'D_box')]),
            ('CHART E - ORIENTAL OSCILLATION INDEX', [('Chart frame', 'E_frame'), ('Index', 'E_fill')], True, False)]
PLATES['14'] = ('Plate_14_Degree_Days', ('HEATING DEGREE DAYS', 'COOLING DEGREE DAYS'), (('hdd', 'Heating degree days'), ('cdd', 'Cooling degree days'), ('zones', 'Hardiness zones'), ('gdd', 'Growing degree days'), ('frost_free', 'Frost-free season')))
def panels14():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'HEATING DEGREE DAYS', 'HDD', (), True), mp('B', 'COOLING DEGREE DAYS', 'CDD'), mp('C', 'GROWING DEGREE DAYS', 'GDD'),
            mp('D', 'FROST-FREE SEASON', 'Days'), mp('E', 'PLANT HARDINESS ZONES', 'Zones')]
PLATES['15'] = ('Plate_15_Tides', ('M2 TIDE', 'TIDAL RANGE'), (('m2', 'M2 co-tidal chart'), ('range', 'Coastal tidal range'), ('tide_type', 'Tide type'), ('currents', 'Tidal currents'), ('k1', 'Diurnal tide K1')))
def panels15():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'M2 TIDE', 'Amplitude', [('Amphidromic points', 'A_amph'), ('Co-tidal lines', 'A_iso')], True), mp('B', 'TIDAL RANGE AT THE COAST', 'Spring range', [('Range labels', 'B_labels')]),
            mp('C', 'TIDE TYPE', 'Form factor'), mp('D', 'TIDAL CURRENTS', 'Current'), mp('E', 'DIURNAL TIDE K1', 'Amplitude')]
PLATES['16'] = ('Plate_16_Sea_Level', ('SEA-LEVEL RISE', 'LOW COASTS'), (('rise', 'Relative sea-level rise'), ('flood', 'Low coasts'), ('cvi', 'Coastal vulnerability'), ('land_motion', 'Vertical land motion'), ('waves', 'Waves')))
def panels16():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'SEA-LEVEL RISE', 'Rate', (), True), mp('B', 'LOW COASTS AND DELTAS', 'Low land', [('Delta names', 'B_labels'), ('Deltas', 'B_deltas')]),
            mp('C', 'COASTAL VULNERABILITY INDEX', 'CVI'), mp('D', 'VERTICAL LAND MOTION', 'Motion'), mp('E', 'WAVES', 'Wave height')]
PLATES['19'] = ('Plate_19_Dust', ('SANDSTORM DAYS', 'DUST PATHWAYS'), (('storms', 'Sandstorm days'), ('aod', 'Dust optical depth'), ('sources', 'Dust sources'), ('season', 'Sandstorm season'), ('deposition', 'Dust deposition')))
def panels19():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'SANDSTORM DAYS', 'Days', [('Desert names', 'A_labels')], True),
            mp('B', 'SEASONAL DUST PATHWAYS', 'Optical depth', [('June-August plume and transport', 'B_jul'), ('December-February plume and transport', 'B_jan')]),
            mp('C', 'DUST SOURCES', 'Sources'), mp('D', 'SANDSTORM SEASON', 'Peak month'), mp('E', 'DUST DEPOSITION', 'Deposition')]
PLATES['20'] = ('Plate_20_Wildfires', ('FIRE WEATHER', 'BURNED AREA'), (('danger', 'Fire weather'), ('burned', 'Burned area'), ('regime', 'Fire regime'), ('season', 'Fire season'), ('return_interval', 'Fire return interval')))
def panels20():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'FIRE WEATHER', 'Danger days', (), True), mp('B', 'TYPICAL BURNED AREA', 'Burned share', [('Fire region names', 'B_labels')]),
            mp('C', 'FIRE REGIME', 'Regime'), mp('D', 'FIRE SEASON', 'Peak month'), mp('E', 'FIRE RETURN INTERVAL', 'Return interval')]
PLATES['21'] = ('Plate_21_Wind_Energy', ('WIND SPEED AT 100 M', 'WIND POWER DENSITY'), (('speed', 'Wind speed at 100 m'), ('power', 'Wind power density'), ('capacity', 'Capacity factor'), ('offshore', 'Offshore wind')))
def panels21():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'MEAN WIND SPEED AT 100 M', 'Wind speed', [('Land open to wind farms', 'A_potential')], True), mp('B', 'WIND POWER DENSITY', 'Power density'),
            mp('C', 'CAPACITY FACTOR', 'Capacity factor', [('IEC class I sites', 'C_iec')]), mp('D', 'OFFSHORE WIND', 'Foundations'), mp('E', 'WINDIEST SEASON', 'January over July')]
PLATES['22'] = ('Plate_22_Marine_Habitats', ('MARINE HABITATS', 'BLEACHING 2026'), (('habitats', 'Marine and coastal habitats'), ('bleaching', 'Coral bleaching heat stress 2026'), ('species', 'Coral species'), ('productivity', 'Ocean productivity'), ('pressure', 'Human pressure')))
def panels22():
    def mp(p, t, fill, extra=(), first=False):
        return (f'MAP {p} - {t}', list(extra) + [('Coastlines', f'{p}_coast'), ('Graticule', f'{p}_grid'),
                ('Map frame and coordinates', f'{p}_frame'), (fill, f'{p}_fill')], True, first)
    return [mp('A', 'MARINE AND COASTAL HABITATS', 'Habitats', [('Reef system numbers', 'A_labels'), ('Hydrothermal vent fields', 'A_vents')], True),
            mp('B', 'CORAL BLEACHING HEAT STRESS 2026', 'Alert levels', [('Coral reef zone', 'B_reef')]), mp('C', 'CORAL SPECIES', 'Species index'),
            mp('D', 'OCEAN PRODUCTIVITY', 'Net primary production'), mp('E', 'HUMAN PRESSURE', 'Pressure index')]
import sys
ONLY = sys.argv[1:]
for k, (name, (ta, tb), ovs) in PLATES.items():
    d = f'layers_ioaa{k}_sheet'
    if not os.path.isdir(d) or (ONLY and k not in ONLY): continue
    Image.new('RGBA', (4800, 3400), (255, 255, 255, 255)).save(f'{d}/bg.png')
    build(f'IOAA_{name}_Map.psd', (4800, 3400), d, [
        ('SHEET LAYOUT', [('Header (IOAA)', 'header'), ('Footer', 'footer'), ('Title block', 'title'),
                          ('Panel D (table)', 'table'), ('Panel C (and frames of C, D)', 'profile'),
                          ('Panel titles and colour bars', 'legend'), ('Other', 'misc')], True, False),
        *(panels22() if k == '22' else
          panels21() if k == '21' else
          panels20() if k == '20' else
          panels19() if k == '19' else
          panels16() if k == '16' else
          panels15() if k == '15' else
          panels14() if k == '14' else
          panels12() if k == '12' else
          panels11() if k == '11' else
          panels18() if k == '18' else
          panels17() if k == '17' else
          panels13() if k == '13' else
          panels10b() if k == '10b' else
          panels10a() if k == '10a' else
          panels9b() if k == '9b' else
          panels9a() if k == '9a' else
          panels8b() if k == '8b' else
          panels8a() if k == '8a' else
          panels7b() if k == '7b' else
          panels7a() if k == '7a' else
          panels6() if k == '6' else
          panels5b() if k == '5b' else
          panels5a() if k == '5a' else
          panels2c() if k == '2c' else
          panels2b() if k == '2b' else
          panels2a() if k == '2a' else
          panels4c() if k == '4c' else
          panels4b() if k == '4b' else
          panels4a() if k == '4a' else
          (panel3c('A_', 'MAP A - ' + ta, True), panel3c('B_', 'MAP B - ' + tb, False)) if k == '3c' else
          (panel3b('A_', 'MAP A - ' + ta, True), panel3b('B_', 'MAP B - ' + tb, False)) if k == '3b' else
          (panel3('A_', 'MAP A - ' + ta, True), panel3('B_', 'MAP B - ' + tb, False)) if k == '3a' else
          (panel('A_', 'MAP A - ' + ta, True), panel('B_', 'MAP B - ' + tb, False, 'Lines of equal range' if k == '1a' else 'Isotherms'))),
        ('Background', 'bg')])
    for key, lab in ovs:
        build(f'IOAA_{name}_{key.capitalize()}_Overlay.psd', (8000, 4000), f'layers_ioaa{k}_{key}_overlay', [
            (f'{lab.upper()} OVERLAY', OVL.get(f'{k}_{key}', OVL.get(k, OVL['1x'])), True, True)])
