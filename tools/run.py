#!/usr/bin/env python3
"""Build the Eurth geoscience maps.

The scripts were written to run side by side in one flat working folder, so this
runner first *stages* a flat folder (``build/`` by default): it links every script
and data file of the science folders into it and unpacks the gzip-compressed
arrays. It then runs the pipeline of each requested map inside that folder.

    python tools/run.py --list
    python tools/run.py geology sediment
    python tools/run.py all
    python tools/run.py stage            # only prepare build/
    python tools/run.py atlas            # the IOAA Climate Atlas (every ioaa-plate pipeline, in order)
    python tools/run.py igs              # every IGS sheet
    python tools/run.py --check          # stage, then check that every step of every pipeline exists

Outputs (sheet PNG, overlay PNG, layered PSDs) are written to ``build/``.
"""
import argparse, gzip, os, shutil, subprocess, sys, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IGS_SCIENCES = ['tectonics', 'volcanology', 'seismology', 'geothermics', 'geomagnetism',
                'marine-geology', 'geology', 'crustal-geophysics', 'economic-geology', 'topography']

def H(d, a, land=None):
    return ('heat', d, a, land)          # make a semi-transparent copy of the map's colour field

PIPELINES = {
    # name: (steps, overlay PSD to flatten into a PNG or None, overlay PNG)
    'tectonic': (['euler_forces.py', 'render_igs.py', 'render_igs_flat.py', 'flat_4000.py', 'overlay.py', 'make_layered.py',
                  'sheet_layers.py', 'overlay_layers.py', 'build_psd.py'], None, None),
    'volcanic': (['make_volc_layers.py', 'volcano_map.py', 'volc_sheet_layers.py', 'volc_overlay_layers.py',
                  'build_volc_psd.py'], 'Eurth_Volcanic_Overlay.psd', 'eurth_volcanic_overlay.png'),
    'seismic': (['seismic_map.py', 'make_sz_layers.py', 'sz_sheet_layers.py', 'sz_overlay_layers.py',
                 H('layers_sz_overlay', 0.6), 'build_sz_psd.py'], 'Eurth_Seismic_Hazard_Overlay.psd', 'eurth_seismic_hazard_overlay.png'),
    'tsunami': (['tsunami_map.py', 'make_tsu_layers.py', 'tsu_sheet_layers.py', 'tsu_overlay_layers.py',
                 H('layers_tsu_overlay', 0.6), 'build_tsu_psd.py'], 'Eurth_Tsunami_Hazard_Overlay.psd', 'eurth_tsunami_hazard_overlay.png'),
    'heatflow': (['heatflow_model.py', 'heatflow_map.py', 'make_hf_layers.py', 'hf_sheet_layers.py', 'hf_overlay_layers.py',
                  'build_hf_psd.py'], 'Eurth_Heat_Flow_Overlay.psd', 'eurth_heat_flow_overlay.png'),
    'magnetic': (['mag_model.py', 'mag_map.py', 'make_mag_layers.py', 'mag_sheet_layers.py', 'mag_overlay_layers.py',
                  H('layers_mag_overlay', 0.7, 0.25), 'build_mag_psd.py'], 'Eurth_Magnetic_Anomaly_Overlay.psd', 'eurth_magnetic_anomaly_overlay.png'),
    'oceanage': (['age_map.py', 'make_age_layers.py', 'age_sheet_layers.py', 'age_overlay_layers.py',
                  H('layers_age_overlay', 0.7), 'build_age_psd.py'], 'Eurth_Ocean_Floor_Age_Overlay.psd', 'eurth_ocean_floor_age_overlay.png'),
    'geology': (['geo_model.py', 'geology_map.py', 'make_geo_layers.py', 'geo_sheet_layers.py', 'geo_overlay_layers.py',
                 ('units70', 'layers_geo_overlay'), 'build_geo_psd.py'], 'Eurth_Geologic_Overlay.psd', 'eurth_geologic_overlay.png'),
    'provinces': (['geo_model.py', 'prov_model.py', 'provinces_map.py', 'make_prov_layers.py', 'prov_sheet_layers.py',
                   'prov_overlay_layers.py', ('units70', 'layers_prov_overlay'), 'build_prov_psd.py'],
                  'Eurth_Geologic_Provinces_Overlay.psd', 'eurth_geologic_provinces_overlay.png'),
    'moho': (['moho_model.py', 'moho_map.py', 'make_moho_layers.py', 'moho_sheet_layers.py', 'moho_overlay_layers.py',
              H('layers_moho_overlay', 0.7), 'build_moho_psd.py'], 'Eurth_Crustal_Thickness_Overlay.psd', 'eurth_crustal_thickness_overlay.png'),
    'gravity': (['grav_model.py', 'grav_map.py', 'make_grav_layers.py', 'grav_sheet_layers.py', 'grav_overlay_layers.py',
                 H('layers_grav_overlay', 0.7), 'build_grav_psd.py'], 'Eurth_Gravity_Anomaly_Overlay.psd', 'eurth_gravity_anomaly_overlay.png'),
    'sediment': (['sed_model.py', 'sed_map.py', 'make_sed_layers.py', 'sed_sheet_layers.py', 'sed_overlay_layers.py',
                  H('layers_sed_overlay', 0.7), 'build_sed_psd.py'], 'Eurth_Sediment_Thickness_Overlay.psd', 'eurth_sediment_thickness_overlay.png'),
    'minerals': (['min_model.py', 'min_map.py', 'make_min_layers.py', 'min_sheet_layers.py', 'min_overlay_layers.py',
                  H('layers_min_overlay', 0.7), 'build_min_psd.py'], 'Eurth_Mineral_Resources_Overlay.psd', 'eurth_mineral_resources_overlay.png'),
    'minerals-sheet': (['min_map.py', 'make_min_layers.py', 'min_sheet_layers.py', 'min_overlay_layers.py',
                  H('layers_min_overlay', 0.7), 'build_min_psd.py'], 'Eurth_Mineral_Resources_Overlay.psd', 'eurth_mineral_resources_overlay.png'),
    'oilgas': (['oil_model.py', 'oil_map.py', 'make_oil_layers.py', 'oil_sheet_layers.py', 'oil_overlay_layers.py',
                H('layers_oil_overlay', 0.7), 'build_oil_psd.py'], 'Eurth_Oil_Gas_Overlay.psd', 'eurth_oil_gas_overlay.png'),
    'coal': (['coal_model.py', 'coal_map.py', 'make_coal_layers.py', 'coal_sheet_layers.py', 'coal_overlay_layers.py',
              H('layers_coal_overlay', 0.7), 'build_coal_psd.py'], 'Eurth_Coal_Uranium_Overlay.psd', 'eurth_coal_uranium_overlay.png'),
    'geothermal': (['geot_model.py', 'geot_map.py', 'make_geot_layers.py', 'geot_sheet_layers.py', 'geot_overlay_layers.py',
                    H('layers_geot_overlay', 0.7), 'build_geot_psd.py'], 'Eurth_Geothermal_Overlay.psd', 'eurth_geothermal_overlay.png'),
    'hydrogeology': (['hydro_model.py', 'hydro_map.py', 'make_hydro_layers.py', 'hydro_sheet_layers.py', 'hydro_overlay_layers.py',
                      H('layers_hydro_overlay', 0.7), 'build_hydro_psd.py'], 'Eurth_Hydrogeology_Overlay.psd', 'eurth_hydrogeology_overlay.png'),
    'shaking': (['shaking_model.py', 'shaking_map.py', 'make_shk_layers.py', 'shk_sheet_layers.py', 'shk_overlay_layers.py',
                 H('layers_shk_overlay', 0.7), 'shk_extra_overlays.py', 'build_shk_psd.py'], 'Eurth_Expected_Shaking_Overlay.psd', 'eurth_expected_shaking_overlay.png'),
    'faults': (['faults_model.py', 'faults_map.py', 'make_flt_layers.py', 'flt_sheet_layers.py', 'flt_overlay_layers.py',
                'flt_extra_overlays.py', 'build_flt_psd.py'], 'Eurth_Faults_Overlay.psd', 'eurth_faults_overlay.png'),
    'volchazard': (['volchaz_model.py', 'volchaz_map.py', 'make_vh_layers.py', 'vh_sheet_layers.py', 'vh_overlay_layers.py',
                    H('layers_vh_overlay', 0.7), 'vh_extra_overlays.py', 'build_vh_psd.py'], 'Eurth_Volcanic_Hazard_Overlay.psd', 'eurth_volcanic_hazard_overlay.png'),
    'groundfailure': (['ground_model.py', 'ground_map.py', 'make_gf_layers.py', 'gf_sheet_layers.py', 'gf_overlay_layers.py',
                       H('layers_gf_overlay', 0.7), 'gf_extra_overlays.py', 'build_gf_psd.py'], 'Eurth_Landslide_Susceptibility_Overlay.psd', 'eurth_landslide_susceptibility_overlay.png'),
    'physiography': (['physio_model.py', 'physio_map.py', 'make_ph_layers.py', 'ph_sheet_layers.py', 'ph_overlay_layers.py',
                      'build_ph_psd.py'], 'Eurth_Physiographic_Provinces_Overlay.psd', 'eurth_physiographic_provinces_overlay.png'),
    'surficial': (['surficial_model.py', 'surficial_map.py', 'make_sf_layers.py', 'sf_sheet_layers.py', 'sf_overlay_layers.py',
                   'sf_extra_overlays.py', 'build_sf_psd.py'], 'Eurth_Surficial_Geology_Overlay.psd', 'eurth_surficial_geology_overlay.png'),
    'glacial': (['glacial_model.py', 'glacial_map.py', 'make_gl_layers.py', 'gl_sheet_layers.py', 'gl_overlay_layers.py',
                 'gl_extra_overlays.py', 'build_gl_psd.py'], 'Eurth_Permafrost_Glacial_Overlay.psd', 'eurth_permafrost_glacial_overlay.png'),
    'soils': (['soils_model.py', 'soils_map.py', 'make_so_layers.py', 'so_sheet_layers.py', 'so_overlay_layers.py',
               'so_extra_overlays.py', 'build_so_psd.py'], 'Eurth_Soils_Overlay.psd', 'eurth_soils_overlay.png'),
    'lithosphere': (['lab_model.py', 'lab_map.py', 'make_lab_layers.py', 'lab_sheet_layers.py', 'lab_overlay_layers.py',
                     H('layers_lab_overlay', 0.7), 'lab_extra_overlays.py', 'build_lab_psd.py'],
                    'Eurth_Lithospheric_Thickness_Overlay.psd', 'eurth_lithospheric_thickness_overlay.png'),
    'bathymetry': (['bathy_model.py', 'bathy_map.py', 'make_bathy_layers.py', 'bathy_sheet_layers.py', 'bathy_overlay_layers.py',
                    H('layers_bathy_overlay', 0.7), 'bathy_extra_overlays.py', 'build_bathy_psd.py'],
                   'Eurth_Bathymetry_Overlay.psd', 'eurth_bathymetry_overlay.png'),
    'palaeogeography': (['paleo_model.py', 'paleo_map.py', 'make_paleo_layers.py', 'paleo_sheet_layers.py', 'paleo_overlay_layers.py',
                         H('layers_paleo_overlay', 0.7), 'paleo_extra_overlays.py', 'build_paleo_psd.py'],
                        'Eurth_Palaeogeography_Overlay.psd', 'eurth_palaeogeography_overlay.png'),
    'groundwater': (['gw_model.py', 'gw_map.py', 'make_gw_layers.py', 'gw_sheet_layers.py', 'gw_overlay_layers.py',
                     H('layers_gw_overlay', 0.7), 'gw_extra_overlays.py', 'build_gw_psd.py'],
                    'Eurth_Groundwater_Resources_Overlay.psd', 'eurth_groundwater_resources_overlay.png'),
    'riverbasins': (['basins_model.py', 'basins_map.py', 'make_bas_layers.py', 'bas_sheet_layers.py', 'bas_overlay_layers.py',
                     H('layers_bas_overlay', 0.7), 'bas_extra_overlays.py', 'build_bas_psd.py'],
                    'Eurth_River_Basins_Overlay.psd', 'eurth_river_basins_overlay.png'),
    'lakes': (['lakes_model.py', 'lakes_map.py', 'make_lw_layers.py', 'lw_sheet_layers.py', 'lw_overlay_layers.py',
               H('layers_lw_overlay', 0.7), 'lw_extra_overlays.py', 'build_lw_psd.py'],
              'Eurth_Lakes_Wetlands_Overlay.psd', 'eurth_lakes_wetlands_overlay.png'),
    'flood': (['flood_model.py', 'flood_map.py', 'make_fl_layers.py', 'fl_sheet_layers.py', 'fl_overlay_layers.py',
               H('layers_fl_overlay', 0.7), 'fl_extra_overlays.py', 'build_fl_psd.py'],
              'Eurth_Flood_Hazard_Overlay.psd', 'eurth_flood_hazard_overlay.png'),
    'landcover': (['landcover_model.py', 'landcover_map.py', 'make_lc_layers.py', 'lc_sheet_layers.py', 'lc_overlay_layers.py',
                   H('layers_lc_overlay', 0.7), 'lc_extra_overlays.py', 'build_lc_psd.py'],
                  'Eurth_Land_Cover_Overlay.psd', 'eurth_land_cover_overlay.png'),
    'multihazard': (['multihazard_model.py', 'multihazard_map.py', 'make_mh_layers.py', 'mh_sheet_layers.py', 'mh_overlay_layers.py',
                     H('layers_mh_overlay', 0.7), 'mh_extra_overlays.py', 'build_mh_psd.py'],
                    'Eurth_Multihazard_Overlay.psd', 'eurth_multihazard_overlay.png'),
    'hydropower': (['hp_model.py', 'hp_map.py', 'make_hp_layers.py', 'hp_sheet_layers.py', 'hp_overlay_layers.py',
                    H('layers_hp_overlay', 0.7), 'hp_extra_overlays.py', 'build_hp_psd.py'],
                   'Eurth_Hydropower_Overlay.psd', 'eurth_hydropower_overlay.png'),
    'climate': ([('clim', 'build2.py'), ('clim', 'colo.py')], None, None),
    'ioaa-koppen': (['nations_bootstrap.py', ('clim', 'ioaa_koppen_revision2.py')], None, None),   # third review W1: the class map of record, from the latest one
    'ioaa-plate1a': ([('clim', 'ebm_calibrate.py'), ('clim', 'ebm_eurth.py'), ('clim', 'ioaa_t_model.py'), ('clim', 'ioaa_p1a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate1b': ([('clim', 'ebm_calibrate.py'), ('clim', 'ebm_eurth.py'), ('clim', 'ioaa_t_model.py'), ('clim', 'ioaa_p1b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate1c': ([('clim', 'ebm_calibrate.py'), ('clim', 'ebm_eurth.py'), ('clim', 'ioaa_t_model.py'), ('clim', 'ioaa_p1c_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate3a': ([('clim', 'ioaa_slp_model.py'), ('clim', 'ioaa_p3a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate3b': ([('clim', 'ioaa_wind_model.py'), ('clim', 'ioaa_p3b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate3c': ([('clim', 'ioaa_upper_model.py'), ('clim', 'ioaa_p3c_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate4a': ([('clim', 'ioaa_sst_model.py'), ('clim', 'ioaa_p4a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate4b': ([('clim', 'ioaa_curr_model.py'), ('clim', 'ioaa_p4b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate4c': ([('clim', 'ioaa_deep_model.py'), ('clim', 'ioaa_p4c_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    # Plate 2a is drawn after the monthly model, which writes the final annual rain (review 2026-12-25-2, F1)
    'ioaa-plate2a': ([('clim', 'ioaa_prec_model.py'), ('clim', 'ioaa_prec_season_model.py'), ('clim', 'ioaa_p2a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate2b': ([('clim', 'ioaa_prec_season_model.py'), ('clim', 'ioaa_p2b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate2c': ([('clim', 'ioaa_recharge_model.py'), ('clim', 'ioaa_p2c_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate5a': ([('clim', 'ioaa_koppen_model.py'), ('clim', 'ioaa_p5a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate5b': ([('clim', 'ioaa_groups_model.py'), ('clim', 'ioaa_p5b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate6': ([('clim', 'ioaa_biome_model.py'), ('clim', 'ioaa_p6_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate7a': ([('clim', 'ioaa_arid_model.py'), ('clim', 'ioaa_p7a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate7b': ([('clim', 'ioaa_drought_model.py'), ('clim', 'ioaa_p7b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate8a': ([('clim', 'ioaa_snow_model.py'), ('clim', 'ioaa_p8a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate8b': ([('clim', 'ioaa_ice_model.py'), ('clim', 'ioaa_p8b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate9a': ([('clim', 'ioaa_tornado_model.py'), ('clim', 'ioaa_p9a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate9b': ([('clim', 'ioaa_severe_model.py'), ('clim', 'ioaa_p9b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate10a': ([('clim', 'ioaa_cyclone_model.py'), ('clim', 'ioaa_p10a_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate13': ([('clim', 'ioaa_solar_model.py'), ('clim', 'ioaa_p13_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate17': ([('clim', 'ioaa_space_model.py'), ('clim', 'ioaa_p17_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate18': ([('clim', 'ioaa_ozone_model.py'), ('clim', 'ioaa_p18_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate11': ([('clim', 'ioaa_lgm_model.py'), ('clim', 'ioaa_p11_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate12': ([('clim', 'ioaa_soc_model.py'), ('clim', 'ioaa_p12_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate14': ([('clim', 'ioaa_degree_model.py'), ('clim', 'ioaa_p14_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate15': ([('clim', 'ioaa_tide_model.py'), ('clim', 'ioaa_p15_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate20': ([('clim', 'ioaa_fire_model.py'), ('clim', 'ioaa_fwi_core.c'), ('clim', 'ioaa_p20_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate19': ([('clim', 'ioaa_dust_model.py'), ('clim', 'ioaa_p19_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate16': ([('clim', 'ioaa_sealevel_model.py'), ('clim', 'ioaa_p16_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate10b': ([('clim', 'ioaa_cyclone_model.py'), ('clim', 'ioaa_cyclone_risk_model.py'), ('clim', 'ioaa_p10b_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-plate21': ([('clim', 'ioaa_windpower_model.py'), ('clim', 'ioaa_p21_map.py'), ('clim', 'ioaa_p3c_map.py'), ('clim', 'ioaa_p13_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),   # 3c and 13 take their wind from Plate 21
    'ioaa-plate22': ([('clim', 'ioaa_marine_model.py'), ('clim', 'ioaa_p22_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
    'ioaa-temperature': ([('clim', 'ioaa_t_model.py'), ('clim', 'ioaa_p1a_map.py'), ('clim', 'ioaa_p1b_map.py'), ('clim', 'ioaa_p1c_map.py'), ('clim', 'build_ioaa_psd.py')], None, None),
}
# third review W2: the order follows what each pipeline's scripts read and write (a topological order; the nations raster
# is fixed data, and Plates 3c and 13 take Plate 21's wind in Plate 21's own pipeline). The Köppen revision comes first.
# a map comes after every map it reads (review D14: the ice of Plate 11 before the geology, the aquifers before Plate 2c), so that a
# build from an empty folder works; nations.npy is bootstrapped, and Plates 3c and 13 are drawn again by Plate 21
ORDER = ['ioaa-koppen', 'ioaa-plate1a', 'ioaa-plate1b', 'ioaa-plate1c', 'ioaa-plate3a', 'ioaa-plate3b', 'ioaa-plate3c', 'ioaa-plate4a', 'ioaa-plate4b', 'ioaa-plate2a', 'ioaa-plate2b', 'ioaa-plate5a', 'ioaa-plate5b', 'ioaa-plate6', 'ioaa-plate7b', 'ioaa-plate8a', 'ioaa-plate8b', 'ioaa-plate11', 'ioaa-plate9a', 'ioaa-plate9b', 'ioaa-plate10a', 'ioaa-plate10b', 'ioaa-plate13', 'ioaa-plate18', 'ioaa-plate12', 'ioaa-plate14', 'ioaa-plate20', 'tectonic', 'volcanic', 'seismic', 'tsunami', 'heatflow', 'magnetic', 'oceanage', 'shaking', 'volchazard', 'bathymetry', 'climate', 'moho', 'sediment', 'hydrogeology', 'ioaa-plate2c', 'riverbasins', 'geology', 'provinces', 'gravity', 'minerals', 'oilgas', 'coal', 'geothermal', 'faults', 'groundfailure', 'physiography', 'lithosphere', 'palaeogeography', 'groundwater', 'ioaa-plate7a', 'ioaa-plate17', 'ioaa-plate19', 'surficial', 'glacial', 'soils', 'lakes', 'flood', 'landcover', 'multihazard', 'ioaa-plate21', 'hydropower', 'ioaa-plate4c', 'ioaa-plate15', 'ioaa-plate16', 'ioaa-plate22']


def place(src, dst):
    if src.endswith('.gz'):
        dst = dst[:-3]
        if not os.path.exists(dst) or os.path.getmtime(dst) < os.path.getmtime(src):
            with gzip.open(src, 'rb') as f, open(dst, 'wb') as g:
                shutil.copyfileobj(f, g)
    else:
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(src, dst)


def stage(build):
    os.makedirs(build, exist_ok=True)
    for d in (build, os.path.join(build, 'clim')):                       # review D19: links whose source was renamed or removed
        for f in (os.listdir(d) if os.path.isdir(d) else []):
            q = os.path.join(d, f)
            if os.path.islink(q) and not os.path.exists(q): os.remove(q)
    seen = {}                             # staged name -> source: the folder is flat, so a name may come from one place only
    def claim(src, dst):
        n = os.path.normpath(dst[:-3] if dst.endswith('.gz') else dst)
        if n in seen and seen[n] != src:
            raise SystemExit(f'name clash in {build}: {os.path.relpath(src, ROOT)} and {os.path.relpath(seen[n], ROOT)} '
                             f'are both staged as {os.path.relpath(n, build)}; rename one of them')
        seen[n] = src
    for sc in IGS_SCIENCES:
        for sub in ('scripts', 'data'):
            d = os.path.join(ROOT, sc, sub)
            if not os.path.isdir(d):
                continue
            for dp, _, fs in os.walk(d):
                rel = os.path.relpath(dp, d)
                os.makedirs(os.path.join(build, rel), exist_ok=True)
                for f in sorted(fs):
                    if '__pycache__' in dp: continue
                    claim(os.path.join(dp, f), os.path.normpath(os.path.join(build, rel, f)))
                    place(os.path.join(dp, f), os.path.normpath(os.path.join(build, rel, f)))
    cl = os.path.join(build, 'clim')
    os.makedirs(cl, exist_ok=True)
    for sub in ('scripts', 'data'):
        d = os.path.join(ROOT, 'climatology', sub)
        for f in sorted(os.listdir(d)):
            if f == '__pycache__':
                continue
            claim(os.path.join(d, f), os.path.join(cl, f))
            place(os.path.join(d, f), os.path.join(cl, f))
    print(f'staged {build}')


def heat(build, d, a_sea, a_land=None):
    from PIL import Image
    im = np.array(Image.open(os.path.join(build, d, 'heat.png')).convert('RGBA'))
    if a_land is None:
        im[..., 3] = (im[..., 3] * a_sea).astype(np.uint8)
    else:
        land = np.load(os.path.join(build, 'clim', 'land.npy'))
        if land.shape != im.shape[:2]:
            land = np.array(Image.fromarray(land.astype(np.uint8) * 255).resize(im.shape[1::-1])) > 127
        im[..., 3] = (im[..., 3] * np.where(land, a_land, a_sea)).astype(np.uint8)
    Image.fromarray(im).save(os.path.join(build, d, 'heat_overlay.png'))


def units70(build, d):
    from PIL import Image
    im = np.array(Image.open(os.path.join(build, d, 'units.png')).convert('RGBA'))
    im[..., 3] = (im[..., 3] * 0.7).astype(np.uint8)
    Image.fromarray(im).save(os.path.join(build, d, 'units_70.png'))


def flatten(build, psd, png):
    from psd_tools import PSDImage
    PSDImage.pil_mode = property(lambda s: 'RGBA')
    PSDImage.open(os.path.join(build, psd)).composite(force=True).save(os.path.join(build, png))


DONE = set()          # model steps already run in this invocation (a model shared by several plates runs once)
SKIP = set()          # steps not to run (--skip), e.g. a model already run by hand
PSD_KEYS = []         # IOAA plates whose PSDs are built once, at the end, by build_ioaa_psd.py KEYS


def _apart(fn, *args):
    """Run a picture step in a child process, so that its memory goes back when it ends (the runner stays small)."""
    import multiprocessing as mp
    pr = mp.get_context('spawn').Process(target=fn, args=args); pr.start(); pr.join()
    if pr.exitcode: raise SystemExit(f'{fn.__name__} {args[1:]} failed (exit code {pr.exitcode})')


# ---------------------------------------------------------------- parallel tails (--parallel N)
# The drawing tail of an IGS pipeline (make_*_layers.py and everything after it: sheet and overlay layers, heat
# overlays, the PSD and its flattening) reads only that pipeline's own outputs and is read by no model, so it can run
# while the next pipelines' models go on. Each step starts only when the machine has the memory for it.
import threading
PAR = 1
FAIL = []
TAILS = []
SLOTS = None
MEM_NEED = float(os.environ.get('EURTH_MEM_NEED_GB', 6.5))


def mem_available():
    try:
        for line in open('/proc/meminfo'):
            if line.startswith('MemAvailable:'): return int(line.split()[1])/1e6
    except OSError: pass
    return 1e9


RUNNING = [0]
LOCK = threading.Lock()


def wait_memory():
    """Wait until a heavy step fits: enough free memory, or nothing else running."""
    while True:
        with LOCK:
            if RUNNING[0] == 0 or mem_available() > MEM_NEED:
                RUNNING[0] += 1; return
        time.sleep(5)


def done_running():
    with LOCK: RUNNING[0] -= 1


def run_alone():
    """Wait until nothing else of this run is running (for a step that ran out of memory beside others)."""
    while True:
        with LOCK:
            if RUNNING[0] == 0: RUNNING[0] += 1; return
        time.sleep(5)


def run_cmd(cmd, cwd, label, name):
    t = time.time(); wait_memory()
    try:
        r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    finally:
        done_running()
    if r.returncode == -9:                                     # killed for lack of memory: once more, alone
        print(f'  [{name}] {label} ran out of memory; again, alone', flush=True)
        run_alone()
        try: r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
        finally: done_running()
    if r.returncode:
        sys.stderr.write(f'--- [{name}] {label}\n' + r.stdout[-2000:] + r.stderr[-4000:])
        raise SystemExit(f'[{name}] {label} failed (exit code {r.returncode})')
    print(f'  [{name}] {label}  ({time.time() - t:.0f} s)', flush=True)


def tail_worker(build, name, steps, opsd, opng):
    try:
        with SLOTS:
            for st in steps: one_step(build, name, st)
            if opsd:
                wait_memory()
                try: _apart(flatten, build, opsd, opng)
                finally: done_running()
                print(f'  [{name}] {opng}', flush=True)
    except BaseException as e:                                 # noqa: BLE001 (reported at the end)
        FAIL.append(f'{name}: {e}')


def one_step(build, name, st):
    if isinstance(st, str):
        run_cmd([sys.executable, st], build, st, name)
    elif st[0] == 'clim':
        run_cmd([sys.executable, st[1]], os.path.join(build, 'clim'), 'clim/' + st[1], name)
    elif st[0] == 'heat':
        wait_memory()
        try: _apart(heat, build, st[1], st[2], st[3])
        finally: done_running()
        print(f'  [{name}] heat overlay {st[1]}', flush=True)
    elif st[0] == 'units70':
        wait_memory()
        try: _apart(units70, build, st[1])
        finally: done_running()
        print(f'  [{name}] units 70% {st[1]}', flush=True)


def run(build, name):
    steps, opsd, opng = PIPELINES[name]
    if PAR > 1:
        cut = next((i for i, st in enumerate(steps) if isinstance(st, str) and st.startswith('make_')), None)
        if cut is not None and not name.startswith('ioaa-'):
            run_steps(build, name, steps[:cut], None, None)
            th = threading.Thread(target=tail_worker, args=(build, name, steps[cut:], opsd, opng)); th.start(); TAILS.append(th)
            return
    run_steps(build, name, steps, opsd, opng)


def run_steps(build, name, steps, opsd, opng):
    for st in steps:
        t = time.time()
        if isinstance(st, tuple) and st[0] == 'clim' and st[1] == 'build_ioaa_psd.py':
            key = name.replace('ioaa-plate', '') if name.startswith('ioaa-plate') else None
            for k in ([key] if key else ['1a', '1b', '1c']) + (['3c', '13'] if key == '21' else []):
                if k not in PSD_KEYS: PSD_KEYS.append(k)
            continue
        if isinstance(st, tuple) and st[0] == 'clim' and st[1].endswith('.c'):
            continue                                   # a C core, compiled by the model that uses it
        if isinstance(st, tuple) and st[0] == 'clim' and st[1].endswith('_model.py'):
            if st[1] in DONE:
                print(f'  [{name}] clim/{st[1]}  (already run)'); continue
            DONE.add(st[1])
        if (st if isinstance(st, str) else st[-1] if isinstance(st[-1], str) else '') in SKIP:
            print(f'  [{name}] {st} (skipped)'); continue
        one_step(build, name, st)
    if opsd:
        wait_memory()
        try: _apart(flatten, build, opsd, opng)
        finally: done_running()
        print(f'  [{name}] {opng}', flush=True)


GROUPS = {'atlas': [n for n in ORDER if n.startswith('ioaa-')],
          'igs': [n for n in ORDER if not n.startswith('ioaa-') and n != 'climate']}


# the records a build reads back (review Z12): a missing one is a problem, not a reason to draw again
RECORDS = ['oil_record_2026.json', 'oil_basins_2026.npy', 'oil_plays_2026.npy', 'min_record_2026.json', 'min_provinces_2026.npy',
           'coalu_record_2026.json', 'coal_poja_2026.npz', 'coal_rank_2026.npy', 'geot_record_2026.json', 'hydro_record_2026.json',
           'basins_record_2026.json', 'paleo_fit_2026.json', 'physio_record_2026.npz', 'prov_names_2026.json', 'clim/delta_record_2026.json', 'clim/desert_names_2026.json', 'clim/ioaa_names_2026.json', 'clim/cyclone_basins_2026.npz', 'clim/storm_regions_2026.npz',
           'clim/tavok_lock.npz', 'clim/tavok_lock_derived.npz', 'clim/cls3.npy']


def check(build):
    """Every step of every pipeline must be a staged file (or a known built-in step)."""
    bad = []
    for name, (steps, _, _) in PIPELINES.items():
        made = False                        # a make_*_layers.py step writes the *_sheet_layers.py and *_overlay_layers.py that follow it
        for st in steps:
            if isinstance(st, str) and st.startswith('make_'): made = True                  # (make_layered.py for the tectonic map)
            if isinstance(st, str) and made and (st.endswith('sheet_layers.py') or st.endswith('overlay_layers.py')): continue
            if isinstance(st, str): f = os.path.join(build, st)
            elif st[0] == 'clim': f = os.path.join(build, 'clim', st[1])
            else: continue
            if not os.path.exists(f): bad.append(f'{name}: {os.path.relpath(f, build)}')
    missing = [n for n in ORDER if n not in PIPELINES] + [n for n in PIPELINES if n not in ORDER and n not in ('minerals-sheet', 'ioaa-temperature')]
    for r in RECORDS:
        if not os.path.exists(os.path.join(build, r)): bad.append('record ' + r)
    for b in bad: print('missing', b)
    for m in missing: print('not in ORDER or PIPELINES:', m)
    print(f'{len(PIPELINES)} pipelines checked: ' + ('ok' if not bad and not missing else f'{len(bad) + len(missing)} problems'))
    return not bad and not missing


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('maps', nargs='*', help="map names, 'all', 'atlas', 'igs' or 'stage'")
    ap.add_argument('--build', default=os.path.join(ROOT, 'build'))
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--skip', action='append', default=[], help='a step (script name) not to run')
    ap.add_argument('--no-ioaa-psd', action='store_true', help='skip the IOAA PSDs (the plates and overlays are PNGs of their own)')
    ap.add_argument('--parallel', type=int, default=1, help='drawing tails and IOAA PSDs running side by side (memory permitting)')
    ap.add_argument('--check', action='store_true', help='stage and check the pipelines, run nothing')
    a = ap.parse_args()
    if a.check:
        stage(a.build); raise SystemExit(0 if check(a.build) else 1)
    if a.list or not a.maps:
        print('available maps:', ' '.join(ORDER)); print('groups:', ', '.join(f'{k} ({len(v)})' for k, v in GROUPS.items())); return
    SKIP.update(a.skip)
    global PAR, SLOTS
    PAR = max(1, a.parallel); SLOTS = threading.BoundedSemaphore(PAR)
    stage(a.build)
    names = []
    for m in a.maps:
        if m == 'stage': continue
        names += ORDER if m == 'all' else GROUPS.get(m, [m])
    for n in names:
        if n not in PIPELINES:
            raise SystemExit(f'unknown map: {n}')
        print(f'== {n}'); run(a.build, n)
    if PSD_KEYS and a.no_ioaa_psd: print('IOAA PSDs skipped:', ' '.join(PSD_KEYS))
    if PSD_KEYS and not a.no_ioaa_psd:                 # the IOAA PSDs of the plates built (in PAR runs side by side)
        print('== IOAA PSDs', ' '.join(PSD_KEYS), flush=True)
        chunks = [PSD_KEYS[i::PAR] for i in range(PAR) if PSD_KEYS[i::PAR]]
        def psd(keys):
            try: run_cmd([sys.executable, 'build_ioaa_psd.py'] + keys, os.path.join(a.build, 'clim'), 'build_ioaa_psd.py ' + ' '.join(keys), 'IOAA PSDs')
            except BaseException as e: FAIL.append(f'IOAA PSDs {keys}: {e}')    # noqa: BLE001
        ths = [threading.Thread(target=psd, args=(c,)) for c in chunks]
        for th in ths: th.start()
        for th in ths: th.join()
    for th in TAILS: th.join()
    if FAIL:
        for f in FAIL: print('FAILED', f)
        raise SystemExit(1)


if __name__ == '__main__':
    main()
