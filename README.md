# Eurth Geoscience

**Python scripts and data that generate the geoscience maps of Eurth**: the
*Ionian Geological Survey* (IGS) series on tectonics, volcanoes, hazards, geology
and geophysics, together with the climate and topography data they build on.

Eurth is a fictional planet developed by the [Eurth project](https://eurth.org/).
Every map in this repository is produced by code, from a small set of model data
(plate boundaries, Euler poles, volcano catalogue, topography, climate), so that the
series stays internally consistent and can be regenerated after the world changes.

---

## Contents

- [The IGS map series](#the-igs-map-series)
- [Repository layout](#repository-layout)
- [Quick start](#quick-start)
- [How a map is built](#how-a-map-is-built)
- [Sciences and data](#sciences-and-data)
- [Conventions](#conventions)
- [Updating the maps after the world changes](#updating-the-maps-after-the-world-changes)
- [Credits and licence](#credits-and-licence)

---

## The IGS map series

Each map is published as a **sheet** (4800 × 3400 px, with legend, tables, notes and
title block), a transparent **overlay** (8000 × 4000 px, aligned with the Eurth base
map) and a **layered PSD** for each of the two.

| SIM | Map | Science folder | Pipeline |
|---|---|---|---|
| 2026–1 | Tectonic Map of Eurth | `tectonics/` | `tectonic` |
| 2026–2 | Volcanic Activity Map of Eurth | `volcanology/` | `volcanic` |
| 2026–3 | Heat Flow Map of Eurth | `geothermics/` | `heatflow` |
| 2026–4 | Seismicity and Seismic Hazard Map of Eurth | `seismology/` | `seismic` |
| 2026–5 | Age of the Ocean Floor of Eurth | `marine-geology/` | `oceanage` |
| 2026–6 | Magnetic Anomaly Map of Eurth | `geomagnetism/` | `magnetic` |
| 2026–7 | Tsunami Hazard Map of Eurth | `seismology/` | `tsunami` |
| 2026–8 | Geologic Map of Eurth (surface lithology and age of rocks) | `geology/` | `geology` |
| 2026–9 | Geologic Provinces of Eurth | `geology/` | `provinces` |
| 2026–10 | Crustal Thickness of Eurth (depth to the Moho) | `crustal-geophysics/` | `moho` |
| 2026–11 | Gravity Anomalies of Eurth (free-air) | `crustal-geophysics/` | `gravity` |
| 2026–12 | Sediment Thickness of Eurth | `marine-geology/` | `sediment` |
| 2026–13 | Mineral Resources of Eurth (metallogenic provinces and major deposits) | `economic-geology/` | `minerals` |
| 2026–14a | Oil and Gas of Eurth (basins, giant fields, reserves, benchmark crudes) | `economic-geology/` | `oilgas` |
| 2026–14b | Coal, Uranium and Thorium of Eurth (coal basins and rank, nuclear deposits) | `economic-geology/` | `coal` |
| 2026–15 | Geothermal Resources of Eurth (temperature at 3 km, fields, resource areas) | `economic-geology/` | `geothermal` |
| 2026–16 | Hydrogeological Map of Eurth (aquifers, major aquifer systems, groundwater quality) | `economic-geology/` | `hydrogeology` |
| 2026–17a | Expected Shaking on Eurth (probabilistic seismic hazard: PGA and spectral acceleration, 2% and 10% in 50 years) | `seismology/` | `shaking` |
| 2026–17b | Faults and Site Conditions of Eurth (Quaternary faults and folds, Vs30 site classes, site amplification) | `seismology/` | `faults` |
| 2026–18 | Volcanic Hazards of Eurth (threat ranking of the volcanoes, ashfall, pyroclastic flows, lahars, air routes at risk) | `volcanology/` | `volchazard` |
| 2026–19 | Landslides, Subsidence and Liquefaction of Eurth (landslide susceptibility, earthquake-triggered landslides, land subsidence, liquefaction) | `geology/` | `groundfailure` |
| 2026–20 | Physiographic Provinces of Eurth (divisions, provinces and sections of the relief) | `topography/` | `physiography` |
| 2026–21 | Surficial Geology and Karst of Eurth (Quaternary deposits, weathered mantle, karst and caves, depth to bedrock) | `geology/` | `surficial` |
| 2026–22 | Permafrost and Glacial Geology of Eurth (permafrost zones, ground ice, active layer, ice limits, moraines, drumlins, eskers, glacial lakes) | `geology/` | `glacial` |
| 2026–23 | Soils of Eurth (soil orders of Soil Taxonomy with WRB equivalents, agricultural suitability, soil organic carbon, soil moisture regimes) | `geology/` | `soils` |
| 2026–24 | Lithospheric Thickness of Eurth (depth of the lithosphere–asthenosphere boundary, lithospheric mantle, elastic thickness, temperature at 100 km) | `crustal-geophysics/` | `lithosphere` |
| 2026–25 | Bathymetry and Undersea Features of Eurth (depths, named ridges, trenches, abyssal plains, plateaus, seamount chains, fracture zones; seafloor provinces, gradient, residual depth) | `marine-geology/` | `bathymetry` |
| 2026–26 | Palaeogeography of Eurth (the continents 300, 200, 100 and 50 million years ago; break-up chronology; palaeolatitudes) | `tectonics/` | `palaeogeography` |
| IGS–IOAA 2026–1 | Groundwater Resources of Eurth (WHYMAP style: hydrogeological settings × recharge, saline groundwater, renewable groundwater per person, transboundary aquifers) | `economic-geology/` | `groundwater` |
| 2026–27 | River Basins of Eurth (major drainage basins, mean discharge, river regimes, ocean drainage) | `topography/` | `riverbasins` |
| 2026–28 | Lakes and Wetlands of Eurth (lakes by origin, depth and volume; peatlands, marshes, floodplains, deltas, mangroves, saline marshes) | `geology/` | `lakes` |
| 2026–29 | Flood Hazard of Eurth (100- and 500-year river and coastal floods, causes, growth factors, storm surge, cities exposed) | `topography/` | `flood` |
| 2026–30 | Land Cover and Land Use of Eurth (NLCD classes: forests, grasslands, crops, pasture, cities, water, ice; population density, human footprint, forest cover) | `geology/` | `landcover` |
| 2026–31 | Multi-hazard Map of Eurth (earthquakes, volcanoes, tsunamis, tropical cyclones, floods, landslides; hotspots, main hazard, people exposed) | `seismology/` | `multihazard` |
| 2026–32 | Hydropower Potential of Eurth (gross and technical potential, the largest reaches, basins, pumped storage, regime) | `topography/` | `hydropower` |
| — | Köppen climate map of Eurth | `climatology/` | `climate` |
| IOAA Plate 1a | Climate Atlas of Eurth: temperature, annual mean and range (1991–2020) | `climatology/` | `ioaa-plate1a` |
| IOAA Plate 1b | Climate Atlas of Eurth: temperature, January and July (1991–2020) | `climatology/` | `ioaa-plate1b` |
| IOAA Plate 1c | Climate Atlas of Eurth: temperature extremes (1991–2020) | `climatology/` | `ioaa-plate1c` |
| IOAA Plate 3a | Climate Atlas of Eurth: sea-level pressure in January and July, centres of action, ITCZ | `climatology/` | `ioaa-plate3a` |
| IOAA Plate 3b | Climate Atlas of Eurth: surface winds, monsoons and local winds | `climatology/` | `ioaa-plate3b` |
| IOAA Plate 3c | Climate Atlas of Eurth: upper atmosphere (jets, storm tracks, general circulation) and wind energy | `climatology/` | `ioaa-plate3c` |
| IOAA Plate 4a | Climate Atlas of Eurth: sea surface temperature (annual, February, August, anomaly and currents) | `climatology/` | `ioaa-plate4a` |
| IOAA Plate 4b | Climate Atlas of Eurth: currents, gyres and upwelling | `climatology/` | `ioaa-plate4b` |
| IOAA Plate 4c | Climate Atlas of Eurth: deep circulation, salinity and fisheries | `climatology/` | `ioaa-plate4c` |
| IOAA Plate 2a | Climate Atlas of Eurth: annual total precipitation and aridity | `climatology/` | `ioaa-plate2a` |
| IOAA Plate 2b | Climate Atlas of Eurth: seasonality of precipitation | `climatology/` | `ioaa-plate2b` |
| IOAA Plate 2c | Climate Atlas of Eurth: groundwater recharge and aquifer renewal | `climatology/` | `ioaa-plate2c` |
| IOAA Plate 5a | Climate Atlas of Eurth: Köppen–Geiger classification 1991–2020 | `climatology/` | `ioaa-plate5a` |
| IOAA Plate 5b | Climate Atlas of Eurth: Köppen–Geiger main groups and transitions with +2 °C | `climatology/` | `ioaa-plate5b` |
| IOAA Plate 6 | Climate Atlas of Eurth: biomes and ecoregions | `climatology/` | `ioaa-plate6` |
| IOAA Plate 7a | Climate Atlas of Eurth: UNEP aridity index and desertification risk | `climatology/` | `ioaa-plate7a` |
| IOAA Plate 7b | Climate Atlas of Eurth: drought | `climatology/` | `ioaa-plate7b` |
| IOAA Plate 8a | Climate Atlas of Eurth: snow | `climatology/` | `ioaa-plate8a` |
| IOAA Plate 8b | Climate Atlas of Eurth: ice | `climatology/` | `ioaa-plate8b` |
| IOAA Plate 9a | Climate Atlas of Eurth: tornadoes | `climatology/` | `ioaa-plate9a` |
| IOAA Plate 9b | Climate Atlas of Eurth: hail, wind and lightning | `climatology/` | `ioaa-plate9b` |
| IOAA Plate 10a | Climate Atlas of Eurth: tropical cyclone basins and tracks | `climatology/` | `ioaa-plate10a` |
| IOAA Plate 10b | Climate Atlas of Eurth: tropical cyclone impacts and risk | `climatology/` | `ioaa-plate10b` |
| IOAA Plate 13 | Climate Atlas of Eurth: solar radiation and sunshine hours | `climatology/` | `ioaa-plate13` |
| IOAA Plate 17 | Climate Atlas of Eurth: space weather and aurorae | `climatology/` | `ioaa-plate17` |
| IOAA Plate 18 | Climate Atlas of Eurth: ozone and UV index | `climatology/` | `ioaa-plate18` |
| IOAA Plate 11 | Climate Atlas of Eurth: the Last Glacial Maximum | `climatology/` | `ioaa-plate11` |
| IOAA Plate 12 | Climate Atlas of Eurth: State of the Climate in 2026 | `climatology/` | `ioaa-plate12` |
| IOAA Plate 14 | Climate Atlas of Eurth: degree days and growing season | `climatology/` | `ioaa-plate14` |
| IOAA Plate 15 | Climate Atlas of Eurth: tides | `climatology/` | `ioaa-plate15` |
| IOAA Plate 16 | Climate Atlas of Eurth: sea level and coastal vulnerability | `climatology/` | `ioaa-plate16` |
| IOAA Plate 19 | Climate Atlas of Eurth: dust and sandstorms | `climatology/` | `ioaa-plate19` |
| IOAA Plate 20 | Climate Atlas of Eurth: wildfires | `climatology/` | `ioaa-plate20` |
| IOAA Plate 21 | Climate Atlas of Eurth: wind energy | `climatology/` | `ioaa-plate21` |
| IOAA Plate 22 | Climate Atlas of Eurth: marine habitats and coral reefs | `climatology/` | `ioaa-plate22` |

---

## Repository layout

The repository is organised by science. Every science folder has a `scripts/`
folder and, where it owns model data, a `data/` folder.

```
eurth-geoscience/
├── tectonics/            plates, boundaries, Euler poles, plate speeds; shared IGS sheet engine
├── volcanology/          volcano catalogue, hotspots, large igneous provinces
├── seismology/           earthquake catalogue, seismic hazard, tsunami sources and run-up
├── geothermics/          surface heat flow
├── geomagnetism/         magnetic anomalies and polarity epochs
├── marine-geology/       ocean-floor age, sediment thickness
├── geology/              geologic map units, geologic provinces
├── crustal-geophysics/   Moho depth, free-air gravity anomaly
├── economic-geology/     mineral resources, oil and gas
├── climatology/          Köppen classification, altitude corrections, climate map PSD
├── topography/           base map raster, rivers; relief and map-editing tools
├── tools/
│   └── run.py            stages a build folder and runs the map pipelines
├── requirements.txt
└── README.md
```

Arrays (`.npy`) and the climate PSD template are stored gzip-compressed (`.gz`);
`tools/run.py` unpacks them automatically. No file in the repository is larger than
about 40 MB, so Git LFS is not needed.

---

## Quick start

AI agents: read [`AGENTS.md`](AGENTS.md) first (rules, layout, how to make, check and deliver a map).

`python tools/run.py --list` lists the maps and the groups (`all`, `atlas`, `igs`); `--check` checks the pipelines.

Requirements: Python 3.10 or newer.

```bash
git clone https://github.com/eurth-org/eurth-geoscience.git
cd eurth-geoscience
python -m pip install -r requirements.txt

python tools/run.py --list                 # show the available pipelines
python tools/run.py geology                # one map
python tools/run.py moho gravity sediment  # several maps
python tools/run.py all                    # the whole series and the climate map
```

All outputs are written to `build/` (ignored by Git):

| Output | Example |
|---|---|
| Sheet | `igs_geologic_map_eurth.png` |
| Overlay | `eurth_geologic_overlay.png` |
| Layered sheet PSD | `Eurth_Geologic_Map_IGS.psd` |
| Layered overlay PSD | `Eurth_Geologic_Overlay.psd` |

Most maps take a few minutes. The geology, provinces, Moho, gravity and sediment
pipelines share one model chain and are the slowest.

---

## How a map is built

The scripts were written to run side by side in a single flat working folder and
refer to each other and to their data by file name. `tools/run.py` keeps that
arrangement without mixing the sciences in the repository:

1. **Stage.** Link every script and data file of the science folders into
   `build/`, unpack the `.gz` arrays, and put the climate files in `build/clim/`.
2. **Model** (where needed). Compute the map's field, for example
   `geo_model.py → prov_model.py → moho_model.py → grav_model.py → sed_model.py`.
3. **Sheet.** `<map>_map.py` draws the full sheet with Matplotlib on top of the
   shared IGS sheet engine (`tectonics/scripts/render_igs_flat.py`: base map, plate
   boundaries, frame, header).
4. **Layers.** `make_<map>_layers.py` rewrites the sheet script into
   `<map>_sheet_layers.py` and `<map>_overlay_layers.py`. Those draw each map
   element (colour field, contours, boundaries, labels, tables, title block) into its
   own transparent PNG.
5. **PSD.** `build_<map>_psd.py` assembles those PNGs into named, grouped Photoshop
   layers with `psd-tools`. The overlay PSD is then flattened into the overlay PNG.

`<map>_sheet_layers.py` and `<map>_overlay_layers.py` are generated files and are
therefore not stored in the repository.

---

## Sciences and data

### Tectonics — `tectonics/`
The plate model of Eurth: 13 plates, their boundaries classified as divergent,
convergent (subduction or collision) or transform, Euler poles and plate speeds.

| Step | Script | Output |
|---|---|---|
| Plate segmentation from the source drawing | `plates.py`, `seg.py`, `step2.py` | `pid.npy`, `fam.npy`, `land.npy`, `lab.npy`, `F.npy` |
| Boundary extraction and classification | `analyze.py`, `classify.py` | `raw.pkl`, `cls.pkl` |
| Euler poles and plate velocities | `euler.py` (boundary types, force-model speeds), `euler_forces.py` (poles from the torque of the forces, 22 December 2026), `speeds.py` | `euler.pkl`, `cls_e.pkl`, `euler_force_speeds.json`, `speeds.pkl`, `cls_v.pkl` |
| Sheets | `render_igs.py` (relief), `render_igs_flat.py` (flat, also the shared engine), `flat_4000.py`, `overlay.py` | sheet, overlay |

`F.npy` (plate id on a 4000 × 2000 grid) and `cls_e.pkl` (classified boundary
segments with Euler-pole velocities) are used by nearly every other map.
`render.py`, `render_e.py`, `render_e2.py` and `render_v.py` are the earlier draft
tectonic maps, kept for reference.

### Volcanology — `volcanology/`
`volc.json` is the volcano catalogue: arc, rift, hotspot, plateau, caldera and
intraplate volcanoes with activity levels, plus hotspot tracks, large igneous
provinces, swells and intraplate rifts. `volc_data.py` generates the catalogue
(including Mt Larun, Kalei). The Tazuaq plateau volcano was later appended directly
to `volc.json`, so **do not re-run `volc_data.py`** unless you add that entry back
or intend to rebuild the catalogue from scratch.

### Seismology — `seismology/`
`seismic_model.py` builds a synthetic earthquake catalogue (`quakes.npy`), seismic
source zones (`seis_zones.json`) and peak ground acceleration hazard (`hazard.npy`).
`tsunami_model.py` builds tsunami sources (`tsu_sources.json`), offshore amplitude
(`tsu_amp.npy`) and coastal run-up (`tsu_runup.npy`). The 2025 Kagerou earthquake
and tsunami are part of the catalogue.

### Geothermics — `geothermics/`
`heatflow_model.py` computes surface heat flow from the age of the oceanic crust
(plate cooling), tectonic setting and volcanism. It also produces the ocean-floor
age grid used by marine geology.

### Geomagnetism — `geomagnetism/`
`mag_model.py` computes magnetic anomalies: seafloor stripes from a polarity time
scale (`igpts.json`) combined with crustal age, and continental anomalies.

### Marine geology — `marine-geology/`
- `oceanage.npy` and `oceanmask.npy`: age of the oceanic crust and the extent of
  oceanic crust.
- `ridges.json`: spreading ridges and their rates.
- `sed_model.py`: total sediment thickness. On the ocean floor this is pelagic
  sediment that grows with crustal age, plus passive and active margins, deep-sea
  fans at the mouths of large rivers and trench fill. On land it follows the
  geologic province.

### Geology — `geology/`
- `geo_model.py`: 21 surface lithology/age units, derived from plate boundaries,
  distance to convergent and divergent margins, volcanoes and hotspots, relief,
  rivers and climate. Ocean floor is coloured by the period of crustal age.
- `prov_model.py`: groups the units into geologic provinces (shields, platforms,
  orogens by age, rifts, basins, large igneous provinces, ocean basins by age) and
  names the 40 largest after their host plate.
- `lore_basins.py`, `data/lore_basins.json`: sedimentary basins added under nine
  nations (Cruciastâda, Pentium, Erisoria, Adaptus, Charkov, Prymont, Iverica,
  Gallambria, Ionio) so that their reported oil reserves are geologically
  justified. Used by `geo_model.py` (basin fill), `prov_model.py` (basin
  province) and `sed_model.py` (sediment thickness).

### Crustal geophysics — `crustal-geophysics/`
- `moho_model.py`: crustal thickness from Airy isostasy of the topography, corrected
  by geologic province. Oceanic crust is 6–8 km, thickening under hotspots and
  plateaus.
- `grav_model.py`: free-air anomaly from bathymetry (plate cooling) and topography,
  partly compensated regionally, plus trench–arc pairs, ridges, swells, rifts,
  basins and post-glacial rebound.

### Economic geology — `economic-geology/`
- `min_model.py`: about 2 100 mineral deposits of 42 types (after the USGS
  descriptive deposit models: porphyry copper, greenstone gold, banded iron,
  sediment-hosted lead-zinc, magmatic nickel-PGE, laterites and bauxite,
  pegmatites, carbonatites, kimberlites, evaporites, salars, Spor Mountain-type
  volcanogenic beryllium and others), 49
  commodities in 9 groups and three size classes. Each type is placed where the
  geologic map, provinces, volcanoes, plate setting, sediments and climate favour
  it. Argis (Argic plate) and Aurelia (Aurelian plate) are richer; the North
  Aurelian Bauxite Province holds about 40% of Eurth's bauxite. Land far from any
  deposit is filled with the type best suited to the local geology. Also
  metallogenic provinces and marine minerals (nodule fields, seafloor sulphides,
  cobalt crusts).
- `data/minerals.json`: the deposit catalogue (position, type, size class,
  commodities, latitude and longitude) written by `min_model.py`. Manual moves
  requested for the lore are listed in `MOVES`. `data/minerals_base.json` is the
  approved catalogue: it is kept everywhere; in Ionio the deposits of the Texas-type basin
  are added to it. The `minerals-sheet` pipeline
  redraws the sheet from the catalogue without re-running the model.
- `oil_model.py`: petroleum basins from sediment thickness and provinces (producing,
  prospective, unexplored), giant fields sized by a Zipf law, PRMS reserves
  (1P/2P/3P), crude grade (IPI gravity, the Ionian Petroleum Institute's equivalent
  of API gravity, and sulphur), unconventional plays (oil sands, shale) and four
  benchmark crudes: Ionian Light Sweet (WTI-type, Ionio, Nuova Fortuna hub),
  Baie d'Ailénor Blend (Brent-type, Cruciastâda), Tull Sour (Dubai-type, Iverica)
  and Pentian Heavy (WCS-type, Pentium). Eurth's totals are calibrated on the
  Earth's (about 1 730 billion barrels of oil and 188 trillion m³ of gas proved),
  and lore discoveries are added on top (Dec 2026: Badger's Drift, a world-class
  mixed field of 25 Gboe 2P in Ionio's Midsomer Basin, whose fields are named after Midsomer Murders
  (the names are in the record; a new field takes the first free one of `ionio_field_names.json`), with
  Causton, the largest gas field of Ionio; Eurth total now about
  1 743 billion barrels and 190 trillion m³; the Bahia del Trébol Basin, with
  the largest field on the planet, assigned to Ymutz-Mizlan; every other unclaimed
  field within 370 km of a nation, on land or at sea, assigned to it, and the nations
  without a report calibrated to the wiki's 1P, `data/oil_wiki_1p_2026.json`; Eurth
  total about 1 987 billion barrels and 233 trillion m³; since 26 December 2026 the Paraia Basin goes on through the
  strait between Sunseong and Ide-Jima, over 4–9 km of sediments (a third of the extension is in Ide-Jima's waters; its eastern
  end is a choice, F106), and Sunseong's fields Gwaseong and Gwaseong North, before on
  the unclaimed mainland, lie there, with the same reserves); each nation, with its waters to
  200 nautical miles, is calibrated to its reported reserves.
  Open from the review of 26 December 2026: the dot of Sokwang covers the shore of the unclaimed mainland, though the field is at
  sea (F103); Gwaseong North now lies east of Gwaseong rather than north, and keeps its name until the owner decides (F104).
- `data/oil_reported_2026.json`: reported reserves and production of the nations
  (Eurth wiki) and the IGS targets. `data/nations.geojson`: the outlines of all
  125 nations from the interactive map (eurth-map/public/nations.geojson), used by
  the oil sheet for land and, out to 370 km, for offshore zones; Table 2 lists the
  reporting nations and the largest holders that report nothing.
  `data/nations_2026.png` and `.json`: the older raster read off the political map of
  14-12-2026, still used only by the lore basins of the geologic model.
  `data/territories.json`: Ionio, its RP expansion and Aldace's expansion.
  `data/map_labels.json`, `data/map_places_2026.json`: sea and town names.
  `data/oilgas.json`: the field catalogue written by `oil_model.py`.

**SIM 2026–14b, coal, uranium and thorium** (`coal_model.py`, `coal_map.py`,
`make_coal_layers.py`, `build_coal_psd.py`):
- Coal basins on the sedimentary cover (Paleozoic, Mesozoic, Cenozoic) where it is
  0.6–9 km thick, picked by a noise field for the patchy coal swamps of the past, plus
  thrust-folded coal measures at the foot of old fold belts. Rank from age and burial:
  lignite and sub-bituminous in Cenozoic basins, sub-bituminous and bituminous in the
  Mesozoic cover, bituminous and anthracite in the Paleozoic cover. Peatlands of cold
  lowlands are shown but not counted.
- Reserves in 1P / 2P / 3P, calibrated on the Earth: 1 074 Gt proved, 70% hard coal; with Poja's lore figure (12.5 Gt
  proved, set on 24 December 2026 after the calibration) the world's total was 1 085 Gt, and it is 1 084 Gt, 69% hard coal, since Kalei's coal went back to its lore figure (1 January 2027).
  Lore coal basins (`LORE_COAL`: Poja, Tagmatium, Aurora with its northern Cashari
  mountains, Garindina with the Black Mountains Coalfield) are major producers.
- Uranium deposits after the IAEA types (unconformity, sandstone roll-front,
  granite-related, calcrete, IOCG by-product from SIM 2026–13), 6.08 Mt U identified
  below 130 USD/kg, as on the Earth, plus the lore figures of Kalei (724 kt) and Ionio (750 kt), 1 January 2027: 7.04 Mt; lore deposits in `LORE_U` (Sunseong, Poja, Ionio, Tazuaq, Pentium, Tagmatium).
- Thorium, with its own symbol: monazite placers (from the heavy-mineral sands of
  SIM 2026–13 and river sands below shields), carbonatites (from SIM 2026–13) and
  veins in old orogenic belts, 6.4 Mt Th; lore deposits in `LORE_TH` (Ionio).
- Nations as on the oil sheet: `oil_model.py` writes `data/nations_oil.json` with the
  names of `nations.npy`. `data/coalu.json`: basins, deposits and statistics.

**SIM 2026–15, geothermal resources** (`geot_model.py`, `geot_map.py`,
`make_geot_layers.py`, `build_geot_psd.py`), after the maps of geological surveys and
of the International Geothermal Association:
- Temperature at 3 km from the heat flow (SIM 2026–5), surface temperature and a
  thermal blanket in thick sediments (k = 2.0–2.5 W/m/K), in the classes low (60–90 °C),
  medium (90–150 °C) and high enthalpy (> 150 °C).
- Resource areas: hot sedimentary aquifers, hot dry rock (EGS) in radiogenic granites
  near the uranium and thorium of SIM 2026–14b, geopressured zones of deep basins.
- Fields from land volcanoes, young volcanic rocks, rifts, hot fault zones and hot
  aquifers: producing, under exploration or prospective; installed capacity calibrated
  on the Earth (16 GW), potential of the identified fields 120 GW; lithium brines flagged. With Moritzhafen back
  (2 January 2027) the totals are 17.6 and 123 GW.
- Surface manifestations: geysers, fumaroles, hot springs, mud pools.
- Lore fields in `LORE_GEO` (Baltica's Visagris, Kíziáuke's islands, Aurora near
  Florentia and the Arcadian Keys, Esonice's Nanzan) and Esonice's hot springs. `data/geothermal.json`: fields, manifestations and statistics.

**SIM 2026–16, hydrogeology** (`hydro_model.py`, `hydro_map.py`, `make_hydro_layers.py`,
`build_hydro_psd.py`): the geological part only, which does not change with climate,
after the international legend of IAH/UNESCO (1995):
- Blue: intergranular (porous) aquifers in alluvium, sands and sandstones; green:
  fractured and karst aquifers in carbonate cover, volcanic and folded rocks; brown:
  minor aquifers in crystalline and metamorphic rocks, and rocks essentially without
  groundwater (permafrost and the driest shields). Productivity from the thickness of
  the sediments (SIM 2026–12).
- Major aquifer systems (porous aquifers over 120 000 km²), named and outlined;
  stored groundwater in the upper 2 km calibrated on the Earth (22.6 million km³).
- Brackish groundwater in dry climates and seawater intrusion on coasts of dry and
  Mediterranean climates (Köppen map); karst, thermal (SIM 2026–15) and mineral springs.
- Lore: Esonice's limestone karst and its springs.
- Recharge is left to the IOAA Climate Atlas (Plate 2c). `data/hydro.json`: systems,
  springs, intrusion sites and statistics.

**SIM 2026–17a, expected shaking** (`shaking_model.py`, `shaking_gmpe.py`, `shaking_core.c`,
`shaking_map.py`, `make_shk_layers.py`, `shk_extra_overlays.py`, `build_shk_psd.py`), sheet 1 of 2
of SIM 2026–17, a probabilistic seismic hazard model after the USGS National Seismic Hazard Model:
- Sources: the boundary samples, source zones and maximum magnitudes of SIM 2026–4. Rates by
  moment balance (rigidity × coupling × seismogenic area × slip rate), spent as a truncated
  Gutenberg–Richter distribution (b = 1, M 5 to the zone maximum): megathrusts down-dip at
  three depths, in-slab sources at 50, 120 and 230 km, collision belts, transforms, rifts and
  ridges, volcanic swarms, and an areal intraplate background (2 × 10⁻⁷ M ≥ 5 a year per km² on
  land). The whole Eurth has about 14 M ≥ 7 and one M ≥ 8 a year, as the Earth.
- Ground motion: one functional form fitted to shallow-crust medians on firm rock
  (Vs30 = 760 m/s), with subduction interface and in-slab terms; rupture length after Wells and
  Coppersmith (1994); epsilon truncated at 3σ.
- Hazard curves integrated in C on a 0.5° grid and at every national capital
  (`data/capitals_2026.json`, from the interactive map): PGA with 10% and 2% probability of
  exceedance in 50 years, spectral acceleration at 0.2 s and 1.0 s with 2% in 50 years.
  `data/shaking.npz` holds the four grids (g); `data/shaking.json` the capitals and the nations
  (share of land at 0.4 g and more). Needs `nations.npy` from the `oilgas` pipeline.

**SIM 2026–17b, faults and site conditions** (`faults_model.py`, `faults_map.py`, `make_flt_layers.py`,
`flt_extra_overlays.py`, `build_flt_psd.py`), sheet 2 of SIM 2026–17, after the USGS Quaternary Fault
and Fold Database and the global Vs30 map:
- Faults on land that take up the plate motion of SIM 2026–1 near each boundary: main traces and
  splays of transforms, imbricate thrusts of collision belts, the border faults of rifts (at most
  8 mm a year), forearc and arc-parallel faults above subduction zones, normal faults of the
  intraplate rifts, and slow intraplate faults on old orogenic belts. Each has a kind, slip rate,
  length, maximum magnitude (Wells and Coppersmith, 1994), most recent movement (by slip rate and
  the earthquakes of SIM 2026–4) and a name from the nearest city of the map (`data/cities_2026.json`).
- Vs30 from the geologic units of SIM 2026–8, adjusted for relief, lowlands, valley alluvium and
  deltas; NEHRP site classes A to E; the site coefficient F_PGA (ASCE 7-16) on the PGA of sheet 1;
  the PGA at the surface. `data/faults.json` holds the faults and the capitals, `data/site.npz` the
  Vs30, F_PGA and surface PGA grids (0 at sea and on ice). Needs `shaking.npz` (sheet 1).

**SIM 2026–18, volcanic hazards** (`volchaz_model.py`, `volchaz_map.py`, `make_vh_layers.py`,
`vh_extra_overlays.py`, `build_vh_psd.py`), after the USGS Volcano Hazards Program:
- Threat ranking of every volcano of SIM 2026–2 by the NVEWS method (Ewert and others, 2005,
  2018): hazard score (kind, largest eruption, recurrence, pyroclastic flows, lahars, lava,
  tsunami, sector collapse, snow and ice, unrest) × exposure score (people within 10 and 30 km,
  air traffic within 300 km, air routes, infrastructure, populated islands); five levels with the
  NVEWS thresholds. People: each nation's population (`data/population_2026.json`, from the
  interactive map) spread 40% over its land and 60% over its cities.
- Ashfall: every eruption from VEI 3 to the volcano's largest, with the areas under 1 and 10 cm
  and the ash-cloud extents of Earth's eruptions, carried by the 250 hPa winds of IOAA Plate 3c in
  January and July; annual probability of 1 cm of ash; days a year with ash at cruise altitude, in fans
  about the mean wind (the lowest class covers 10.0 % of the globe and 43 % has no ash; F110, F127).
- Air routes: great circles between the capitals of nations of 8 million people or more, ranked
  by a gravity model; each route's days a year with ash and the volcano that threatens it most.
- Pyroclastic-flow zones (5 to 80 km by largest VEI) and lahar paths (steepest descent from the
  summit) of the volcanoes on land; two insets with the hazard zones of the first two volcanoes.
  `data/volchaz.json`: volcanoes, scores, levels, zones, routes; `data/volchaz.npz`: ashfall
  probability, ash aloft and population grids.

**SIM 2026–19, landslides, subsidence and liquefaction** (`ground_model.py`, `ground_map.py`,
`make_gf_layers.py`, `gf_extra_overlays.py`, `build_gf_psd.py`), after the USGS Landslide Hazards
Program and the global models behind the USGS Ground Failure product:
- Landslide susceptibility (after Stanley and Kirschbaum, 2017): hillslope from the local relief of
  the IOAA elevation model, rock strength from SIM 2026–8, annual rainfall (IOAA Plate 2a) and the
  distance to the active faults of SIM 2026–17b; five classes.
- Earthquake-triggered landslides (Nowicki Jessee and others, 2018) and liquefaction (Zhu and
  others, 2017) under the PGA of SIM 2026–17a (2% in 50 years, at the surface) with the Vs30 of
  SIM 2026–17b, as the share of the ground affected.
- Subsidence in mm a year: groundwater pumping under towns on the porous aquifers of SIM 2026–16
  (faster in dry climates and on young clays), the oil and gas fields of SIM 2026–14a, compaction
  of deltas; people as on SIM 2026–18. Tables: the cities with the fastest subsidence and the
  nations most exposed. `data/ground.npz` holds every grid, `data/ground.json` the tables.

**SIM 2026–20, physiographic provinces** (`physio_model.py`, `physio_map.py`, `make_ph_layers.py`,
`build_ph_psd.py`), after Fenneman's map of the physical divisions of the United States:
- Landform of every 10 km cell from the elevation and local relief (35 km window) of the IOAA
  elevation model, the rocks of SIM 2026–8 and the sediments of SIM 2026–12: ranges, uplands,
  plateaus, volcanic plateaus, interior plains, basins, coastal plains, shields, ice; smoothed over
  about 250 km.
- Provinces: connected regions of one landform on one continent of the political map
  (`data/continents_2026.json`), the small ones merged into a neighbour; sections: large provinces
  cut into two to four parts; divisions: the provinces of one kind on one continent.
- Names from the cartographers' labels of ranges, deserts and seas (`data/geo_names_2026.json`),
  else from the continent or subcontinent and the compass. `data/physio.json` lists divisions,
  provinces and sections; `data/physio.npz` holds the rasters.

**SIM 2026–21, surficial geology and karst** (`surficial_model.py`, `surficial_map.py`, `make_sf_layers.py`,
`sf_extra_overlays.py`, `build_sf_psd.py`), after the USGS maps of surficial materials and of karst:
- Twelve surficial materials: alluvium along the rivers of the political map and on the Quaternary
  alluvium of SIM 2026–8, alluvial fans at dry mountain fronts, lake and playa deposits (with the
  glacial lakes of IOAA Plate 11 and the playas of Plate 19), deltas and coastal deposits, dune sand,
  loess (downwind of the glacial ice and of the deserts), glacial till and outwash (inside and at the
  margin of the ice of the last glacial maximum), volcanic deposits, thick residuum where the climate
  is warm and wet, thin residuum and bare rock, ice.
- Karst: carbonate rocks of the karst aquifers of SIM 2026–16 (Esonice's limestone included) by
  climate, evaporite karst in dry basins, volcanic pseudokarst in young basalts; main caves at the heart
  of the largest karst areas, their length and depth from the area, the rainfall and the relief.
- Depth to bedrock (after Pelletier and others, 2016) and thickness of the Quaternary deposits.
  `data/surficial.npz` holds the rasters, `data/surficial.json` the shares and the caves.

**SIM 2026–22, permafrost and glacial geology** (`glacial_model.py`, `glacial_map.py`, `make_gl_layers.py`,
`gl_extra_overlays.py`, `build_gl_psd.py`), after the IPA Circum-Arctic map of permafrost and the
maps of the last ice sheets:
- Permafrost: continuous, discontinuous and sporadic as on IOAA Plate 8b (mean annual ground
  temperature: air temperature plus the insulation of the snow), isolated patches up to 0.5 °C;
  relict subsea permafrost on the shelves that were frozen land at the glacial maximum (Plate 11);
  ground-ice content from the surficial materials of SIM 2026–21; active layer by Stefan's equation.
- Last glaciation (Plate 11): ice limit with its end moraines, recessional moraines 150 and 400 km
  inside it, drumlin fields aligned with the flow of the ice over till, eskers, glacial and pluvial
  lakes; present glaciers. Tables: the ice sheets of the glacial maximum and permafrost by nation.
  Needs `surficial.npz` (SIM 2026–21). `data/glacial.npz` holds the rasters, `data/glacial.json`
  the landforms and the tables.

**SIM 2026–23, soils** (`soils_model.py`, `soils_map.py`, `make_so_layers.py`, `so_extra_overlays.py`,
`build_so_psd.py`), after the Global Soil Regions map of the USDA-NRCS and the World Reference Base:
- The twelve orders of Soil Taxonomy keyed in turn: Gelisols on the permafrost of SIM 2026–22, Histosols
  on peat and in flooded lowlands, Spodosols under boreal and conifer forest on sandy drift, Andisols on
  volcanic deposits, Oxisols on the thick residuum of humid tropical shields, Vertisols on clayey lowlands
  with a dry season, Aridisols where the climate is arid, Ultisols in warm humid climates, Mollisols under
  grassland and on loess, Alfisols under deciduous forest, Inceptisols on young slopes and in the tundra,
  Entisols on dunes, young alluvium and thin regolith; rock outcrop, shifting sand and ice. Each with its
  WRB reference groups and its share against Earth's.
- Agricultural suitability for rain-fed crops (after FAO GAEZ v4) from the soil, the frost-free season
  (IOAA Plate 14), the aridity (Plate 2a), the slope and the depth to bedrock; soil organic carbon in the
  upper metre (after SoilGrids); soil moisture regimes (aridic, ustic, xeric, udic, perudic, aquic).
  Needs `surficial.npz` (SIM 2026–21) and `glacial.npz` (SIM 2026–22). `data/soils.npz` holds the rasters,
  `data/soils.json` the shares and the table of farmland by nation.

**SIM 2026–24, lithospheric thickness** (`lab_model.py`, `lab_map.py`, `make_lab_layers.py`,
`lab_extra_overlays.py`, `build_lab_psd.py` in `crustal-geophysics/scripts`), the companion of the Moho
map (SIM 2026–10):
- Depth of the lithosphere–asthenosphere boundary. Oceans: the plate-cooling model on the age of the
  ocean floor (11 km × √age, levelling off near 100 km). Continents: the thickness of each geologic
  province of SIM 2026–9 (deep keels under the shields and platforms, thin lithosphere under the young
  orogens and rifts) combined with the conductive thickness from the heat flow of SIM 2026–4; thinned over
  the hotspots and the large igneous provinces; margins thinning to the ocean over 300 km.
- Small maps: thickness of the lithospheric mantle (LAB − Moho), effective elastic thickness Te, mantle
  temperature at 100 km. Tables: thickness by province type and the ten deepest cratonic roots.
  Needs `provinces.npy`, `moho.npy`, `heatflow.npy` and `oceanage.npy`. `data/lab.npz` holds the rasters
  (not to be confused with the plate labels `lab.npy` of `tectonics/`), `data/lab.json` the tables.

**SIM 2026–25, bathymetry and undersea features** (`bathy_model.py`, `bathy_map.py`, `make_bathy_layers.py`,
`bathy_extra_overlays.py`, `build_bathy_psd.py` in `marine-geology/scripts`), modelled on the GEBCO grid:
- Depth. The base map paints five depth zones (0–200, 200–1 000, 1 000–4 000, 4 000–6 000 m and deeper),
  read from its colours (the dark, antialiased coast line is skipped and filled from the water round it,
  and specks of the hadal colour along the coasts are dropped); every pixel stays in its zone. Inside the
  zone the depth follows the plate-cooling curve on the age of the ocean floor (Stein and Stein, 1992),
  the shelf, slope and rise, the trenches along the subduction zones, the axial highs of the ridges, the
  fracture-zone troughs, the hotspot swells and seamounts, the oceanic plateaus and abyssal hills.
- Undersea features named after the IHO-IOC rules (B-6): a specific term from a nearby name of the map
  (ocean, sea, nation, land feature), then the generic term. Mid-ocean ridges and rises (by ocean, or by
  the plate pair), trenches and their deeps (after the nation on the landward side), abyssal plains,
  plateaus, seamount chains (by hotspot), fracture zones; the map's DragonRyders Deep is kept.
- Small maps: seafloor geomorphic provinces (after Harris and others, 2014), gradient, residual depth.
  Tables: the deepest trenches and the oceans (each with its marginal seas). `data/bathy.npz` holds the
  rasters (depth in m, zone, provinces, gradient in hundredths of a degree, residual depth), `data/bathy.json`
  the features and the tables.

**SIM 2026–26, palaeogeography** (`paleo_model.py`, `paleo_map.py`, `make_paleo_layers.py`,
`paleo_extra_overlays.py`, `build_paleo_psd.py` in `tectonics/scripts`), after the palaeogeographic atlases
of Scotese and Blakey, on the plate model (`euler.pkl`, `F.npy`), the geologic provinces and the ages of the
ocean floor:
- The blocks are the continents with their shelves and margins (connected continental crust; small
  fragments travel with the nearest continent): Aurelia with Argis and Alharu, Europa, Antargis, Marenesia,
  Thalassa.
- No ocean floor is older than about 180 Ma, so at 200 Ma the continents formed one supercontinent. It is
  rebuilt by fitting the passive margins of each block to those already placed (a search over poles and
  angles, then refined; overlap penalised), Europa first, and set in a palaeomagnetic frame (astride the
  equator at 200 Ma, farther south at 300 Ma). Each block then moves to the present along the shortest
  path of rotation, from the time the oldest ocean floor along its margins formed.
- Relief from the base map, without the ranges not yet formed (Cenozoic ones before 50 Ma, Mesozoic ones
  before 100 Ma); the Palaeozoic orogens as young ranges at 300 Ma; epicontinental seas at 100 and 50 Ma;
  ice over the polar land at 300 Ma and on Antargis at 50 Ma.
- Main map 200 Ma; small maps 300, 100 and 50 Ma; tables of the break-up chronology and of palaeolatitudes.
  A model, not canon. `PALEO_CACHE=FILE` reuses the fitted rotations while working on the drawing.
  `data/paleo.npz` holds the four maps and their blocks, `data/paleo.json` the labels and the tables.

**Joint IGS–IOAA Map 2026–1, groundwater resources** (`gw_model.py`, `gw_map.py`, `make_gw_layers.py`,
`gw_extra_overlays.py`, `build_gw_psd.py` in `economic-geology/scripts`), in the style of the WHYMAP map of
the groundwater resources of the world (BGR and UNESCO, 2008), the synthesis of SIM 2026–16 and IOAA Plate 2c:
- Three hydrogeological settings: major groundwater basins (the porous aquifer systems of SIM 2026–16),
  areas of complex hydrogeological structure (karst, fractured and smaller porous aquifers), areas of local
  and shallow aquifers; each shaded by the recharge of Plate 2c in the five WHYMAP classes (< 2, 2–20,
  20–100, 100–300, > 300 mm a year); saline groundwater; rivers; basins numbered.
- Small maps: recharge, renewable groundwater per person by nation (populations of the interactive map),
  transboundary aquifer systems (basins shared by two or more nations). Tables: the twelve largest basins
  and the nations with the most renewable groundwater. Needs `hydro_cls.npy`, `hydro_sys.npy`,
  `hydro_brack.npy`, `hydro.json` (SIM 2026–16) and `clim/ioaa_recharge.npz`. `data/gw.npz` holds the rasters,
  `data/gw.json` the basins and the nations.

**SIM 2026–27, river basins and discharge** (`basins_model.py`, `basins_map.py`, `make_bas_layers.py`,
`bas_extra_overlays.py`, `build_bas_psd.py`, with `basin_hydro.py`, the numba flow-routing helpers of the
relief trial, in `topography/scripts`):
- Drainage: the land elevation of the IGS base map with the rivers of the political map cut 120 m into it,
  routed to the sea by priority-flood with breaching and D8 flow directions. Sinks: the ocean, and the
  inland waters of arid lands or larger than 300 000 km² (endorheic basins); lakes in humid lands overflow.
  Ice sheets feed no rivers and are left out of the basins.
- Discharge: the runoff of IOAA Plate 2c accumulated down the network (m³/s). Regimes after Pardé from a
  monthly snowpack (degree-day) on the monthly precipitation and temperature of the IOAA atlas: glacial,
  nival, nivo-pluvial, pluvial oceanic, tropical and Mediterranean, intermittent.
- Names: the two rivers the political map names (Golden R., R. Fiaru; `data/river_names_2026.json`); the
  others provisionally after the city at the mouth, or the nation or land feature there (marked *).
- Main map: the forty largest basins, divides, endorheic areas, rivers by discharge; small maps: runoff,
  regimes, ocean drainage; tables: the largest rivers by discharge, river water to each ocean.
  `data/basins.npz` holds the rasters, `data/basins.json` the rivers, the lakes and the tables.

**SIM 2026–28, lakes and wetlands** (`lakes_model.py`, `lakes_map.py`, `make_lw_layers.py`,
`lw_extra_overlays.py`, `build_lw_psd.py`), after the Global Lakes and Wetlands Database and HydroLAKES:
- Lakes: the inland waters of the base map larger than 150 km². Origin (after Hutchinson, 1957) from the
  geology: volcanic near the volcanoes of SIM 2026–2, tectonic in rifts and along plate boundaries, glacial
  inside the ice of the last glacial maximum (SIM 2026–22), coastal lagoons, interior basins, fluvial.
  Maximum and mean depth from depth–area relations by origin, deepened by the relief round the lake;
  volume; open or closed (and saline) after the drainage of SIM 2026–27; Amber Lake open through the
  Canamo link. Names of the map kept (Chenshas Lake, Amber Lake; Lake Sinora in Tavok from the lore of
  the Sinora caldera), the others provisional after the city near the lake (marked *).
- Wetlands: peatlands (Histosols, the peat of SIM 2026–23 and the mires of the cool humid lowlands),
  freshwater marshes and swamps, floodplain wetlands, deltas, mangroves, saline marshes and playas.
- Small maps: share of the land under lakes and wetlands, carbon in the peatlands, the lakes by origin and
  size. Needs `soils.npz`, `glacial.npz`, `surficial.npz` and `basins.npz`. `data/lakes.npz` holds the
  rasters, `data/lakes.json` the lakes, the wetland areas and the nations.

**SIM 2026–29, flood hazard** (`flood_model.py`, `flood_map.py`, `make_fl_layers.py`, `fl_extra_overlays.py`,
`build_fl_psd.py` in `topography/scripts`), after the USGS/FEMA flood zones (1% and 0.2% a year) and the
global flood maps of the JRC and GLOFRIS:
- River floods: the 100- and 500-year discharge is the mean discharge of SIM 2026–27 times a growth factor
  that rises with the variability of the rain (IOAA Plate 2b), the tropical cyclones (Plate 10) and the
  snowmelt regimes, and falls with the size of the basin (large basins smooth their floods); the rise of the
  stage by the hydraulic geometry of rivers (depth ~ 0.27 Q^0.39); flooded where the height above the
  nearest river (HAND) is less than that rise, near the channel. Coastal floods: the 100-year storm surge
  of IOAA Plate 10b (extratropical surges elsewhere) and half the tide over low coasts joined to the sea.
- Small maps: the main cause (snowmelt and ice jams, monsoon, tropical cyclones, frontal rain, flash floods,
  storm surge), the growth factor along the rivers, the surge on the coasts. Tables: the greatest river floods,
  flood-prone land and cities by nation. `FLOOD_K` (default 4) scales the stage to the 10-km grid. Needs
  `basins.npz`, `basins.json` and `lakes.npz`. `data/flood.npz` holds the rasters, `data/flood.json` the tables.

**SIM 2026–30, land cover and land use** (`landcover_model.py`, `landcover_map.py`, `make_lc_layers.py`,
`lc_extra_overlays.py`, `build_lc_psd.py`), after the USGS National Land Cover Database and the human
footprint of Venter and others (2016); the human side of the biomes of IOAA Plate 6:
- People: each nation's population (`population_2026.json`), 60% in the cities of the political map
  (capitals weighted three times), the rest spread over the land by the agricultural suitability of
  SIM 2026–23, the climate, the rivers, coasts and nearness to the cities.
- Land use: built-up land round the cities at 2 800 people a km²; cultivated crops where the soil is
  suitable and the land is in demand; pasture and rangeland on the grazed grasslands and shrublands.
  Elsewhere the natural cover of the biomes, the wetlands of SIM 2026–28, lakes, ice and barren land.
- Small maps: population density, human footprint (0–50), forest cover. Tables: land cover against the
  Earth, farmland and forest of the nations with the most cultivated land. A model, not a survey: a nation's
  own figures take its place. Needs `soils.npz`, `lakes.npz` and `basins.npz`. `data/landcover.npz` holds the
  rasters, `data/landcover.json` the classes and the nations.

**SIM 2026–31, multi-hazard map** (`multihazard_model.py`, `multihazard_map.py`, `make_mh_layers.py`,
`mh_extra_overlays.py`, `build_mh_psd.py` in `seismology/scripts`), after the Natural Disaster Hotspots of
Dilley and others (2005) and the INFORM Risk Index:
- Six hazards scored 0–10 on fixed thresholds of their intensity: earthquakes (PGA 10% in 50 years with the
  site amplification, SIM 2026–17a/b), volcanoes (ashfall and the reach of the volcanoes by threat level,
  SIM 2026–18), tsunamis (500-year run-up over the low coasts, SIM 2026–4b), tropical cyclones (100-year
  wind, IOAA Plate 10b), floods (the 100- and 500-year zones of SIM 2026–29), landslides (susceptibility and
  earthquake-triggered landslides, SIM 2026–19).
- Index: half the highest score and half the mean of the three highest, in five classes; hotspots where
  two or more hazards reach 6. Small maps: number of high hazards, main hazard, people exposed (SIM 2026–30).
  Tables: the most exposed cities with the score of each hazard, people at risk by nation. The last sheet of
  the plan's series; it reads the other hazard maps, so rebuild it after them. `data/multihazard.npz` holds
  the index, the counts, the main hazard and the six scores, `data/multihazard.json` the tables.

**SIM 2026–32, hydropower potential** (`hp_model.py`, `hp_map.py`, `make_hp_layers.py`, `hp_extra_overlays.py`,
`build_hp_psd.py` in `topography/scripts`), after the World Atlas of Hydropower & Dams, the stream-reach assessment of
Kao and others (2014) and the global potential of Hoes and others (2017):
- Gross theoretical potential, ρ g Q Δh cell by cell along the drainage and discharge of SIM 2026–27, rivers of
  1 m³/s or more, ice sheets left out: 19,787 TWh a year (2,257 GW), about half the Earth's
  39 000 TWh from half its runoff. Technical potential, 40 % of the gross (the Earth's ratio) on rivers of 2 m³/s
  or more outside ice and protected areas: 6,975 TWh a year.
- The 60 largest hydropower reaches: rivers of 50 m³/s or more ranked by the power of their fall over about 80 km,
  at least 250 km apart, installed capacity from the capacity factor of the river regime (181 GW).
  Small maps: technical potential of the 40 great basins, pumped-storage terrain (relief within about 30 km),
  river regime with typical capacity factors. Tables: the 15 largest reaches, potential by nation with the
  main basin. Rebuild it after `riverbasins`. `data/hydropower.npz` and `data/hydropower.json`.

Lore requests (community, Dec 2026) are added only where the geology allows them,
after the model's own deposits and fields, so nothing else moves:
- Minerals, `LORE_ADD` and `LORE_MOD` in `min_model.py`: Kongsberg-type silver veins
  at Umikyo (Mikochi); an Olympic Dam-type iron oxide-copper-gold deposit and dune
  silica sand in the Gimyong desert and, in its old volcanic basement, a massive
  sulphide (Cu-Zn-Ag-Au-S), a nickel-copper and a lithium pegmatite deposit (Sunseong); world-class jadeite (Hpakant type)
  and epithermal gold (Hishikari type), orogenic gold and a Cu-Au-Mo porphyry in
  Esonice; world-class orogenic gold by the Kojoyi Canyon near O'polis (Orioni).
  Kalei: world-class iron in both Proterozoic shields (Hamersley type), Greenbushes-type
  lithium and Mount Weld-type rare earths in the southeast, Mn-Fe-P in the river basin.
  Marchyydion: world-class orogenic gold (Sukhoi Log type) and a medium one.
  Sonnenland: world-class native copper in flood basalts (Keweenaw type).
  Kíziáuke: Cu-Mo-Au porphyry, epithermal Au-Ag-S and back-arc Sn-W on the mainland;
  construction basalt (new commodity), Fe-Mn crusts, guano phosphate, seafloor
  sulphides and a nodule field around its islands (`CRU`, `SMS` and nodules can also
  take lore additions).
  Aurora: rift evaporites, red-bed copper, SEDEX lead-zinc, interior iron and gold, Hei Sea
  seafloor sulphides.
  Tazuaq: desert salt flats and clays. Baltica: Visagris arc (porphyry, epithermal, pumice
  and tuff as new commodity Pm), northern skarn, world-class Ferrefaalerhafen porphyry.
  Tagmatium: mercury (new commodity Hg), magnetite skarn, silver, pyrite, northern iron and
  karst bauxite.
  World-class labels that would overlap try the other corners of the symbol.
- Oil and gas, lore section of `oil_model.py` (own random stream): three Chidama Sea
  gas fields off eastern Esonice; the Rivdon basin extended through the Saeida
  Strait onto Ayubi (one small field, Alhafa North); a new Kezanoi Basin with seven
  offshore fields for Poja, Baltica and Neusrya and one onshore field on Poja's
  coastal plain (Prokupcevo Plain).
  Kalei's offshore basin is gas-prone (four fields turned from oil to gas).
  Tagmatium: new Ranke and Kosscow offshore basins (four fields) within its reported total.
  Marchyydion: a gas-prone Arctic basin in its northern bay and a small Amber Lake field.
  Sonnenland (missing from the GeoJSON, added by hand as its island): a small offshore basin.
  Aurora: a new offshore Tavares rift basin (three fields).
  Baltica: a new offshore Kauni-Havenburg basin (four fields).
  Tazuaq (prospective NPC, no outline yet): four offshore fields off its western coast, by hand.
  Garindina: a gas-prone Black Mountains Foothills Basin (four onshore fields, about 1.5 trillion m³ 2P).
  Cherkessk: three fields on the eastern margin of the Eebay Basin at Xishxue (onshore oil, offshore mixed and gas),
  added after the calibration: 4.9 billion barrels of oil (1P) and 1.4 trillion m³ of gas (2P), about 0.6 million bbl/day.
- `economic-geology/data/lore_requests.json` lists every request and its status
  (uranium is mapped on SIM 2026–14b).

### Climatology — `climatology/`
The Köppen–Geiger climate map of Eurth, with 30 classes.

| File | Content |
|---|---|
| `classes.py` | Class codes, names and colours |
| `classify.py` | Base classification from the source climate map |
| `addclim.py` | Elevation, latitude and ocean-current rules (`ocean_currents.png`) |
| `emod.py`, `topo_diff2.py`, `lapse.py` | Update after topographic edits (altitude effects) |
| `build.py`, `build2.py` | Write the layered climate PSD from the template `src.psd` |
| `colo.py` | Updates the colophon (date and link) |
| `koppen_edition.py` | A new edition of the Köppen–Geiger Climate Map (Map-Archive `Eurth/`) from `cls3.npy`: class layers rewritten, colophon date set (`python koppen_edition.py 19122026 23122026 23rd 2026`) |
| `cls0.npy`, `cls1.npy`, `cls2.npy` | Base, rule-based and previous class grids (8000 × 4000); `cls3.npy` (in `data/`) is the map of record |
| `lv_new.npy` | Current topographic band of each pixel |
| `land.npy`, `legmask.npy` | Land mask and legend area |

`cls3.npy` (the Köppen map of record, revised on 22 December 2026) and `lv_new.npy` are also read by the geology model.

Planetary temperature: `ebm.py` (seasonal two-dimensional energy-balance model),
`ebm_inputs.py` (Earth and Eurth geography on a 2° grid) and `ebm_eurth.py` (Eurth
values as observed Earth values plus the model difference between the two
geographies). Eurth's 1991–2020 global mean is about 15.1 °C, 0.8 °C warmer than
the Earth (15.3 °C before review H6 added the ice under the old legend box).

### Topography — `topography/`
- `data/newmap_base.png`: physical base map (relief, sea floor, rivers) rendered
  from the current Eurth political map. It is the background of every IGS sheet.
- `data/geo_rivers8.npy`: river network at 8000 × 4000.
- `scripts/relief/`: the relief pipeline used to refine the topography of the base
  map (DEM construction, tectonic uplift, flow routing and river carving, band
  layers).
- `scripts/map-editing/`: tools used for specific edits to the layered political map
  (regional restorations, plateaus, rivers, the biome layer, merging edits).

The `topography/` scripts operate on the full layered political map (PSD), which is
not part of this repository; they are kept as documentation of how the topography
was edited.

---

## Building on GitHub

The workflow **Rebuild the maps** (`.github/workflows/rebuild-maps.yml`) runs the pipelines on a GitHub runner and
publishes the sheets, overlays and PSDs to Map-Archive. Start it from the Actions tab with the maps to build (`all`,
`igs`, `atlas` or names), the number of steps side by side (`--parallel`, default 3) and whether to publish. It needs
the repository secret `MAP_ARCHIVE_TOKEN`. Locally, `python tools/run.py --parallel 2 igs` does the same build with the
drawing steps (layers, PSDs) of each sheet running beside the next models, each started only when there is memory.

The PSDs are made by default (`psd` on); `archive_branch` names the Map-Archive branch the results are pushed to: a
review branch (the default, `rebuild-review`) holds a rebuild until it has been reviewed, and is then merged into
`main`; the workflow pushes to `main` only with `allow_main` ticked. The log artifact keeps the data files the build changed in this repository (`data-changed.tar`, to be committed
back by hand) and the main fields (`fields/`: temperature, rain,
snow, tornadoes, nations, coal and the arrays of Tavok's lock). A build that stops half way still publishes what it made,
marked INCOMPLETE, but never to `main`. The changed data also go to a branch of
this repository, `rebuild-data-RUN`, to be reviewed and merged by hand (without its `rebuild/` folder).

**A build from an empty `build/` folder** (24 December 2026). Until then every build ran in a folder kept from earlier
runs, and two of its files had never been in the repository, so a fresh build (on GitHub, or after the workspace was
reset) stopped at once:
- `nations.npy`, the nations raster: the Köppen revision and the climate plates read it before `oil_model.py` makes it,
  and `oil_model.py` reads the geology, which reads the ice of the last glacial maximum (Plate 11), which reads it.
  `nations_bootstrap.py` (first step of `ioaa-koppen`) breaks the loop: if the file is missing it makes it with
  `oil_model.py`'s own code, on the geology run without the glacial deposits (they do not change land, ice or lakes,
  all the raster reads); `oil_model.py` writes it again later and the workflow prints whether the two agree.
- `ebm_fit.json`, the fitted parameters of the energy-balance model, and `ebm_results.json`, made from it:
  the first calibration's file was lost with the working folder, and its script was never kept. `ebm_calibrate.py`
  reconstructs it from what the published Plate 1a shows (global mean 15.14 °C, land minus ocean, annual range over
  land) and, with less weight, from the means it first gave and the Earth's normals. With it Plate 1a comes back as
  published: 99.3 % of the planet in the same 5 °C class of annual mean and 98.1 % in the same class of annual range
  (land 98.3 and 95.9 %), no cell more than one class off, the same extremes (then 36.7, −58.8, range 63 °C; since run 15 the warmest is 36.8 and the range 64)
  (`tools/compare_plate1a.py`); in its table four rounded means move by 0.1 °C (land 10.2, ocean 16.5, southern
  hemisphere 13.9, January 14.4). It is a fit to the normals, not a model of Eurth's climate sensitivity (review D20). Both files are kept in `climatology/data/`; the fit is
  made again only with `EBM_REFIT=1`, the results whenever the fit, the Köppen map or the elevation bands change. The
  climate fields of this rebuild differ a little from those published before it; Tavok's temperature and rain, the
  Köppen map of record, the oil, mineral, uranium and coal records and the settled figures are held by their locks and
  records. The Earth model also needs the package `global-land-mask`.
- the order of the maps: the geology reads the ice of Plate 11 and Plate 2c the aquifers of the hydrogeology, which came
  later in `ORDER`; every map now comes after those it reads (review D14). A single map or a group (`igs`) still needs
  the outputs of the maps it reads: on an empty folder build `all`.

## Conventions

| Item | Convention |
|---|---|
| Projection | Equirectangular; sphere of radius 6 371 km |
| Model grid | 4000 × 2000 cells, 0.09° (about 10 km at the equator) |
| Map and overlay grid | 8000 × 4000 px, matching the Eurth base map |
| Origin | Top-left at 180° W, 90° N |
| Longitude of column *x* | `lon = (x + 0.5) / W × 360 − 180` |
| Latitude of row *y* | `lat = 90 − (y + 0.5) / H × 180` |
| Area statistics | Weighted by cos(latitude) |
| Text on the sheets | English |
| Survey | The *Ionian Geological Survey* and its authors and references are fictional, written in the style of a national geological survey |
| Atlas citations | Since Dec 2026 the IOAA plates cite their sources in the IGS manner: Earth authors become Ionian (Italian, Japanese or hyphenated forms), journals and agencies get their Ionian counterparts (IOAA for NOAA, IGS for USGS, IDA for USDA, WMO-Ionio, Nature Ionica...), years, volumes and pages are kept |
| Earth sources | [`docs/earth_scientific_sources.md`](docs/earth_scientific_sources.md) lists the real (Earth) publications behind every Ionian citation of the IGS sheets and IOAA plates |

---

## Updating the maps after the world changes

When the base map is edited (coastline, relief, rivers):

1. Render a new physical base, `topography/data/newmap_base.png`, from the layered
   political map, showing only the topography, water and river layers.
2. Update `topography/data/geo_rivers8.npy` and `climatology/data/lv_new.npy` from
   the river and topography layers.
3. Update the climate grid if the relief changed: run `climatology/scripts/emod.py`,
   then `lapse.py`, to produce `cls2.npy`.
4. Run `python tools/run.py all`.

To add a volcano, append it to `volcanology/data/volc.json`. Use the same fields as
the existing entries, with coordinates on the 4000 × 2000 grid. Then rebuild the
`volcanic` map.

---

## Credits and licence

Maps © Vogels & Ionio (Ulisse Wolf).

The map sheets, overlays and data are published under
[CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) (`LICENSE-DATA.md`); the code (the scripts in
the science folders and in `tools/`) under the [PolyForm Noncommercial License 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0/)
(`LICENSE`): free for any noncommercial use, commercial use only with permission.

**Paths outside the repository.** The pipelines read only the repository. A few older scripts that edited the
cartographers' files (`topography/scripts/map-editing/`, `topography/scripts/relief/`, `climatology/scripts/classify.py`,
`topo_diff.py`) read their working PSD layers from the folder named by `EURTH_WORK` (default `work/`), which is not in
the repository; `basins_model.py` reads the interactive map's river labels from `EURTH_MAP_LABELS` when it is set,
else `topography/data/river_names_2026.json`.

**Checks.** `python tools/run.py --check` stages the build folder and checks that every step of every pipeline exists
(generated layer scripts apart); staging stops if two science folders hold a file of the same name, since the build
folder is flat. `python tools/run.py atlas` rebuilds the IOAA Climate Atlas, `python tools/run.py igs` every IGS sheet.

For the Eurth project, see [eurth.org](https://eurth.org/).

## IOAA Climate Atlas of Eurth

The climate plates are published by the IOAA (Ionian Oceanic and Atmospheric
Administration, Department of Environment); its emblem is in `branding/IOAA/`.

The atlas has 22 plates in 35 sheets: 1a–c temperature, 2a–c precipitation and recharge, 3a–c pressure and winds,
4a–c the ocean, 5a–b Köppen–Geiger, 6 biomes, 7a–b aridity and drought, 8a–b snow and ice, 9a–b severe storms,
10a–b tropical cyclones, 11 the Last Glacial Maximum, 12 the climate of 2026, 13 the sun, 14 degree days, 15 tides,
16 sea level, 17 space weather, 18 ozone and UV, 19 dust, 20 wildfires, 21 wind energy, 22 marine habitats.
`python tools/run.py atlas` rebuilds them all in order (`GROUPS['atlas']` in `tools/run.py`, from `ORDER`); it needs
the IGS sheets they read first (land cover, bathymetry, river basins: `python tools/run.py igs`, or `all` for both).
The `ioaa-plate21` pipeline draws Plates 3c and 13 again after its wind model, which they read.

**Plate 1a, temperature: annual mean and range** (`climatology/scripts/ioaa_t_model.py`,
`ioaa_p1a_map.py`): the seasonal energy-balance model (`ebm.py`, fitted by `ebm_calibrate.py`)
runs on Eurth's and Earth's geography at the 1991–2020 mean CO₂. Eurth = observed Earth +
model difference, for the global mean, the land–ocean contrast and by latitude. The 2°
monthly fields are downscaled to 10 km with the model's land–sea contrast and a lapse rate
of 6.5 °C/km on the relief; the seasonal contrast over land grows with distance from the sea,
and a simple ocean-current term warms east coasts and cools west coasts in the subtropics
(the reverse in middle-high latitudes). `ioaa_t.npz` also keeps January, July and the monthly
means for Plates 1b and 1c.

**Plate 1b, temperature: January and July** (`ioaa_p1b_map.py`): the January and July means of
`ioaa_t.npz` on one colour scale, zonal profiles of both months (land and sea, land only), and
monthly means by hemisphere and over land with the extremes of the monthly mean. Eurth values only.

**Layered PSD files of the IOAA plates** (`ioaa_layers.py`, `build_ioaa_psd.py`): the plate scripts
tag each group of artists (colour fill, isotherms, labels, coastlines, graticule, frame, header,
colour bars, profile, table, title block) and render them one at a time on a transparent
background; `build_ioaa_psd.py` stacks them into `IOAA_Plate_*_Map.psd` (sheet) and
`IOAA_Plate_*_*_Overlay.psd` (one per overlay). The composite of each PSD matches the flat sheet.

**Plate 1c, temperature: extremes** (`ioaa_p1c_map.py`): mean daily maximum of the warmest month and
mean daily minimum of the coldest month = monthly mean ± half the mean diurnal range. The diurnal
range comes from the Köppen class (`cls3.npy`; dry climates 13–16 °C, humid tropics 8 °C, oceans
1.5 °C), falls near the sea, grows with altitude and shrinks in the polar night. Absolute extremes add
the day-to-day variability seen on the Earth in each climate. Outputs `ioaa_t_ext.npz` and
`ioaa_p1c_stats.json`. `python3 tools/run.py ioaa-temperature` rebuilds Plates 1a–1c and their PSDs.

The temperature model limits monthly means to physical bounds that the linear continentality
amplification overshoots (soft limits: hottest monthly mean about 41 °C, as in the Earth's hottest
deserts; coldest about −70 °C, as on the Antarctic plateau). The limits are applied inside the
calibration, so the global mean and the land–ocean difference are unchanged.

**Plate 3a, sea-level pressure and ITCZ** (`ioaa_slp_model.py`, `ioaa_p3a_map.py`): diagnostic model
(no dynamics). SLP = the Earth's zonal-mean SLP for the month + a thermal term (−k(lat) × the
large-scale anomaly of the sea-level temperature of Plate 1 from its zonal mean, k up to 1.2 hPa/K
in middle latitudes) + oceanic subtropical highs and subpolar winter lows, with their zonal mean
removed; global mean 1011 hPa. Ground above 1500 m is masked. ITCZ = trough of lowest pressure
within 22° of the equator, away from desert heat lows (Köppen B), smoothed along the longitude.
Centres of action are the dominant closed highs and lows, matched between the two months and named
after the nearest sea or land of `map_labels.json`. Outputs `ioaa_slp.npz`, `ioaa_slp_centres.json`.

**Model revision (December 2026): southern ice sheet and coasts.** The relief grid `e_final.npy` holds the
southern ice sheet at a flat 6.1–6.6 km, also where the map's elevation bands (`lv_new.npy`) put it at
0–50 m to 2000–4000 m. With the lapse rate this made the ice 20–40 °C too cold, and the land calibration
then lifted all other land uniformly by +6.4 °C, so coasts and islands at middle latitudes ended up 4–5 °C
warmer than the sea around them in summer. Now: (1) on the ice sheet the climate uses the elevation of
the map's bands (as the EBM does), saved as `ioaa_elev.npy` and used by all IOAA plates; (2) the remaining
land offset (+3.0 °C inland, ocean −0.7 °C) grows with the distance from the sea (e-folding 150 km), so
coasts follow the sea. Global, land and ocean means are unchanged (15.3 / 11.0 / 16.5 °C); the hemispheres
now match the EBM (NH 16.3, SH 14.3 °C). Plates 1a–1c and 3a were regenerated.

**Plate 3b, surface winds** (`ioaa_wind_model.py`, `ioaa_p3b_map.py`): wind at 10 m from the sea-level pressure of
Plate 3a with the steady linear boundary-layer balance V = A G/(r + i f) (geostrophic flow turned across the
isobars by friction, about 20° over the sea and 35° over land; pressure-gradient flow at the equator). A is set by
latitude so that the zonal-mean wind over the oceans matches the Earth's (trades about −5 m/s, westerlies 4.5 m/s
in the north and 8.5 m/s in the south); land roughness 0.5–0.6. Mean speed = sqrt(|V|² + s²), s = transient wind
of the passing weather systems (2.5 m/s in the tropics, 6.5 m/s in the storm tracks), scaled to a mean of 7 m/s over
the oceans. Katabatic flow on the southern ice sheet (downslope, turned 40° left, up to 10 m/s in July).
Monsoons after Ramage (1971). Local winds of the foehn, bora and sirocco types are located from the relief
(`ioaa_elev.npy`), the winds and the temperatures and named after the nearest place or sea. Outputs
`ioaa_wind.npz`, `ioaa_wind.json`.

**Plate 3c, upper atmosphere and wind energy** (`ioaa_upper_model.py`, `ioaa_p3c_map.py`): wind at 250 hPa =
surface wind of Plate 3b + thermal wind of the 1000–250 hPa layer (u_T = −(R/f) ln 4 ∂T/∂y, v_T = (R/f) ln 4 ∂T/∂x,
from the temperatures of Plate 1 at about 600 km scale, ×1.3 for the smoothing) + the subtropical jet at the edge
of the Hadley cell (24 m/s at 28° in winter, 10 m/s at 40° in summer); zonal means then match the Earth's (winter
jets 48–53 m/s near 29°). Jet axes: strongest wind in the 20–38° and 40–70° bands above 25 m/s. Storm tracks: Eady
growth rate 0.31 f |∂u/∂z|/N, the most baroclinic 30 million km² in winter and 15 in summer per hemisphere.
General-circulation diagram from the ITCZ, subtropical highs and subpolar lows of Plate 3a. Wind at 100 m from the
10 m mean speed with the power law (exponent 0.10 ice, 0.11 sea, 0.13 deserts, 0.15 land, 0.22 forests), power
density for a Rayleigh distribution, capacity factor 0.075 v − 0.225; technical potential 5 MW/km² on 10 % of the
area with ≥ 6.5 m/s on land (below 3000 m, not ice) and ≥ 7.5 m/s offshore within 100 km, by national zone.
Outputs `ioaa_upper.npz`, `ioaa_upper.json`.

**Plate 4a, sea surface temperature** (`ioaa_sst_model.py`, `ioaa_p4a_map.py`): SST = air temperature over the
sea of Plate 1 + the air-sea difference (+0.6 to +1.8 °C, largest in winter) + the currents of the IOAA current
chart `ocean_currents.png` (red arrows warm, +2.5 °C on the axis; blue arrows cold, −2 °C in winter to −3.5 °C in
summer; Gaussian fall-off of 300 km; the coloured names of the chart are filtered out by size), soft ceiling near
30.5 °C, floor −1.8 °C. February and August maps, the 26.5 °C isotherm, and the anomaly from the zonal mean of the
seas with the current chart drawn over it. Outputs `ioaa_sst.npz` (with monthly SST), `ioaa_sst.json`.

**Plate 4b, currents, gyres and upwelling** (`ioaa_curr_model.py`, `ioaa_p4b_map.py`): the arrows of the IOAA
current chart are vectorised (skeleton, arrowhead end = direction) and named after the chart's labels; mean
speeds by type (western boundary 1.2 m/s, equatorial 0.5, countercurrent 0.35, eastern boundary 0.25, drifts
0.2–0.3). Gyres from the Sverdrup balance of the annual wind stress of Plate 3b (5–66° N, 5–52° S), centres of at
least 10 Sv, named after the nearest sea. Circumpolar passage tested on the land mask (an ocean path round the
planet exists at 50–65° S). Coastal upwelling: offshore Ekman transport within 40 km of the coast at 10–45°,
above 0.5 m²/s in January or July, systems of at least 300 km. Fronts: annual SST gradient above 1.3 °C per 100 km,
at least about 400 km long. Equatorial upwelling is not drawn: the mean winds of Plate 3b are weak at the equator.
Outputs `ioaa_curr.npz`, `ioaa_curr.json`.

**Plate 4c, deep circulation, salinity and fisheries** (`ioaa_deep_model.py`, `ioaa_p4c_map.py`): ocean depth from
the age of the ocean floor (IGS SIM 2026–5, `oceanage.npy`; Stein and Stein 1992) with shelves (130 m) and marginal
basins (450 m) on continental crust. Sea surface salinity: 34.7 + evaporation under the subtropical highs and over
warm seas − rain of the ITCZ and the storm tracks − river water off humid coasts − ice melt + salty warm currents
(red arrows of the current chart) + concentration in enclosed seas among dry lands; mean 34.7 (to be revised with
the precipitation plate). Deep water: winter surface density (Gill polynomial) ≥ 1027.75 kg/m³ over deep water,
bottom water on freezing shelves; schematic deep western boundary currents by least-cost routes below 3000 m.
Fisheries: production index scaled to 140 g C/m²/yr; marine catch 79.7 Mt/yr (FAO 2024, year 2022) shared by
production and shelf weight, by national zone. Outputs `ioaa_deep.npz`, `ioaa_deep.json`.

**Plate 2a, annual total precipitation** (`ioaa_prec_model.py`, `ioaa_p2a_map.py`): physical first guess for the two
half-years (ITCZ moving between its January and July positions; storm tracks from the Eady growth rate; drying
under the subtropical highs; more over warm seas; monsoon areas) times, over land, the moisture carried inland by
the winds of Plate 3b (semi-Lagrangian, e-folding 1800 km, rained out by ascent), with windward enhancement and lee
shadow, and a Clausius–Clapeyron factor of Plate 1. Then made consistent with the Köppen map of Eurth
(`cls3.npy`): Pth = 20 T + 280 / 140 / 0 mm; BW below Pth/2, BS between Pth/2 and Pth (the first guess keeps its
rank inside the class), other climates above Pth, Af ≥ 1700, Am ≥ 1600, Aw 700–2200, EF ≤ 300 mm. Means scaled to
the Earth's (about 1000 mm globe, 770 mm land, GPCP) + 2 %. Aridity index P/PET (UNEP), PET by Thornthwaite.
Outputs `ioaa_prec.npz`, `ioaa_prec.json`.

**Plate 2b, seasonality of precipitation** (`ioaa_prec_season_model.py`, `ioaa_p2b_map.py`): monthly physical guess
from the Plate 2a model with the ITCZ, pressure, storm tracks, moisture transport and winds interpolated between
January and July; its first harmonic gives the month and strength of the rainy season (lagged about a month behind
the sun), as a regime curve exp(k cos(2π(m − peak)/12)) scaled to the annual totals of Plate 2a. k is moved to the
nearest value that satisfies the Köppen class (Af, Am, Aw; Cs/Ds dry summer; Cw/Dw dry winter; Cf/Df neither).
Seasonality index of Walsh and Lawler (1981); dry months after Gaussen. Monthly precipitation saved in
`ioaa_prec_mon.npz` (used by Plate 2c). Lore (Dec 2026, request of Kalei): in Kalei's largest river basin (outline in
`climatology/data/kalei_basin.json`) the winter storms of the subtropical jet bring the gulf's moist air from the south-west
against the north-eastern ranges: winter rain (December to March) about 45 % higher, about 150 mm a year more, reduced cell by
cell so that every Köppen class of the map of record still holds.

**Plate 2c, groundwater recharge** (`ioaa_recharge_model.py`, `ioaa_p2c_map.py`): monthly soil-water balance
(Thornthwaite and Mather) with snow (degree-day melt) on the monthly precipitation of Plate 2b and temperatures of
Plate 1, soil store 150 mm (100 mm on rocks with practically no groundwater), storm runoff set so that 37 % of the
land precipitation becomes runoff and recharge (Earth); snow and melt by the day-to-day spread of the month (3 °C).
Recharge = (slow surplus + the share of the storm water that soaks in through cracks and macropores, one figure for
all land, set so that recharge is about 11 % of precipitation, as in Döll and Fiedler 2008) × share of the IAH
aquifer class of IGS SIM 2026–16 (`hydro_cls.npy`; karst 0.75 … practically none 0.08) × slope and frozen-ground
factors; the rest of the storm water runs off. Renewal time of each aquifer system of SIM 2026–16 = stored
groundwater / recharge; renewable groundwater by nation. Outputs `ioaa_recharge.npz`, `ioaa_recharge.json`.

**Plate 5a, Köppen–Geiger classification 1991–2020** (`ioaa_koppen_model.py`, `ioaa_p5a_map.py`): the Köppen
map of Eurth (revision of 19 December 2026, `cls3.npy`), the classification of record, on one full-width map with the
shares of the 30 classes. The plate no longer shows the comparison with the climate model; the check is still run by
`ioaa_koppen_model.py` (classes computed again from the monthly temperature of Plate 1 and precipitation of Plate 2b
with the rules of Beck et al. 2018, 2023; C/D boundary 0 °C): main climate and full class agree on 100 % of the land.
Outputs `ioaa_koppen.npz`, `ioaa_koppen.json`.

**Plate 5b, main groups and transitions** (`ioaa_groups_model.py`, `ioaa_p5b_map.py`): map A shows the five main
groups of the Köppen map (A 19.4 %, B 21.7 %, C 14.6 %, D 29.1 %, E 15.2 % of the land);
map B the transition belts with +2 °C of global warming (link with Plate 12). Warming pattern simplified from CMIP6 at
the +2 °C global warming level (land +3.1 °C, sea +1.7 °C, Arctic land +4.8 °C; winters warm more at middle and
high latitudes); precipitation +3 %/°C poleward of 50°, +2 %/°C in the deep tropics, −2.5 %/°C in the subtropics.
Since the normals of Plate 1 sit just inside the classes of the map (smallest correction), the group boundaries are
moved instead of reclassifying cells: each threshold moves by the change of its variable over its large-scale gradient
(climate velocity, Loarie and others 2009); ice caps are kept. Belts: E→D 1.7 %, D→C 6.9 %,
C→A 2.7 %, →B 6.2 % of the land (17.6 % in all). Outputs `ioaa_groups.npz`, `ioaa_groups.json`.

**Plate 6, biomes and ecoregions** (`ioaa_biome_model.py`, `ioaa_p6_map.py`): the 14 terrestrial biomes of WWF (Olson
and others 2001) from the Köppen map (the ground colour of the political map), the relief and the IOAA normals
(precipitation, dry months and the dryness threshold refine forests, savannas and steppe; mountains above the tree
line are montane grasslands; flooded grasslands on seasonal lowlands along rivers; mangroves on low, wet tropical coasts
with a sea of 20 °C or more). Largest: temperate broadleaf and mixed forests 16.9 %, tropical and subtropical grasslands, savannas and shrublands 13.4 %, rock and ice 12.8 %, temperate grasslands, savannas and shrublands 12.5 %, deserts and xeric shrublands 12.0 %.
About 200 ecoregions of 60,000 km² or more, named after the mountain ranges, deserts and nations they contain (labels of
the political map, `data/map_features_2026.json`); the 40 largest are listed. Marine biomes from Plate 4: coral reef
zones (shelves with a coldest month of 20 °C or more, away from upwelling and large rivers, `data/shelf.npy.gz` from the
political map) and kelp zones on cool shelves. Lore: the UBPSSIF Underwater Marine Sanctuary and Dobbarrier Reef
(`data/protected_lore.json`). Outputs `ioaa_biome.npz`, `ioaa_biome.json`. Lore requests for the regional flora are in `climatology/data/biome_lore.json`: in Tavok the Cfb cells are temperate
conifer forest (fir and spruce, Pacific Northwest type) and the Csb cells temperate broadleaf and mixed forest; climate and
rainfall are unchanged. Dec 2026: mangroves drawn in violet, wider, so that they stand apart from the coral reefs; lore request of Aurora:
mangroves on the sheltered southern coasts of Aurora (south of 27 N, on its warm gulf, like southern Florida), about 4,600 km².

**Plate 7a, UNEP aridity index** (`ioaa_arid_model.py`, `ioaa_p7a_map.py`): AI = P / PET with PET by Thornthwaite (1948),
the method of the UNEP World Atlas of Desertification (1992), from Plates 1 and 2a. Hyper-arid 0.4 %, arid 6.8 %,
semi-arid 15.1 %, dry sub-humid 11.9 % of the land: drylands 34.2 % (Earth 41.3 %, Millennium Ecosystem
Assessment 2005); cold lands and ice not classified. Desertification risk, in the manner of the IDA-NRCS (Ionian Department of Agriculture, the USDA analogue)
vulnerability map (Eswaran and Reich 1998): a score on the drylands from aridity, rain concentrated in 8 or more dry
months, aeolian sands (SIM 2026–8) and the belts turning arid with +2 °C (Plate 5b); 16.8 % of the land at high or very
high risk. Tables of nations. Outputs `ioaa_arid.npz`, `ioaa_arid.json`.

**Plate 7b, drought** (`ioaa_drought_model.py`, `ioaa_p7b_map.py`): the year-to-year variation of the rains from their
amount, as on the Earth (CV = 5.06 P^-0.463: 60 % at 100 mm, 28 % at 500 mm, 15 % at 2,000 mm; higher where the rains
fall in one season), with annual totals following a gamma distribution as for the SPI and SPEI. Map A: severe drought
years (less than 60 % of the normal precipitation) per century, land mean 10; map B: annual water balance P − PET
(surplus on 36 % of the land). Drought scale for roleplay bulletins in the style of the Ionian Drought Monitor (the U.S. Drought Monitor analogue) (D0–D4 by
percentile and SPEI) with the share of the normal 12-month precipitation at which each level begins, by climate; tables
of nations. Outputs `ioaa_drought.npz`, `ioaa_drought.json`.

**Plate 8a, snow** (`ioaa_snow_model.py` with the C core `ioaa_snow_core.c`, `ioaa_p8a_map.py`): degree-day snowpack
model on the 2000 x 4000 grid (temperatures of Plate 1 brought to the true relief at 6.5 C/km, precipitation of Plate 2;
snow below +1 C with a day-to-day spread, melt 3 mm per degree-day), 5-day steps over an ensemble of 9 years that are
colder or warmer and wetter or drier by the year-to-year spread of the place. Maps A-B: probability of snow on the
ground (2.5 cm, 1 inch) in January and July; C: days with snow on the ground (land mean 37); D: mean maximum depth;
E: climatic snow line (equilibrium line), with the land above it. Ice caps (EF of Plate 5a) are permanent snow and ice
(13.1 % of the land, Earth about 10 %). Tables of the mountain ranges and of the nations. Outputs `ioaa_snow.npz`,
`ioaa_snow.json`.

**Plate 8b, ice** (`ioaa_ice_model.py`, `ioaa_p8b_map.py`): sea ice in March and September from the freezing seas of
Plate 4a (concentration from 15 % at the edge to 100 % about 150 km inside; median edge and the limits of 1 year in 10 and
9 in 10 from nine model years); extent north 15.9/6.3 and south 18.5/3.1 million km² (maximum/minimum). Antargis ice
sheet on a south polar stereographic grid, with the plastic profile of Nye (1952): 14.7 million km², 38.2 million km³,
89 m of sea-level equivalent, flow lines. Permafrost (continuous, discontinuous, sporadic) from the ground temperature
with snow insulation, and mountain glaciers. Icebergs drifting from the calving coasts with wind, gyres and eddies, with
the frequent, occasional and extreme classes. Table of coastal places with an ice season. Outputs `ioaa_ice.npz`,
`ioaa_ice.json`. Dec 2026: the ice no longer thins toward the coasts (the distance that sets the concentration is measured to open
water only, so ice is full against the shore in winter); the monthly ice is published for other tools in
`climatology/data/sea_ice/` (twelve concentration maps, months with ice, its README).

**Plate 9a, tornadoes** (`ioaa_tornado_model.py`, `ioaa_p9a_map.py`): ingredients method (Brooks and others, 2003;
Tippett and others, 2012), month by month: moisture from the rain or from warm seas, CAPE against 500 hPa with the
elevated mixed layer of high dry plateaus upwind, 0-6 km shear from Plates 3b-3c, cloud base, poleward low-level flow and
thunderstorm days; about 1,760 tornadoes a year (9 % EF2+). Maps: tornado days within 80 km, EF2+ days, peak month,
ingredients in January and July. Tornado alleys: Mesothalassa, Helsium, Akiiryan, Cashari, Cashari II, Kalei Cool-Season, Kíziáuke and Sa-Ma-Khom. Outputs `ioaa_tornado.npz`, `ioaa_tornado.json`. Lore (Dec 2026, request of Verraine): on Cashari Island the subtropical jet and a moist flow from the southern sea
extend the alley south over Verraine (Cashari and Cashari II alleys, 525 and 176 thousand km², autumn peak); the rest of the planet
is unchanged. Lore (Dec 2026, request of Kalei): cool-season severe weather in Kalei's river basin, as in the Dixie Alley of the
Earth (November to March): the Kalei Cool-Season Tornado Alley, about 1.2 tornado days a year, and more winter lightning, hail
and damaging gusts on Plate 9b.

**Plate 9b, hail, wind and lightning** (`ioaa_severe_model.py` with the shared monthly ingredients of
`ioaa_ingredients.py`, `ioaa_p9b_map.py`): lightning from CAPE x rain rate (Romps and others, 2014), twenty times weaker
over the sea, scaled to the Earth's 2.8 flashes per km2 a year (45 flashes a second; land 8.8, sea 1.0; greatest
hotspot 214); large hail of 5 cm or more (CAPE, shear, freezing level); damaging gusts of 93 km/h or more; derecho
corridors (Johns and Hirt, 1987) with their tracks; CAPE x shear in January and July (Craven and Brooks, 2004); tables
of nations, derecho corridors and lightning hotspots. Outputs `ioaa_severe.npz`, `ioaa_severe.json`. Lore (Dec 2026, request of Verraine): the subtropical jet over Cashari Island and the moist southern flow give Verraine
about 3.5 times the lightning, 9 times the large hail and twice the damaging gusts of the plain model (about 41 flashes
per km² a year, 1 hail day and 2 wind days on average, the planet's largest hail maximum); the rest is unchanged. Aurora (Dec 2026, lore request): sea breezes off its
warm gulf meet over the land on summer afternoons, as over Florida: about three times the lightning (about 42 flashes per
km² a year).

**Plate 10a, tropical cyclone basins and tracks** (`ioaa_cyclone_model.py` with the genesis and track model of
`ioaa_cyclone_sim.py`, `ioaa_p10a_map.py`): genesis potential index of Emanuel and Nolan (2004) month by month
(vorticity, humidity, potential intensity after DeMaria and Kaplan 1994, shear; seas of 26.5 C), calibrated to 85 storms
a year, and a 100-year synthetic record of tracks (deep-layer steering and beta drift, growth toward a share of the
potential intensity that falls after 6 days of life, decay with shear, over land and over cool water):
87 storms, 47 hurricanes and 9 major hurricanes a year (100-year synthetic record; 88 storms in the 1,000 years of Plate 10b; of 24 December 2026, drawn by thinning fixed candidates). Basins: Rosario Sea (North Oriental Ocean; typhoons, 32 a year, peak August); Adlantic Ocean (hurricanes, 24 a year, peak September); South Oriental Ocean (cyclones, 13 a year, peak February); Adisi Ocean (cyclones, 10 a year, peak February); Hei Sea (North Oriental Ocean; hurricanes, 6 a year, peak September); their names, numbers and extent are a record (`cyclone_basins_2026.npz`). Maps of genesis, track
density with 10 years of tracks, potential intensity, shear in the season and the strongest storm in a century; season
bars by basin and the Saffir-Simpson scale. Outputs `ioaa_cyclone.npz`, `ioaa_cyclone.json`. Storms keep the hemisphere of their genesis and die within 4 degrees of the equator, where the Coriolis force
vanishes: no track crosses it (Dec 2026). Lore (Dec 2026, request of Aurora): the gulf off Aurora is a shallow warm pool in summer and autumn, like the Gulf
of Mexico, under an upper ridge (weak shear, easterly steering): about 3 more storms a year form there (June to
October) and can reach category 4; Aurora gets about 45 hurricane landfalls a century. Storm numbers are no longer
fixed at 85 a year: the lore storms add to them.

**Plate 10b, tropical cyclone impacts and risk** (`ioaa_cyclone_risk_model.py`, `ioaa_p10b_map.py`): a 1,000-year
synthetic record with the model of Plate 10a; return periods of hurricanes and major hurricanes passing within 93 km of
the coasts (as the NOAA hurricane return periods), 100-year wind, 100-year storm surge from the factors of the SLOSH model
(wind and shelf width) and the surge zone (237 thousand km2), accumulated cyclone energy by basin (1,099 a year), landfalls
by nation and coastal places at risk, and a name list for each basin from the places of the nations it reaches (letters
without a place name take a name built from the letter trigrams of the region). Outputs `ioaa_cyclone_risk.npz`,
`ioaa_cyclone_risk.json`.

**Plate 13, solar radiation and sunshine hours** (`ioaa_solar_model.py`, `ioaa_p13_map.py`): radiation at the top of
the atmosphere by month (FAO-56, the orbit of the energy-balance model); relative sunshine from the monthly rain and
temperature (warm showers leave sunny spells; dull frontal skies poleward of 30 degrees); irradiation by Angstrom and
Prescott (land mean 1,629 kWh/m2 a year); sunshine hours (land mean 2,605); photovoltaic output at the best
tilt with the heat loss of the cells (PVOUT, as the Global Solar Atlas); June and December daily irradiation; solar
potential by nation (1 % of open land at 50 MWp/km2, 16,860 TWh a year) beside the wind of Plate 21; the sunniest and
dullest places. Outputs `ioaa_solar.npz`, `ioaa_solar.json`.

**Plate 17, space weather and aurorae** (`ioaa_space_model.py`, `ioaa_p17_map.py`): the San is the Sun, so the NOAA
space-weather scales and storm statistics apply; main field a centred dipole tilted like the Earth's (geomagnetic north
pole 80.65 N 72.68 W in `climatology/data/geomag_pole.json`, to be moved there for the lore). Auroral oval after Starkov
(1994), night-side edge at 66.5 - 2 Kp degrees of magnetic latitude; maps of the Kp that brings the aurora overhead, of
aurora nights (darkness, clear sky of Plate 13, storm days of the G scale), of power-grid risk (electrojet in great
storms x ground resistivity from the geologic map x coast effect) and of GPS scintillation, and a polar view of the
northern oval in quiet and storm conditions; G-scale table, nations and aurora towns. Outputs `ioaa_space.npz`,
`ioaa_space.json`.

**Plate 18, ozone and UV index** (`ioaa_ozone_model.py`, `ioaa_p18_map.py`): total ozone from the zonal climatology of
the Earth with a winter planetary wave (mean 293 DU); Antargis ozone hole (polar continent in an open circumpolar
ocean, so an Antarctic-strength vortex: up to 55 % depletion inside 65 S in August-November, largest 20 million km2,
lowest 133 DU), small spring losses under the disturbed Argic vortex; typical noon UV index in January and July
(WHO formula with height, snow and the cloud of Plate 13), extreme UV days, WHO scale, nations and places with the
highest UV. Outputs `ioaa_ozone.npz`, `ioaa_ozone.json`.

**Plate 11, the Last Glacial Maximum** (`ioaa_lgm_model.py`, `ioaa_p11_map.py`): cooling of -6 C on the planet (PMIP4,
Tierney and others 2020) with polar and land amplification; drier air with the winter storm tracks nearer the equator;
ice sheets where the glacial snow line (degree days of Plate 8a) lies below the surface, spread over the ablation zone
and grown by the plastic profile of Nye: Antargis Ice Sheet (18.0 million km2), Argis Ice Sheet (12.7 million km2), Burania Ice Sheet (5.5 million km2), Aurelia Ice Sheet (4.1 million km2), Occident Ice Sheet (1.1 million km2); 44.1 million km2 of ice, 185 m of sea level, 96 m beyond today's ice. Sea
level -96 m, the fixed point of the ice volume, found again at every run (not the Earth's -120 m), with 39.7 million km2 of exposed shelf and
the land bridges; glacial biomes and permafrost; pluvial lakes in the closed basins of the drylands; Holocene optimum
(6 ka) from the insolation of Berger (1978) with the green deserts, the summer warming stronger over land (Brierley and others, 2020; 0.04 °C per W/m2 on the mean of the land) and, a choice of this model, growing inland and on dry ground; the green deserts warm by 0.8 °C, where the PMIP4 models cool under the monsoon (F56). Outputs `ioaa_lgm.npz`, `ioaa_lgm.json`.

**Plate 12, State of the Climate in 2026** (`ioaa_soc_model.py`, `ioaa_p12_map.py`): a model year in the manner of the
NOAA/AMS reports. Global temperature 1850-2026 from a two-box energy-balance model with an industrial history like the
Earth's: 2026 at +0.61 C on 1991-2020 and +1.30 C on 1850-1900, the 3rd warmest year. The Oriental Oscillation, the Eurth
"El Nino" of the Oriental Ocean (93 degrees wide on the equator, weaker than ENSO): cold event at the end of 2026
(index -1.0 C). Maps of the temperature and precipitation anomalies of the year (warming pattern, the
oscillation's teleconnections, random weather with the seed 2026), notable events, and the tropical cyclones of the
year from the model of Plates 10a-10b, named from the lists of Plate 10b. Outputs `ioaa_soc.npz`, `ioaa_soc.json`.

**Plate 14, degree days and growing season** (`ioaa_degree_model.py`, `ioaa_p14_map.py`): daily temperatures from the
normals on the true relief with a day-to-day spread; heating and cooling degree days (NOAA base 18.3 C; land means
3,972 and 1,208 C-days), growing degree days (base 10 C), frost-free season, IDA plant hardiness zones (Ionian Department of Agriculture, the USDA analogue), the
share of the land that suits maize, rice, cotton, wine grapes, citrus and coffee, and tables of nations and capitals.
Outputs `ioaa_degree.npz`, `ioaa_degree.json`.

**Plate 15, tides** (`ioaa_tide_model.py` with the C solver `ioaa_tide_core.c`, `ioaa_p15_map.py`): the Mun is the Moon,
so the forcing is the Earth's; linear shallow-water equations on a 0.5-degree grid for M2, S2, K1 and O1 (equilibrium
tide with Love numbers, self-attraction and loading, bottom friction, internal-tide loss), on the depths of Plate 4c and
the IGS shelf. M2 co-tidal chart with 19 amphidromic points (open-ocean M2 0.21 m), spring range at the coast (largest
9.1 m), tide type by the form factor, tidal currents, the K1 tide, the greatest tides and tidal-stream sites, and the
tides of the ports. Outputs `ioaa_tide.npz`, `ioaa_tide.json` (raw solution `ioaa_tide_raw.npz`).

**Plate 16, sea level and coastal vulnerability** (`ioaa_sealevel_model.py`, `ioaa_p16_map.py`): relative sea-level rise
1993–2026 as the ocean's rise (3.4 mm a year, faster over the warm gyres) minus vertical land motion (rebound from the
melted ice of Plate 11 up to 10.3 mm a year, the peripheral bulge, and 49 compacting deltas found from the IGS rivers on
alluvium; their rates of sinking are a record, `delta_record_2026.json`). Land under +1 m at mean higher high water (Plate 15) 583 thousand km², low elevation coastal zone
5.39 million km²; IGS coastal vulnerability index (after the USGS method) from geology, slope, sea-level rise, waves, tides and surge
(Plate 10b). Outputs `ioaa_sealevel.npz`, `ioaa_sealevel.json`.

**Plate 19, dust and sandstorms** (`ioaa_dust_model.py`, `ioaa_p19_map.py`): erodible ground from the aridity of Plate 7a,
the IGS geology (aeolian sand, alluvium) and topographic lows (Ginoux and others, 2001); wind erosion above a threshold
raised by soil moisture, with Weibull winds from Plate 3b and haboobs from the storms of Plate 9b; emission u²(u − ut),
567 Tg a year (scaled to the Earth's 1,700 Tg by arid land). Two-size semi-Lagrangian transport with settling and
washout gives the dust optical depth (planet mean 0.010), the seasonal plumes and the deposition (143 Tg a year to the sea).
Sandstorm days (WMO, visibility under 1 km) up to 99 a year; the Paran Desert emits 411 Tg. Outputs `ioaa_dust.npz`, `ioaa_dust.json`.

**Plate 20, wildfires** (`ioaa_fire_model.py` with the C core `ioaa_fwi_core.c`, `ioaa_p20_map.py`): the Ionian Fire
Weather Index (the Canadian FWI system of Van Wagner, 1987) run day by day over five years of stochastic daily weather built from the normals of
Plates 1, 2b and 3b; days of very high or extreme danger (FWI 21.3 or more, IFFIS classes, the EFFIS analogue), land mean 75 a year. Burned area from the
daily severity rating and the fuel of the biomes of Plate 6, scaled to the Earth's 4.5 million km² by biome area:
4.0 million km² a year (3.4 % of the land); fire regime, season and return interval; fire regions are the
ecoregions of Plate 6 (largest: Ralzawr savannas, 688 thousand km² a year). Outputs `ioaa_fire.npz`, `ioaa_fire.json`.

**Plate 21, wind energy** (`ioaa_windpower_model.py`, `ioaa_p21_map.py`), modelled on the Global Wind Atlas and the offshore
assessments of NREL: the surface winds of Plate 3b raised to 100 m by a power law whose exponent follows the land cover of IGS SIM 2026–30,
with a terrain exposure term (ridges faster, valleys slower) and a soft ceiling near 13 m/s; a Weibull law of speeds (shape 1.5–3.2 by regime)
gives the power density and, through the power curve of the IEC turbine class each site needs (a 15 MW machine at sea), the capacity factor.
Land 6.0 m/s and sea 8.5 m/s on average; capacity factor 31 % on land, 48 % at sea. Technical potential, after excluding ice, towns,
wetlands, protected areas, reefs, high ground and winter sea ice: 17,525 GW onshore, 469 GW fixed-bottom and 7,470 GW floating offshore
(depths from SIM 2026–25), 81,344 TWh a year; it supersedes the first estimate of Plate 3c, whose panel D and wind overlay, and the wind
column of Plate 13, now read this model (the `ioaa-plate21` pipeline draws Plates 3c and 13 again after it). Also the windiest season and a table by nation
with the solar potential of Plate 13. Outputs `ioaa_windpower.npz`, `ioaa_windpower.json`.

**Nations of 26-12-2026 (December 2026).** The GeoJSON of the interactive map now has 125 nations: Bovad (266 thousand km²) and Halare
(236 thousand km²) are new, and Sonnenland takes three more islands (268 thousand km²). Halare's polygon stands over the hand-drawn expansion
of Aldace where they meet (some 16,100 km²; the owner, 27 December 2026: in this case only, the rest of the expansion stays). The five unclaimed Lotus fields of the oil record (one on Halare's land, four at sea within 370 km of
it) are Halare's: 7.28 billion barrels of oil 1P. Every other field keeps its nation, so Aldace and Aldace North stay Aldace's although the
nearest coast is now Halare's. Halare also has a thorium deposit (95 thousand tonnes 2P) and Sonnenland one more geothermal field. Bovad has
20.7 million people and four cities (Reriatone, the capital, Nona, Wenzenton and Anukalu), Halare 24.4 million
and four (Prana, the capital, Nueva Hrvatski, Solbura and Luzduhova). The islands of Galahinda that the base map draws as sea, its capital Cascadia among them, now
count as its land and gain it a 370 km zone (its sea grows from 502 to 864 thousand km²), or they would fall to Bovad; other nations have such
islands too, and whether their waters should count is open (review F156). The people of a city drawn at sea now stand on the nearest land of
its own nation, not of any nation (review F155; Cascadia and seven older cases, among them Cronulla and Hinata). The climates
and the class map do not change; land cover, and with it the wind at 100 m, changes very slightly where people live. The deserts of Plate 19 keep
their published names (`climatology/data/desert_names_2026.json`); on Plate 6 the ecoregions that now lie mostly in the new nations are
Halare dry forests and Bovad moist forests, and their old neighbours lose a direction (Shinkaigan dry forests, West Anglia moist forests).
With the two
new nations 25.4 cyclones a year reach the land of a nation (24.3 before), and the potential of Sonnenland's geothermal fields is 6,400 MW
(3,430). The deltas, caves and faults already published keep their names (F159); one fault that had none is the Reriatone Fault.
On SIM 2026–18 the volcanoes of Sonnenland R17 and R18 go from Very low to High, with people now living near them, and R16 from High to
Moderate (F169).
Plate 8b no longer gives Cats, on Antargis, to a nation (it was printed as a town of Tavok).

Open from the review of 27 December 2026 (`docs/reviews/review-2026-12-27-1.md`): F156 (the undrawn islands of other nations), F157 (Galahinda, with
19,779 km² of drawn land, is under the 20,000 km² limit of the tables of Plates 13 and 21), F163 (`faults_model.py` alone needs `shaking` built
first), F167 (below) and F171 (Basahlan has no city in the file, so SIM 2026–29 shows 0/0).

**Kalei's coal and uranium (1 January 2027, the owner).** Kalei has again the figures of the first issue of 19 December 2026 on SIM 2026–14b: coal 9.0 / 14.6 /
31.4 Gt (1P / 2P / 3P, 93 % hard), uranium 724 kt and thorium 41 kt (2P), with its three uranium deposits where they stood then (the largest, 696 kt,
at 30.6° N, 83.2° W). They are written in the record (`coalu_record_2026.json`). No other nation changes, so the world's uranium rises from 6.08 to 6.72 Mt; the unclaimed part of the Běimén Coal Basin III,
which Kalei shares, loses 0.3 Gt (F172). The unclaimed sandstone deposit of 136 kt that stood beside Kalei in that issue is not brought back.
**Ionio's uranium (the same day, the owner):** its three deposits are raised in proportion from 427 to 750 kt (2P; the amount is the author's choice), so that Ionio is second after
Welkija (1,147 kt) and before Kalei; nothing is taken from others, and the world's uranium is 7.04 Mt.

**Rutenland's geothermal field (2 January 2027, the owner).** The rebuild of 23 December 2026 had drawn a small hot aquifer (260 MW) in place of the
volcanic field of Moritzhafen on SIM 2026–15, beside an active volcano (A22) that never changed. The field of the issue of 19 December is back in
`geot_record_2026.json`: 222 °C, 2,950 MW of potential, 1,645 MW installed, the largest producing field of Eurth. No other field changes; in Table 1 the
others go down a place and Seachlainn (400 MW) leaves it, and Adaptus (95 MW) leaves the rows of Table 2 (F180). The fumarole that stood near it in
that issue is not brought back (F179).

**People on the land-cover map (review F160, 27 December 2026).** SIM 2026–30 left out 430 million people of the nations on the map, and SIM 2026–31,
which reads its densities, 610 million: seventeen nations are spelled otherwise in the city file, two have no city in it, the smoothing put coastal people in the sea, and the densest
cities were cut at 30,000 people a km². All with a known population are counted now (Munyara, Westland and Rupes Nigra have none in the file),
so both sheets say 4.90 billion; 1.46 billion of them live in the high and very high classes of the multi-hazard index; cultivated land goes from 15.2 to
15.8 % of the land (Earth 11.7). SIM 2026–29 now counts the cities of those nations too. Open (F167): the people of a
large city stand in one cell, so the data file has densities up to 155 thousand a km² there; the bands of the map do not show it.

**Nations of 20-12-2026 (December 2026).** Every sheet that reads the nations (`nations.npy` and `nations_oil.json`,
rasterised by `oil_model.py` from `economic-geology/data/nations.geojson`: 125 nations, with Bovad, Halare, Basahlan, Īrīvet, Kaseka,
Munyara, Rutenland, Shinkaigan, Sonnenland and Tonkah, Eemsmerschen removed) was rebuilt with them: SIM 2026–14b, –15
and –16 and IOAA Plates 2c, 3c, 4c, 6, 7a, 7b, 8a, 8b, 9a, 9b, 10b, 11, 12, 13, 14, 15, 16, 18, 19 and 20 (the later
sheets were made with them). The physical fields did not change; the tables, the ecoregion names and the nations
named in the texts did. The lore basins of the geologic model still read the older raster `nations_2026.png`.

**Plate 22, marine habitats and coral reefs** (`ioaa_marine_model.py`, `ioaa_p22_map.py`), modelled on NOAA Coral Reef Watch,
the UNEP-WCMC Ocean Data Viewer, the marine ecoregions of Spalding and others (2007) and the cumulative impact of Halpern and others (2008):
reef, kelp and mangrove zones of Plate 6 (1.18, 1.80 and 0.54 million km²; living reef 15 % of the zone, 179 thousand km²),
seagrass on the inner shelf (765 thousand km²), salt marshes and tidal flats of estuaries and tidal coasts, cold-water coral on the slopes,
seamounts and about 453 hydrothermal vent fields along 45,347 km of ridge (IGS SIM 2026–25), sea ice and the open ocean by productivity.
Coral bleaching heat stress of 2026 (degree heating weeks from the anomaly of Plate 12; a mild year: 4 % of the reef zone under a warning, none at Alert level 1 or more),
an index of coral species (up to 600), ocean productivity and human pressure on the coastal ocean. Tables: habitats by nation
(sea to 370 km from the coast) and the great reef systems (Dobbarrier Reef from the lore; the others named provisionally after their seas).
Outputs `ioaa_marine.npz`, `ioaa_marine.json`.

**Model revision (December 2026): ice surfaces.** Over ice caps (Köppen EF) and the southern ice sheet the monthly
air temperature is capped softly near +1 °C, since the energy goes into melting (Antarctic coasts: warmest month
about 0 °C); before, the continentality term gave summers up to 16 °C on parts of the ice sheet. (Now at most −1 °C.) The cap is applied
inside the calibration, so the global, land and ocean means are unchanged. Plate 5a also fills the legend box of
the source Köppen map with the nearest class, for the map and for the check. All IOAA plates were regenerated.

**Model revision (December 2026): consistency with the Köppen map, rains of the westerlies, currents and gyres.**
- *Temperature (Plate 1)*: the seasonal contrast is also amplified on coasts downwind of continents (70 % of the
  westerly fetch over land, 30–70°). Then, as in atlases built from station data and in reanalyses, the physical field
  is the first guess and the Köppen map of Eurth the observation: smooth corrections of the coldest and warmest month
  (alternating projections, at most 15 °C) make every land cell meet the temperature thresholds of its class.
- *Precipitation (Plates 2a, 2b)*: storm tracks about 25 % stronger and 3° nearer the equator in winter; subsidence of
  the subtropical highs limited to about 15–35°; more frontal rain on windward coasts of the storm tracks; on land near
  the sea the Clausius–Clapeyron factor follows the sea more than the seasonal land temperature; Cf/Df coasts facing the
  westerlies (35–65°) have their rainy peak in winter; the dryness threshold is checked with the monthly regime as in
  Plate 5a and Plate 2a updated with it.
- *Currents (Plates 4a–4c)*: `ioaa_current_chart.py` checks the arrows of the current chart against the Sverdrup flow:
  where an arrow runs against its gyre (interior flow over 1.5 m²/s) it is reversed, cold toward the equator, warm toward
  the pole. Four arrows were reversed, among them the southern arm of the Auriel along Tavok's west coast, now the cold
  Várcheia Current of the lore. The plates show the corrected chart (`ioaa_current_chart.png`).
- *Exact pass (December 2026)*: after the smooth correction, a last pass cell by cell on the 20 km grid of the monthly
  normals (corrections up to 6 °C) brings class edges inside their thresholds; the dry-season rules and the dryness
  threshold are met together (regime and annual totals iterated); Cw/Dw rains peak in July (January in the south); land
  without a class in the source map takes the nearest class in all models. Cells that would need more than 6 °C are
  conflicts between the Köppen map and relief or latitude, listed with position, area, elevation and the correction
  needed in `ioaa_t_conflicts.json` (mask `ioaa_t_conflict_mask.npy`).
- *Köppen map revision (19 December 2026, `climatology/data/cls3.npy.gz`, `ioaa_koppen_revision.py`)*: from the map
  of 14 December 2026 (`cls2.npy`, kept as the previous state), (1) 230 specks (patches under 64 pixels inside another
  class) take the surrounding class; (2) where the map asks for more than relief and latitude allow (areas of 16 or more
  cells of the 20 km grid), the area takes the class of the IOAA normals: a patch of the old class lying mostly in the
  area changes as a whole and keeps its outline, otherwise the part inside a smoothed outline changes, and new classes
  meet along a smoothed majority boundary (no grid blocks). About 0.92 million km² (0.8 % of the land) change, mainly
  Dfd/Dsd/Dwd → Dfc/Dsc/Dwc on plateaus, Dwb/Dfa/Dfb/Dwa → Cwb/Cfa/Cfb/Cwa on subtropical coasts and lowlands, ET →
  Cfb/Cfa/Csb on low-latitude highlands. Smaller conflicts are corrected in the model (Plate 1, without limit). The
  models read the map by the class covering most of each grid cell (`ioaa_kmap.py`). Tavok is unchanged. Plate 5a:
  same class on 100 % of the land.

## Review of 22 December 2026 (corrections)

A check of every sheet against its own data (`ionio-full-review.md`, by the eurth-map agent) found rules that leave
straight edges, distances counted in pixels, breaks at the date line and some coding faults. What was corrected:

- **Köppen map of record** (`climatology/scripts/ioaa_koppen_revision2.py`, `climatology/data/cls3.npy.gz`,
  `koppen_revision2.json`): 6.37 million km² (5.7 % of the land) take the class the relief and latitude call for, along
  smooth, noisy limits instead of straight ones: the Cfb/Cfc limit, the tree line, the dry-summer limit in mountains, D
  climates in the subtropics, A climates too far poleward, Cs near the equator, BSh/BWh at the equator, forest climates on
  coasts facing year-round ice, hot deserts on high plateaus, warm D climates on high ground. **Tavok and the nations of
  the players (and the new nations) are protected and unchanged**; specks under 64 pixels revert. The official climate map
  (Map-Archive `Eurth/EurthKoppenMap_23122026`, made by `koppen_edition.py`) and every model now read `cls3`.
- **Temperature (Plate 1)**: continentality and the current term no longer walk map rows (sea distances on the sphere,
  `geodist.py`; fetch smoothed across rows, wrapping); the seasonal swing grows with latitude; B climates and EF are
  handled as the classes say; Tavok's fields are locked to their published values (`tavok_lock.py`, `data/tavok_lock.npz`).
  The energy-balance model starts its snow and sea-ice albedo at −2 °C and counts the unclassed land under the old legend
  box as ice.
- **Rain (Plate 2)**: soft floors for rainforest and monsoon, a cap for Mediterranean climates, a dryness threshold that
  follows the season of the rain, a second rainy season near the equator, no steps at class edges; Tavok locked.
  **Recharge (2c)**: storm runoff is no longer all recharge (see Plate 2c above).
- **Sea temperature and ice (4a, 8a, 8b)**: the currents are not counted twice; the open ocean stores heat (one month of
  lag, more offshore and on warm currents), set so that the northern March ice is the Earth's: northern ice now 16.3
  (March) and 3.4 (September) million km², southern 13.1 and 0.7 (before 27.8, 13.5, 27.9, 1.8). Snowmelt is slower in
  cold spells; "permanent snow" is described as it is computed (5 years in 9); the map's relief is the ice-sheet surface
  and the bed lies below it; the sea-level equivalent divides by Eurth's ocean area.
- **Biomes (6)**: one humidity test for every conifer class, Dsa/Dsb and Cwb by their rain and height, Mediterranean
  climates over 1,500 mm forested, wet monsoon lands moist forest, savannas to 1,500 mm, dry taiga opening to steppe or
  tundra (the Earth's taiga gets about 200–750 mm, Yakutsk 235). Shares now: moist forest 11.4 %, dry forest 4.4 %, savanna 10.8 %, tundra 1.2 % (before 7.8, 8.7, 9.1, 0.4; Earth 14.4, —, 15.8 and 8.7 % of ice-free land, Dinerstein
  and others 2017): still short of tundra and savanna, which follow the classes of the map.
- **Other plates**: wind at 100 m lower over rough cover and offshore zones clear of the sea ice of 8b (21); smoother
  trade-wind, monsoon and shear limits (3b, 9a, 9b, 21); CAPE referred to 1,000 hPa and storms started on high ground
  as on a lowland of the same potential temperature, so hail does not fall off with height up to about 2,000 m (9b); stratus on cold upwelling coasts (13);
  the ITCZ kept off the desert heat lows (3a); cyclone potential intensity collapsing over cool seas and storms decaying
  over land (10a, 10b); the subtropical gyre penalty with the right sign, salinity and the polar productivity ramp without
  steps (4c, 22); seagrass, salt marsh, cold-water coral and heat stress as on the Earth, the vent count and reef merge as
  the legend says (22); tides to 82° (15); dust with the right geologic units, wrapping at the date line (19); fire regimes
  for tundra and deserts, frost resetting the fire codes only after a week (20); the 2026 cold spell in each nation's
  own winter and no step on the 300 mm isohyet (12); the ice age's cooling spread over land and sea, rain falling 6.5 % per
  degree, cold dry land as tundra, the Holocene seasons fading across the equator (11); space weather, jet search bands
  and UV days counted day by day (17, 3c, 18).
- **IGS**: the Moho's height table (N1); the surficial sheet's temperature field (O1); four-degree cells named so (O2);
  the coastal 500-year flood class (O3); population found whatever the spelling, cities capped and their people on land
  (O4); lakes that overflow when their inflow exceeds their evaporation (O5); a hydropower reach with its river's regime
  (O6); volcano windows as discs, fault lengths in km, Vs30 from the neighbouring unit, the tsunami input cited as
  SIM 2026–7 (N3–N6); the right SIM numbers for heat flow and ocean-floor age; glacial deposits where the ice-age ice
  stood (A24), its rebound low in the north too (A25), lahar snow from Plate 8a (A26), uranium, peat and geothermal
  temperatures from the climate (A27, A28, A30), coal rank of young fold belts (P5), noise continuous at the date line (C).
- **Oil and gas (SIM 2026–14)**: the published fields are the record (`economic-geology/data/oil_record_2026.json`):
  places, names and oil stay (Basahlan 63 Gbbl). The gas of each nation is no longer scaled with its oil target (P1): it is
  the geology's, scaled to Eurth's total; the lore's gas (Garindina, Kalei, Cherkessk) stays. Since the third check (T1)
  the record keeps the gas too, field by field: that of the draw of 23 December, morning. World gas 1P 198.4 Tcm (was
  233.7). Deep water is 400 m of water or more (P2). The 370 km zone stays in pixels, so that no field changes nation.

Also corrected afterwards (the items first left out):
- **Plate motions (M1, M3, M7)** (`tectonics/scripts/euler_forces.py`): each plate turns about the axis of the torque of
  the forces its boundaries put on it (slab pull, ridge push, collision resistance) against basal drag, at the speed of
  the force model of `euler.py`; no plate moves due north, south, east or west any more. The boundary types, volcanoes
  and earthquakes are kept: 96 % of the divergent and 96 % of the convergent boundary samples move as their type says.
  Plates joined by rifts inside continents are coupled, so those rifts open at a median 2.8 mm a year (p10 0.8, p90 6.0;
  Earth under 1 to about 6, Afar 15–20; before 48). The hotspot tracks, speeds and azimuths of `volc.json` follow the
  new poles, and the palaeogeography follows them for the last 40 Myr.
- **Ocean-floor age (M2)** (`geothermics/scripts/heatflow_model.py`, now in the `heatflow` pipeline): the floor moves away
  from its ridge at least at 0.7 of its plate's speed, and beyond 150 Myr the age grows ever more slowly (to about 230)
  instead of stopping at 180: 3.5 % of the floor is older than 160 Myr (before 17.5 %, most of it exactly 180); mean age
  55 Myr. The age statistics of SIM 2026–5 are written by the same script.
- **Charted currents (K3)**: a long zonal arrow runs with the mean surface wind over it, and the boundary currents are
  checked from 10° to 65° (was 15–55).
- **Ozone (A18)**: a tropical zonal wave of about ±5 DU. **Cyclone genesis (A23)**: a gradual ramp from 3° to 12°.
- **Savanna (E9)**: tropical savanna climates with up to 1,700 mm and a dry season of more than four months.
- **The 370 km zone (D)** is measured on the sphere; the published oil fields keep their nations (the record).

Second check (22 December, late; S1–S12 of `ionio-second-check.md`), corrected: the wind-shear map of Plate 10a (a
line lost in a comment); deserts that burn a little have "rare fires"; the band of two rainy seasons (2b) and the
Holocene seasons (11) follow a wandering thermal equator, not parallels; the tides are back at 76° and a 30 s step
(at 82° a polar once-a-day mode grew over the ten days of the run); the stratus term only on dry subtropical coasts
within about 80 km; rain under a class floor is lifted into 0.65–1 of the floor in proportion and Csa runs smoothly
toward 950 mm, so no class gathers above its floor; the ice-cap cap of Plate 1 no longer reaches the tundra beside it;
the ice-age cooling varies inland with the continents and the relief, and its sea-level figures use Eurth's ocean;
conifer forest needs 350 mm; the sea ice is set for each hemisphere on its winter (north 15.4, south 18.5 million km²);
the biome rules' latitude tests carry a noise of about 3°, and mangroves grow on arid coasts to about 36°; in the
Köppen revision Antargis is the land south of 58° S joined to the pole and its distances are on the sphere (it now
reads the map of 19 December, `cls3_19122026.npy.gz`); the bathymetry noise and the magnetic blend join at the date
line, and `mag_model.py` is in the `magnetic` pipeline, so the stripes follow the new ocean ages.
Addendum to the second check: lone specks of 15 px or fewer against land of another zone take the commonest class
round them (outside the protected nations; islands of one zone are kept), and each field of the oil record takes its
basin number and name from the run's own basins (S13). `tools/run.py --no-ioaa-psd` builds the plates and overlays
without the IOAA PSDs.
Third check (23 December; `ionio-third-check.md`), corrected: the gas of each nation is no longer drawn afresh at
every run (T1, above); where the sea freezes in winter the ice left in summer holds the water near freezing, a term set
for each hemisphere on its summer minimum (north September 5.8 million km² at 15 %, Earth 6.3; south February 2.9, Earth
3.1; Tavok's seas left out); in Af, Am, Csa and the cold humid forest the rain keeps each cell's rank but takes the
class's Earth distribution, reached over about 40 km inside each class from its edges with other land (published: Af
1,520 / 2,500 / 4,020 mm at 5 / 50 / 95 %, Am 1,120 / 1,970 / 3,520, Csa 420 / 610 / 1,000), so no class gathers above a
limit (T4); a tundra's summer month (July north, January south) is at least 0.5 °C (S8: ET land under
0 °C in both months 8.6 %, was 31 %); the wettest month changes hemisphere at the wandering thermal equator (S3); the
ice-age cooling of the open sea follows today's current anomalies (S9); highland Dfb forest needs the humidity test too
(S10); the ozone waves have soft limits (no flat sectors); class edges that run 60 px or more along a parallel take a
wavy course (A3, the wedge at 51.75° S). The Dolch-Adisi plate moves west by its forces (slab pull on its west, ridge
push on its east), not by a fallback (T3).
Review of 23 December (`docs/reviews/review-2026-12-23-1.md`, R1–R13) and the fourth check (U1–U4), corrected: rain of
equal value is ranked by a smooth noise field, not by rows (R1); Csa is brought back to its distribution after the
monthly split (R2); the summer sea-ice term acts round each hemisphere's melt minimum and toward the pole, and the
ocean heat fades beyond 78° (R3, U2: north 6.3 million km² in September, its minimum, 99 % of 80–85° N covered; south
3.1 in February, its minimum, January 6.9); the tundra lift spreads over the summer months, toward 0.5–2.5 °C, on the
10 km fields too (R4, U3: ET under 0 °C in January and July 0.4 %); Tavok's biomes and seas as before the third check
(R6); each fault draw is seeded by its place (R7); the ozone has a smooth field in latitude and longitude and its mid-
latitude wave starts at 20° (R9); class edges of 30 px or more along a parallel take an irregular course (R10); the
thermal equator is the model's ITCZ (R11, U4); Af and Am keep Köppen's driest-month rule (R12); the gridded shares of
tree cover, wetlands and peat are drawn smoothly, not as 44 km squares (R13); the remapped rain is reached over about
60 km inside each class (U1). The protected nations are taken from the map's borders (R5), and the Köppen map of
23 December is kept wherever the earlier raster protected it (the owner: the only valid map).
Second review of 23 December (`docs/reviews/review-2026-12-23-2.md`, V1–V13), corrected (V9, V10 and V13 were not, and are
taken up below): the rain blend counts only
edges with other land and is bounded at the class's range (V1), Am has at least 1,060 mm (V2), the ITCZ of Plate 3a is
smoothed and wanders by about ±1.5° (V3, U4), the sea-ice weights rise smoothly from a wandering latitude (V4: north
September 6.3 million km², 100 % of 80–90° N covered; south February 3.1), the ice model's distance wraps at the date
line (V5), the frozen seas' anomaly is zero (V8), the tundra lift is light on memory (V11: ET under 0 °C in both January
and July 0.4 %), and `tools/run.py` builds the atlas plates the IGS maps read before them (V12). The Köppen revision
starts from the latest map of record: Tavok and the protected nations (by the map's own borders) keep its classes, the
rest follows the rules (V6, V7; the owner, 24 December: always the latest maps).
Third review of 24 December (`docs/reviews/review-2026-12-24-1.md`, W1–W15): the Köppen map of record is the latest
published one and stays as it is (the rules of 19 December run only with `IOAA_KOPPEN_FROM_19DEC=1`, since they are not
idempotent), the revision is the first pipeline of the atlas (`ioaa-koppen`) and reads the record from
`climatology/data/cls3.npy.gz`, and this issue's edition is dated 24 December (W1); `ORDER` in `tools/run.py` follows what
each pipeline's scripts read and write (W2); the ITCZ is smoothed in the pressure model, so every plate reads one line
(W7); the fire weather has a seed for each cell (W8); the physiographic provinces keep their numbers (W11); the polar
productivity varies along the parallels (W13).
Fourth review of 24 December (`docs/reviews/review-2026-12-24-2.md`, X1–X13), corrected: the humid cells near the dryness
threshold are spread once, by rank, after the class loop (X1: over 1.05–1.35 of it, now to twice it, see Y9; W4's formula
had piled 10 % of humid land at 1.2); Af, Am, Aw, Csa, Csb, Csc, ET and the cold humid forest take their Earth distributions by rank,
reached over about 40 km from their edges with other land (X7; since the fifth review Af 1,650 / 2,480 / 4,000 mm at 5 / 50 / 95 %
by area, Am 1,380 / 1,950 / 3,510, Csa 420 / 630 / 980, Aw 840 / 1,280 / 1,990, ET 110 / 250 / 710); the cyclone
candidates are drawn by their number from a fixed ceiling of the genesis density, with the seed in the hash (X2); the
polar sea surface varies along the parallels and the summer-ice weight is full by 82° (X3; sea ice at 15 %: north
September 6.3 million km², south February 3.1; September 80–85° N 92.9 % covered); Plate 4a's anomaly has a band centred
on zero (X4); the oil basins' own ids and the oil-sand and shale plays are part of the record (X5,
`oil_plays_2026.npy.gz`); the ocean rain varies by about ±6 % along the parallels (X6); the Köppen revision's report of
the rules of 19 December is kept (`koppen_revision2.json`; a run from the record writes `koppen_record.json`, X9); the
Köppen edition carries the credit line as rule 6 writes it, under the Creative Commons icons (X10); Tavok's fire and
storm fields (Plates 20 and 9b) are locked as its temperature and rain are (`tavok_lock_derived.npz`, X11). No ET cell is under 0 °C
in both January and July (monthly normals of 25 December).
Fifth review of 24 December (`docs/reviews/review-2026-12-24-3.md`, Y1–Y14): Y3 and Y4 corrected (the owner, 24 December:
those two alone). The uranium and thorium deposits (`coalu_record_2026.json`) and the mineral deposits, seafloor sulphides
and cobalt crusts (`min_record_2026.json`) are records, as the oil fields are: those published on 24 December (Map-Archive
3ed9902) are read back, so the climate no longer redraws them, and the national figures of SIM 2026-14b and 2026-13 are
again the published ones (uranium 2P: Kalei 85 kt, since 1 January 2027 724, Marchyydion 281, Suverina 129, Westland 105, Tagmatium 29, Poja 11, since 45 with its Kezanoi deposit moved into it).
Poja's coal (24 December, the owner; review C2, path B): Poja's coal basins are again those first published on 18
December, the Zelemkhovo Coal Basin (40,900 km², two thirds sub-bituminous) and the Gorlenje Coalfield (17,400 km², two
thirds lignite), whose outlines the geology of later runs no longer gave (the lore circle now lies mostly on the Cenozoic
fold belt, so the model drew only the small Hiraj Coalfield, 11,600 km²). Their outlines and ranks are a record,
`coal_poja_2026.npz`, read off the coal overlays published on 18 and 19 December (Map-Archive e8a1b8ee, 9d25ed10): the
edge is the middle of the drawn outline; under the deposit symbols (108 of 891 cells) edge and rank are inferred, so that
each basin has its published area. They take the place of the model's coal in Poja; their figures are those of 18
December, scaled to the request's 12.5 Gt proved (1P). Density about 0.2 Mt/km². No hard coal: the request names a
Donbas / Ruhr type, and the basins are, as on 18 December, lignite and sub-bituminous (the owner chose this path
knowing it). Baltica's drop out of Table 2 (C3) and the symbol on the Poja–Ulfheimr border (P9) are left as they are
(the owner). Open: were a basin ever shared, the whole basin would be scaled, the neighbour's part with it (C9).
Tavok's derived plates (24 December, the owner; review Y11): besides Plates 20 and 9b, Tavok's land cover (cover,
tree cover), lakes and wetlands (wetland, share, peat carbon), river runoff, discharge and regime, hydropower (gross
potential, its density, pumped storage) and groundwater recharge are put back to the published issue of 24 December
(Map-Archive 3cd4db2, the data in the repository then), in memory, before any statistic is taken (`lock_array()` in
`tavok_lock.py`), so that tables and maps agree. A river that mostly drains other lands, as the one along Tavok's border,
keeps the model's discharge over its whole course. Snow (Plate 8a) and tornadoes (Plate 9a) are
locked too: their published fields were never kept, so the lock holds those of the rebuild of 25 December 2026, which
fall in the published classes on Tavok (checked against the fills of Map-Archive; tornado days and days of significant
tornadoes were moved by at most a hundredth of a day at class edges to do so). No flag turns Tavok's lock off.
Since the review of 25 December (E19) sea-level pressure (Plate 3a), the winds at 10 m (3b) and at 250 hPa (3c), the wind
energy of Plate 21 (wind at 100 m, power density, capacity factor) and the instability and peak months of Plate 9a are
locked the same way: fields of the rebuild of 25 December, moved the least that puts them in the classes the published
fills show on Tavok (about a dozen pixels of Plates 9a and 21, at class edges, still differ).
Names (E20): `climatology/data/ioaa_names_2026.json` keeps the named local winds of Plate 3b with their places, the
upwelling areas of Plate 4b, the Ahrana steppe of Plate 6 and the named storms of 2026 of Plate 12 as published; the
figures beside them are the model's. `IGS_NEW_RECORD=1` names them again.
Fifth review, the rest (25 December, the owner: all the Y findings). **Rain:** Aw ends at 2,250 mm and its driest month takes a
smooth distribution by rank, half of its limit in the median (Y2, Y10: 621 Aw cells read as Af and a quarter of Aw lay
within 2 mm of the rule; now none and 0.6 %); the dry-winter classes have one dry season and take their seasons from the
geographic hemisphere (350 Cw cells read as Cf); the check of Plate 5a now differs from the map on 300 cells, all at the
limit of the dry and polar classes (1,286 before). The humid cells under twice the dryness threshold are placed by rank on
a density that falls evenly to that of the wetter cells: no shelf, no step at 1.35, and the order of equal cells comes from
the physical guess, not from noise (Y9). **Seas:** over the open sea the air of Plate 1 is smoothed over about 2.5° and a
field of about ±0.3 °C in basins 1,500 km across is laid on it, so the anomaly of Plate 4a has no stripes and no step at
the date line (Y1). `geodist()` measures by bands of 40 rows and its distances step from band to band, by up to 700 km near
the poles: the straight ice edge along 75.6° N lay on such a step; the sea surface and the ice now use `geodist_exact()`,
on the sphere, and the ice has loose cover (1–14 %) beyond its 15 % edge (Y7). Other models still use `geodist()`; its
steps may be some of the straight edges listed as open. **Records:** the closed and open lakes of SIM 2026–27
(`basins_record_2026.json`), so the list of basins and its numbers stay as published while the discharges follow the rain
(Y5); the oil record's cells that are both sand and shale are read as both (Y6); the 40 main ecoregions of Plate 6 keep
their names where a region of their biome is still there. **Other:** the annual rain equals the sum of its months in the
band round Tavok (on three cells of its border the map's published band is kept instead, F23), and Tavok's rain is the published one on every cell that touches it (Y12; the rest of Y12 was cured
with the locks); storms above the ceiling of the genesis density are drawn from further candidates, not lost (Y13);
`koppen_edition.py` stops with another version of psd-tools (Y14). Its review (`review-2026-12-25-2.md`, F1–F42) added: the eight
tornado alleys of Plate 9a and the four derecho corridors of Plate 9b are a record (`storm_regions_2026.npz`, F28, F29); Plate 2a is drawn after
the monthly model, which writes the final annual rain (F1: the sheets until now showed the rain before its last
corrections, on 3 % of the land in another band); the cyclone basins and their name lists are a record (F2, F19: the southern one had split in two);
the order within the ranks of Y9 opens the groups of single classes (F3); the southern ice is least in February (F4); the
ice thickens from 15 % at its edge without a jump (F6), and `data/sea_ice` holds the ice from 15 % only (F7); on Tavok's
seas the anomaly of Plate 4a, and on four border cells the annual rain, are those of the published maps (F8, F1). Open: the
icebergs are drawn from one stream, so they change with the snow of Plate 8a (F9); Kaseka savannas is now part of its
neighbour (F10); the ranked lists of the caves (SIM 2026–21), dust deserts (Plate 19), ecoregions (Plate 6), fire regions
(Plate 20), water masses (Plate 4c) and reaches (SIM 2026–32) follow the new rain, so some members and numbers changed (F30). Side effects, all of the rain: about 4 % of the land
changes biome, mostly steppe to broadleaf forest and tropical forest to savanna. Tavok's climate is unchanged.
Its review (`review-2026-12-24-4.md`, Z1–Z8) added: the metallogenic provinces (`min_provinces_2026.npy.gz`) and the coal
basins' figures are part of the records too (Z1, Z2); a missing record stops the build unless `IGS_NEW_RECORD=1` (Z4);
the mineral lore deposits come from the lore lists of the run, in the record's order, so new requests still take effect and
the published sheet is unchanged (Z5, Z9); the uranium and thorium deposits drawn by the model take their nation from
today's borders (Z6), while their lore deposits and the coal basins keep the record's (Z11, Z13: a new uranium or coal
lore request needs the record edited; Z15: the Poja request on the Kezanoi basin margin, which lay on the Baltica side of the border, was moved into Poja on
24 December at the owner's request, to 1564, 472, on Cenozoic sandstone of Poja clear of other deposits and of the coal basins (about 40 grid cells
from the Kezanoi Basin's centre): Poja's uranium 2P is 45 kt, Baltica's 0). The sheets: minerals SIM 2026-13, coal and uranium SIM 2026-14b
(Z3); the geothermal sheet (SIM 2026-15), which reads them, is back to its published hot-dry-rock area (Z7). Open: the
coal basins' outlines on the overlay follow the geology of the run (Z2), the one IOCG by-product deposit is in both
records (Z8; 84 by-product deposits, Z14), the province record and the coal-basin part fall back to drawing if
missing and `--check` does not list the records (Z12).
**Corrected on 26 December 2026** (in the scripts first, tried model by model on the data of run 14; in the published maps, the data in `data/` and
the figures in this file since the full rebuild of the same day, run 15, reviewed in part 11):
- *Distances*: `geodist()` is the great-circle distance everywhere, without the steps between bands of latitude; the banded one
  (`geodist_banded()`) is kept only for the seas round Tavok, which stay as published. Near the South Pole, where the old distance to the sea was wrong by
  up to 750 km, the ice cap changes by up to 3.8 °C in a month (F89).
- *Temperature (F1, W12)*: the cells that the Köppen map pushes to a class threshold are placed by rank on a density that falls evenly from it.
  The largest 0.1 °C bin of a class: Csc's coldest month 90 → 13 %, Dfa's 58 → 6, Dfb's warmest 47 → 5, Csb's 63 → 14. Some small classes
  are still gathered: Cwc's warmest month 47 % (651 cells), Dwa's coldest 24, Cfc's both 19, Dfd's warmest 18, Csc's fourth warmest 33 (F68). No threshold is broken on the monthly
  grid, the sea is unchanged on it (0.04 °C at most; F66; on the 10 km grid of Plates 1a–1c some coastal sea moves by up to 1.5 °C, F88) and Tavok's normals are locked on every cell that touches it.
- *Rain*: Dwa and Dwb no longer gather over the dryness threshold (F21: the largest 0.01 bin 7.7 → 2.5 % and 11 → 3 %; Dwc, 333 cells, 6 → 9 %); over the polar seas, where
  all months are alike, the wettest month is that of the nearest sea that has one (W13, E39); ties alone are broken by noise (V13).
- *Sea ice*: south of 50° S the sea takes the air of half a month later, since Plate 1 lags there: 4.5 million km² in January (8.3 before, Earth
  about 5), 11.8 in December, the winter and the summer minimum unchanged. Icebergs have random numbers of their own cell (F9).
- *Ice age (Plate 11)*: the relief under today's ice sheet is ice, not rock; the glacial ice of Antargis had come out thinner than today's. The sea
  level is found by iteration at every run: about -96 m, with 96 m of ice beyond today's 89 (before -65 and 37); the specks of today's snow are not counted as ice sheets (F70). The polar cooling varies along the
  parallels, and the green deserts are cooler in summer than today (F56). Tavok's cooling and Holocene anomaly are locked; its glacial ice follows the model.
  The ice age reaches the geology and the hazards too: ice came to 10 km from Tagmatika, so the capital stands on glacial deposits (Vs30 988 → 319 m/s, the
  shaking of 2 % in 50 years 0.056 → 0.099 g, subsidence 0.6 → 11.7 mm a year), and so does Verrone (0.062 → 0.110 g; F111).
- *Deltas (Plate 16)*: every delta keeps its published ground and rate of sinking, whatever the number of deltas found; Adramittion Delta, whose ground
  is now mapped as glacial, stays a delta: its mud came after the ice (F107).
- *Straight edges*: volcanic ash falls in fans about the mean wind with soft edges (SIM 2026–18; its lowest class, 1 in 100,000 a year, covers 5.3 % of the globe, 3.3 before; F71). SIM 2026–20: the cause was not the
  square window but the box of a province, which was not enlarged when it took in a neighbour in the same pass, so that later merges cut it; now 65 provinces
  (71 before), none with a straight side. Names and numbers are a record (`physio_record_2026.npz`, F67), but six provinces were pieces cut that way and are
  gone: East Argis Ranges, Lake Kitezh Coastal Plain II, Northeast Orient Shield, South Azania Uplands, South Burania Uplands and Southeast Alharu Coastal Plain.
  None is new; seven others have another number. Southwest Orient Plains takes in Northeast Orient Shield (2.0 million km²) and Lake Kitezh Coastal Plain
  the former South Burania Uplands and part II (2.6 million km²; F91, F108). All 40 named geologic
  provinces of SIM 2026–9 keep name and number (`prov_names_2026.json`). The geologic provinces and the age of the sea floor join at the date line (61 → 9 rows, as between any two columns).
- *Faults (N4)*: the maximum magnitude by kind of slip (Wells and Coppersmith, 1994, table 2A), a normal fault counted up to 110 km. Klimatos Thrust, a small intraplate fault of Tagmatium, is no longer drawn. Two volcanoes of
  Kíziáuke (P1, P2 of SIM 2026–18) gain a snow cap, their threat level stays Moderate (F93).
- *Records*: outlines and ranks of all coal basins (`coal_rank_2026.npy.gz`, Z2); by-products of the uranium record follow their deposit (Z8, Z14); coal shares
  follow a change of the borders (Z13); the neighbour of a shared lore basin keeps its coal (C9); the fit of the continents (`paleo_fit_2026.json`, SIM 2026–26);
  `--check` lists every record, a missing one stops the build, and `IGS_NEW_RECORD=0` is not a new record (Z12). `IGS_NEW_RECORD=1` names things anew for that
  build only: to keep the new names, the record files must be written again (F92).

Not faults, or left as they are: the tree line (A4, in the Köppen rules since 22 December); the 80–85° N September ice (the Earth's oldest ice lies there);
the annual rain of two cells on Tavok's border (F23) and the stored wettest month of its lock (R6, read by no script), since Tavok's climate is not touched; small
patches on Tavok in maps that are not its climate (E40); maps that follow the rain, the climate or the ice (R8, V9, X12, F10); the wind-borne edges of
Plate 19 (F52); region numbers of Plates 20 and 9b that no sheet prints (D33); the hydrogeology, which reads its springs from a record
(D31); the Köppen edition, made by hand when the owner changes the map (X13). F5 and F6 of the check of 22 December: their text is no longer at hand.

Corrected on 26 December 2026, without a rebuild of the other maps: Plates 10a and 10b say the length of their records (100 years, 87 storms
a year; 1,000 years, 88), the label of the South Oriental Ocean basin stays on the map and the months stand over their cells (F34); the
PSD of the tectonic map no longer shows hidden grid lines, and the titles of its polar insets and its graticule labels are in place (E42, F33):
it differs from the sheet by 0.0001, before 0.0019.

Plate 11, panel E (F52), the same day: the class edge along 54.5° N, 1,616 pixels of land in three runs, is gone (the longest run on
land is now 192 pixels); Tavok is as published. The sea level of Plate 11, then -65 m, has been found again since (see above).

Open from the review of the full rebuild (part 11): some aquifers and rivers join or part at a threshold, so a small change moves them much (Circeii Aquifer
System 217 → 322 thousand km², Ferrefaaierhafen River 2,256 → 1,741 km; F112); a fifth of the glacial ice outside Antargis has the model's least thickness, 50 m,
and SIM 2026–22 lists four such ice sheets that Plate 11 calls tropical ice caps (F113); 42 mineral deposits change their geologic province in `minerals.json` (F114);
the March sea ice has a small step at the date line, 19 rows of 4,000 (F115); the label of Adramittion
Delta on Plate 16 has moved about 2° west (F128).

Not changed: the magnetic pole of Plate 17 (a lore setting, `geomag_pole.json`, at the owner's choice); the arc
volcanoes, about 305 km from their trenches, within the Earth's 100–300 km (means 240–280).