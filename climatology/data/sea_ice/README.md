# Monthly sea ice of Eurth (IOAA Climate Atlas, Plate 8b)

The sea ice behind Plate 8b, month by month, for use in other tools (for example the interactive map's trade routes).
Written by `climatology/scripts/ioaa_ice_model.py` (pipeline `ioaa-plate8b`), December 2026.

## Grid

All files are on the model grid: **2000 × 1000 cells**, equirectangular, 0.18° a cell, row 0 at 90° N, column 0 at 180° W.
Cell (row r, column c) covers latitude 90 − 0.18·r to 90 − 0.18·(r + 1) and longitude −180 + 0.18·c to −180 + 0.18·(c + 1).
To match the 8000 × 4000 map, scale by 4 (nearest neighbour).

## Files

| File | Contents |
|---|---|
| `conc_01_jan.png` … `conc_12_dec.png` | sea ice concentration of the median year, in per cent (8-bit grayscale, 0 to 100); 0 on land and open water |
| `icemon.png` | the number of months a year with ice (concentration 15 % or more in the median year), 0 to 12 |
| `sea_ice_monthly.npz` | the same as NumPy arrays: `conc_pct` (12 × 1000 × 2000, uint8, %), `prob_pct` (12 × 1000 × 2000, uint8: the share of years with ice, %) and `icemon` (1000 × 2000, uint8) |

Plate 8b's March and September maps are `conc_03_mar` and `conc_09_sep`; its ice edge is the 15 % line.

## The model in brief

The sea freezes where the month's sea-surface temperature (Plate 4a) is at or below −1.75 °C. Concentration grows with the
distance from open water (about 200 km from the edge to full cover), with a spread from year to year (nine percentiles; the
files hold the median year). **Since 20 December 2026 the coast is not an edge**: the distance is measured to open water only,
so ice is full against the shore in winter (landfast ice), as on the Earth; until then the ice thinned toward every shore.
