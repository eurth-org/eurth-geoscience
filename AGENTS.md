# AGENTS.md

Instructions for any AI agent (Claude, Codex, Copilot, Cursor, Gemini or others) working in this repository.
Read this file before you change anything. The README describes every map and model in detail; this file says how to work.

## What this repository is

The scientific maps of the fictional planet **Eurth**: the *Scientific Investigations Maps* (SIM) of the fictional
**Ionian Geological Survey (IGS)** and the *Climate Atlas of Eurth* of the fictional **Ionian Oceanic and Atmospheric
Administration (IOAA)**. Each map is made by code from model data: a sheet (PNG 4800 × 3400), overlays for the online
map (PNG 8000 × 4000) and layered Photoshop files (PSD). The published files live in a second repository,
`eurth-org/Map-Archive`.

- Owner and approver: Ionio (Ulisse Wolf). He is staff: his request is the approval. He usually writes in Italian;
  answer in the language he writes in. Everything on the maps, in the code and in this repository is in English.
- Map art © Stijn Vogels (Orioni) and Colucci Giovanni (Ionio). Maps and data: CC BY-NC-ND 4.0 (`LICENSE-DATA.md`).
  Code: PolyForm Noncommercial 1.0.0 (`LICENSE`).

## Rules that are never broken

1. **Tavok's climate cannot be modified.** No change to the climate fields, the Köppen map or their inputs may alter
   Tavok's climate.
2. **Uploaded and source files are read-only.** Work on copies; never edit the owner's or the cartographers' files in place.
3. **Do not move cities.** Their positions come from the political map (`cities_2026.json`, `map_places_2026.json`).
4. **Lore requests are "lore rules"**, applied after the calibration of a model, only where the science allows them, and
   recorded (`economic-geology/data/lore_requests.json`, `climatology/data/biome_lore.json`, `protected_lore.json`).
5. **Settled figures stay**: Basahlan's oil is 63 billion barrels. Do not recalibrate a figure the owner has fixed.
6. **Every sheet carries the credit line** `Map © Vogels & Ionio (Ulisse Wolf), CC BY-NC-ND 4.0`.
7. **Never run `git checkout -- .`** (or any command that throws away uncommitted work) unless the owner asks.
8. **No force push and no history rewrite** without the owner's explicit word. Push branches by name.
9. **Do not send zip files** to the owner: deliver the sheet PNG and publish the rest.
10. **Names**: a name from the political map, the lore or the owner is canon. A name you invent is provisional, marked
    with `*` on the sheet and said so in your reply. Never present an invented name as canon.
11. **Adversarial review is mandatory.** No new map, model change or rebuild is delivered as done until a reviewer that
    did not write the change has tried to break it (section "Adversarial review"). The author never reviews its own work.

## Layout

- One folder per science (`tectonics/`, `volcanology/`, `seismology/`, `geothermics/`, `geomagnetism/`,
  `marine-geology/`, `geology/`, `crustal-geophysics/`, `economic-geology/`, `topography/`, `climatology/`), each with
  `scripts/` and `data/`. `tools/run.py` is the runner. `docs/earth_scientific_sources.md` lists the real Earth
  sources behind every fictional citation. `branding/` holds the IGS and IOAA emblems.
- `build/` (gitignored) is a **flat** staging folder: `tools/run.py` links every script and data file of the IGS
  sciences into `build/` and those of `climatology/` into `build/clim/`, and unpacks `.gz` arrays.
- **Because `build/` is flat, a file name must be unique across all science folders.** Staging stops on a clash.
  Before you add a script or a data file, check that its name is not taken anywhere (`git ls-files | grep NAME`).
  Generic names (`hydro_model.py`, `map.py`, `data.json`) are traps: use a prefix of your map.

## Building

```bash
python tools/run.py --list            # maps and groups
python tools/run.py --check           # stage and check that every pipeline step exists
python tools/run.py NAME [NAME ...]   # build maps (IGS names, or ioaa-plateNN)
python tools/run.py igs | atlas | all
```

- Scripts run inside `build/` (IGS) or `build/clim/` (IOAA). Editing a file in `build/` edits the source through the link.
- A pipeline is an entry of `PIPELINES` in `tools/run.py` and its name goes into `ORDER`, after the maps it reads.
- Some scripts take long (the tide model about 15 minutes); the workspace may have little memory and disk: run one
  heavy pipeline at a time, and clean temporary files you made.
- `build_ioaa_psd.py` without arguments rebuilds every IOAA PSD (about half an hour); give it the plate keys
  (`python build_ioaa_psd.py 21 22`) when only some changed.

## Building on GitHub

`.github/workflows/rebuild-maps.yml` ("Rebuild the maps", started by hand from the Actions tab) builds on a GitHub runner
(4 CPUs, 16 GB, free for this public repository) with `tools/run.py --parallel N`, and with `publish` on copies the
results into `eurth-org/Map-Archive` (`tools/publish_archive.py`: only files already in the archive, byte-checked) and
pushes them. It needs the secret `MAP_ARCHIVE_TOKEN` (Contents: read and write on Map-Archive). It does not commit
back to this repository: the data files a build changed are listed in the run summary. A new map still gets its
README row and badge in Map-Archive by hand. Package versions for the runner are pinned in `tools/requirements-ci.txt`.

## Making a new map

Follow the latest map of the same agency; copy its structure rather than inventing one.

- **IGS sheet** (template: `seismology/scripts/multihazard_map.py`, `topography/scripts/hp_map.py`): `X_model.py`
  (writes `data/X.npz` and `data/X.json`), `X_map.py` (the sheet), `make_X_layers.py` (writes `X_sheet_layers.py` and
  `X_overlay_layers.py`), `X_extra_overlays.py` (overlays at 70 %, alpha 178), `build_X_psd.py`. Layout: main map
  axes `[0.035, 0.415, 0.705, …]`, explanation at `[0.765, 0.44, 0.22, 0.48]`, three small maps, two tables at the
  foot, title block at x = 0.77, header "Ionian Geological Survey" with the program, footer with the SIM number.
- **IOAA plate** (template: `climatology/scripts/ioaa_p21_map.py`, `ioaa_p22_map.py`): `ioaa_X_model.py`,
  `ioaa_pNN_map.py` (sheet and overlays through `ioaa_layers.tag/mark/export`), an entry in `PLATES`, a `panelsNN()`
  and `OVL` entries in `build_ioaa_psd.py`. Font Fira Sans.
- **Data**: grids of the model are 4000 × 2000 (IOAA often 2000 × 1000), maps and overlays 8000 × 4000,
  equirectangular, origin at 180° W, 90° N. Store large arrays as int16 or float16: files over 50 MB are refused.
- **Science**: model each map on a real survey product (USGS, NOAA, WHYMAP, Global Wind Atlas…) and calibrate it on
  the Earth; say the Earth comparison on the sheet. Read the inputs of the other maps (they are listed in the README)
  rather than inventing data, and keep figures consistent between sheets: if a new map supersedes a figure of an
  older one, update the older one (as Plate 21 did for Plates 3c and 13).
- **Nations**: `nations.npy` and `nations_oil.json` (rasterised by `oil_model.py` from
  `economic-geology/data/nations.geojson`, land plus 370 km offshore). When the GeoJSON changes, rebuild every map
  that reads them (`grep -l nations.npy */scripts/*.py`).
- **Citations**: in the Ionian manner (Earth authors in Ionian form, Ionian journals and agencies, years and pages kept);
  add the real source to `docs/earth_scientific_sources.md` (section of the map and the alphabetical bibliography).

## Checking before delivery

1. Look at the sheet (render a reduced copy and a few crops): no overlapping text, no cut words, legends complete.
2. The PSD composite must match the PNG (mean absolute difference about 1e-3 or less).
3. Numbers on the sheet agree with the JSON and with the other sheets that quote them.
4. `python tools/run.py --check` passes; `git status` is clean after the commit.
5. The adversarial review is done and its report is in `docs/reviews/` (section "Adversarial review").

## Adversarial review

Every change that alters what a map shows (a new map, a model or calibration change, a correction, a full rebuild) gets
an adversarial review before it is reported to the owner as finished. Its purpose is to find what is wrong, not to
confirm what is right: the reviewer assumes the change is broken until the measurements say otherwise.

- **Who**: a separate agent or session that did not write the change and has not seen the author's reasoning: it gets
  the commit range, the published files and the request, nothing else. If no second agent can be started, say so to
  the owner and deliver the work as **unreviewed**; never review your own work and call it reviewed.
- **What it reads**: the whole diff of the change, and the published outputs (overlay PNGs, fill PNGs in `Fill/`,
  `.json` and `.npz` data), measured side by side with the issue before, by script. Looking at pictures alone is not a
  review.
- **What it must try, at the least**:
  1. *Artefacts*: band edges along a parallel or a meridian (runs of 100 px or more, 80 px over land), a break or step
     at the date line, flat sectors from hard clips, lone specks, seams between tiles or grids.
  2. *Piling*: classes or values gathered at a floor, a ceiling, a clip or a calibration target (read the histogram of
     each band against the Earth's).
  3. *Earth comparison*: every figure the sheet or README states against its real source (the README figures included);
     a figure that moved without a change meant to move it is a finding.
  4. *Side effects*: what changed in maps the request did not touch (share of each map that changed band), and whether
     a figure drawn at random changes from run to run when it should be fixed.
  5. *The rules*: Tavok's climate unchanged (rule 1), protected nations and cities unchanged, settled figures unchanged
     (rule 5), the credit line on every sheet, provisional names marked.
  6. *Consistency*: numbers on each sheet against the JSON and against every other sheet that quotes them.
- **Its report**: `docs/reviews/review-YYYY-MM-DD-N.md`, one finding a line or a short paragraph, each marked
  **[M]** (measured on the outputs) or **[C]** (read in the code), with the file and line or the map and place, and
  "fixed", "open" or "not a fault" once dealt with. Findings are numbered and keep their numbers in later reviews.
- **After it**: every finding is fixed and checked again by the reviewer, or listed as open in `README.md` with its
  number, or answered with the reason it is not a fault (as T3 of the third check of 23 December 2026). A fix makes a
  new change, which gets its own review. Tell the owner, in the summary, how many findings there were, what was fixed
  and what is left open.
- The owner's own checks (the reviews of 22 and 23 December 2026 by another team's agent) do not replace this one: they
  come on top of it.

## Delivery

1. Commit and push `eurth-geoscience` (branch `master`): scripts, the data the pipeline keeps in `data/`, the runner,
   a paragraph for the map in `README.md` (table row and description) and its sources in `docs/`.
2. Copy the sheet PNG, the overlays and the PSDs to `Map-Archive` (`https://github.com/eurth-org/Map-Archive`, branch
   `main`; folders `IGS/Map|Overlay|PSD` and `IOAA/Map|Overlay|PSD`), add the README row, raise the badge count,
   check the copies with `cmp`, commit and push.
   The repository was renamed from `map-archive` to `Map-Archive`, and a session may clone it under the old name, so
   GitHub prints "This repository moved" at every push. Before the first push of a session, run once in the clone:
   `git config url."https://github.com/eurth-org/Map-Archive".insteadOf "https://github.com/eurth-org/map-archive"`
   (`git remote get-url origin` must then print `.../Map-Archive`). Do not use `git remote set-url`: the session may
   write the old address back into `remote.origin.url`; the rule survives that.
3. Only after the adversarial review (see above): send the owner the sheet PNG alone, with a short summary in his language: what the map shows, the main figures,
   and every choice of yours he may want to change (provisional names, assumed factors).

## When something goes wrong

- Say it plainly in your reply, with what you did to fix it. Do not hide a mistake in a commit.
- Never delete or overwrite another map's files to make yours work. If you find that you did, restore them from git
  (`git checkout -- PATH` for that path only) and rebuild what depended on them.
