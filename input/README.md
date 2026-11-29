# Input files

All inputs of the pipeline. Small files are stored in Git LFS (`git lfs pull` after cloning). The six rasters
(`rasters/`, about 8 GB) are too large for git and are deposited on Zenodo: *InVEST models SWY, UFRM, SDR output
rasters for Spain* (five InVEST 3.18.0 outputs and the CLC+ Backbone land cover),
[doi:10.5281/zenodo.24482285](https://doi.org/10.5281/zenodo.24482285) (all versions; CC BY 4.0). Download
them into `input/rasters/` with the file names below. The files are restricted until the manuscript is submitted.
`avoided_erosion_CLC2023_sealed0.tif` in the same folder is made by step 00 and is not an input.

## rasters/ (InVEST 3.18.0 outputs, 2023, CLC+ Backbone 2023 land cover; EPSG:3035)

| File | Model output | Used by |
|---|---|---|
| `L_avail_CLC2023.tif` | SWY `L_avail` (mm), water provision | `water_provision` |
| `QF_CLC2023.tif` | SWY `QF` (mm), quickflow | `quickflow` |
| `Runoff_retention_index_CLC2023.tif` | UFRM `Runoff_retention_index` (0-1) | `runoff_retention` |
| `avoided_erosion_CLC2023.tif` | SDR `avoided_erosion` (t ha-1 yr-1) | `avoided_erosion` (step 00) |
| `stream_CLC2023.tif` | SDR `stream` (1 = stream) | `avoided_erosion` (step 00) |
| `CLCplus2023_ES_peninsula_10m.tif` | CLC+ Backbone 2023 land cover, 10 m | `avoided_erosion` (step 00) |

## assets/ (asset register)

| File | Content |
|---|---|
| `asset_register_18Nov26.csv` | the Assets sheet of `Spain_water_risk_asset_database_18Nov26_v3.xlsx` (18 Nov 2026), exported as CSV: 18,747 assets of continental Spain (Power 3,002, Mining 111, Livestock 3,984, Manufacturing zones 11,650) with id, sector, name, NACE/ISIC class, province, latitude / longitude (WGS84), GVA and employment 2023, net capital stock 2022 |

How the register was built (Bank of Spain / FinBio project, register `Sectoral_economic_exposure_Spain_Oct26.xlsx`):

| Sector | Locations | Identifier |
|---|---|---|
| Power production | Global Energy Monitor power plant trackers (unit phases; `location_accuracy` exact or approximate) | `gem_unit_phase_id` |
| Mining, Intensive animal production | facilities reported to the European Pollutant Release and Transfer Register (E-PRTR / EU Industrial Emissions Portal) | `MIN-` / `LIV-` + `prtr_code` |
| Manufacturing | industrial zones (centroids), with their manufacturing area from SIOSE land use | `MFG-` + `zone_id` |

GVA and employment (2023) come from the INE regional accounts and net capital stock (2022) from the Fundación
BBVA-Ivie capital stock series, both by province and sector, and are allocated to the assets of each province and
sector; they are modelled, not reported per asset. The register is released
here under CC BY 4.0; the location sources keep their own terms. The full database workbook
(`Spain_water_risk_asset_database_*.xlsx`, with ENCORE, Aqueduct and WWF Water Risk Filter scores for the same assets)
is not in git; the pipeline reads only the CSV.

## boundaries/

| File | Content |
|---|---|
| `provinces_peninsula_proj.shp` | 47 mainland provinces, EPSG:3035 (`Official_2` province, `Official_N` autonomous community): Opendatasoft *Provinces - Spain* (`georef-spain-provincia`, millesime 2022; simplified geometries), from the IGN boundaries (BDLJE, CNIG download centre), CC BY 4.0, "BDLJE CC-BY 4.0 ign.es"; kept to the peninsula and projected to EPSG:3035 |
| `ne_10m_admin_0_countries.shp` | Natural Earth 1:10m countries, for map context (public domain) |

## boundaries/: HydroBASINS (step 06, sensitivity to the spatial unit)

| File | Content |
|---|---|
| `hybas_eu_lev06_v1c.shp` | HydroBASINS level 6, Europe tile, standard format (2,240 basins; 67 touch peninsular Spain) |
| `hybas_eu_lev07_v1c.shp` | HydroBASINS level 7, Europe tile, standard format (7,820 basins; 257 touch peninsular Spain) |

Source: HydroSHEDS HydroBASINS v1c (Lehner & Grill 2013), EPSG:4326, column `HYBAS_ID` (``consts.BASIN_ID_COL``).
The whole Europe tile is used; only basins with raster data (those touching peninsular Spain, with their Spanish part)
enter the analysis. File names and the id column are set in `consts.py` (`BASIN_FILES`, `BASIN_ID_COL`). Distributed here under the
HydroSHEDS licence terms; cite Lehner & Grill (2013) when using them.
