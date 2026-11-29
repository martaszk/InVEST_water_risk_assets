# InVEST water risk: economic assets in landscapes with low ecosystem service supply, peninsular Spain

Which industrial assets in Spain sit in landscapes that provide little water, little runoff regulation, little
stormwater retention or little erosion control, and how much of the economy do they carry? This repository answers
that for 18,747 assets in peninsular Spain (manufacturing zones, intensive animal production, power plants, mines)
with EUR 184 bn of gross value added (GVA), 2.2 million jobs and EUR 374 bn of net capital stock. It is the code
behind the article *Ecosystem services modelling for water risk* (in preparation) and reproduces all of its numbers
and figures from the input files.

## How the analysis works

```
 InVEST 3.18.0 rasters, 2023            asset register                 HydroBASINS
 (4 services, 10–26 m)                  (18,747 assets, GVA, jobs)     (level 7 and 6)
          │                                     │                           │
          ▼                                     ▼                           │
 1  mean of each service in a hexagon around every asset (5 km)             │
          │                                                                 │
          ▼                                                                 │
 2  rank that mean against the same mean in every 5 km landscape            │
    hexagon of Spain  →  risk class 0–4 (Aqueduct-style: worst 20%,          │
    40–80%, …), 5 = water deficit; high risk = class 3 or 4                  │
          │                                                                 │
          ▼                                                                 ▼
 3  GVA, jobs and capital stock at high risk, by sector and province   4  same with other units:
          │                                                               hexagons 0.5/1/2 km, basins
          ▼                                                                 │
 5  figures of the article  ◄───────────────────────────────────────────────┘
```

| Service | InVEST output | Low supply (risk) means |
|---|---|---|
| Water provision (local recharge) | SWY `L_avail`, mm/yr | little water recharges locally |
| Runoff regulation (chronic) | SWY quickflow, mm/yr | much rain leaves the land as fast runoff (high quickflow) |
| Stormwater runoff retention (acute) | UFRM runoff retention index, 0–1 | the land holds little of a design storm |
| Sediment retention (avoided erosion) | SDR avoided erosion, t/ha/yr | vegetation prevents little soil loss |

Three choices shape the results, and each is tested:

- **Relative, not absolute.** A class says how an asset's landscape ranks among Spain's landscapes of the same size;
  if assets were placed at random, 60% would be at high risk. The shares above 60% show that assets concentrate in
  poorly supplied landscapes.
- **The landscape is a 5 km hexagon.** Sector-specific sizes (IBAT), hexagons of 0.5–2 km and river basins give
  the sensitivity to that choice (step 06; basins answer a different question, the state of the catchment).
- **Classes.** Aqueduct-style thresholds are the main scheme; quartiles, quintiles and a WWF Water Risk Filter style
  are the checks.

**Main result** (uniform 5 km hexagons, Aqueduct-style classes): the share of GVA at high risk is 55% for water
provision, 86% for runoff regulation, 86% for stormwater runoff retention and 72% for sediment retention; 33% of the
GVA is at high risk for all four at once. The article gives the full results and their interpretation.

## Getting started

**You need** Python 3.12, [uv](https://docs.astral.sh/uv/) (or pip), [Git LFS](https://git-lfs.com/), about 15 GB
of free disk (8 GB of input rasters, 3 GB made by step 00, about 1 GB per run). Developed and run on Windows 11 with
32 GB of RAM; Linux and macOS should work (paths are handled by `pathlib`) but are not tested.

**1. Get the code and the small inputs** (asset register, boundaries, basins; stored in Git LFS):

```
git clone https://github.com/martaszk/InVEST_water_risk_assets.git
cd InVEST_water_risk_assets
git lfs pull
```

**2. Get the rasters.** The six input rasters are on Zenodo:
[doi:10.5281/zenodo.24482285](https://doi.org/10.5281/zenodo.24482285) (CC BY 4.0; access opens when the article is
submitted). Put them in `input/rasters/` with the file names listed in [input/README.md](input/README.md).

**3. Install and run:**

```
uv venv --python 3.12
uv pip install -r requirements.txt
.venv/Scripts/python run.py          # Windows
.venv/bin/python run.py              # Linux / macOS
```

A full run takes about 1.5–2.5 hours (step 02, the hexagon statistics, about an hour) and writes a new folder
`results/<YYYY-MM-DD_HH-MM>/`. It ends with the checks of `validate.py`; the exit code is 1 if a hard check fails.
`run_settings.yaml` in the run folder records every setting, the command, the git commit, the package versions and
the result of the checks, so each result folder documents how it was made.

## Where to find the results

| What | Where in `results/<run>/` |
|---|---|
| The article figures (Fig. 1–3, S1, S2.1, S2.2, S3) | `figures_article/Fig*.png`; map panels and legends to link in Illustrator / Affinity in `maps/`, `legends/` |
| Shares of GVA, jobs, capital stock and assets at high risk, by sector and province | `risk_classes/rollups/` (main), `risk_classes/sensitivity/rollups/` (other units) |
| Risk class of every asset, service, unit and class scheme | `risk_classes/asset_scores/`, `risk_classes/sensitivity/asset_scores/` |
| One row per asset with its values and risk classes (Excel and CSV) | `risk_classes/sensitivity/asset_export/asset_es_values_2023.xlsx` |
| Hexagon statistics per asset | `<service>/zonal_4sectors_<key>/` |

Each step lists its output files, and what they hold, in the docstring at the top of its script.

## Running parts of the pipeline

| Step | Script | What it does |
|---|---|---|
| 00 | `step_00_fill_sealed.py` | avoided erosion only: sealed surfaces set to 0, water to nodata |
| 01 | `step_01_distribution.py` | national pixel distribution of each service |
| 02 | `step_02_zonal_stats.py` | statistics of each service in the hexagon around every asset (about an hour) |
| 03 | `step_03_gva_employment.py` | GVA, employment and net capital stock of every asset |
| 04 | `step_04_maps.py` | map of each raw raster |
| 05 | `step_05_risk_classes.py` | landscape hexagons, class edges, risk class of every asset, roll-ups, figures |
| 06 | `step_06_sensitivity.py` | the same with hexagons of 0.5, 1, 2 km and basins of level 7 and 6; asset export |
| 07 | `step_07_article_figures.py` | the figures of the article |

Steps 00–04 run once per service, steps 05–07 once for all services. Settings are in `consts.py`; any of them can
be changed for one run with `--set`.

| Option | Effect |
|---|---|
| `--service KEY` | one service (`water_provision`, `quickflow`, `runoff_retention`, `avoided_erosion`) or `all` |
| `--steps 5-7` | only these steps (e.g. `1,2` or `5-7`); default all |
| `--zonal-from FOLDER` | reuse the step 02 tables of an earlier run (only if made with the same inputs and settings; the run stops otherwise) |
| `--risk-stages bcd` | stages of steps 05 and 06: `a` landscapes (slow), `b` scores, `c` roll-ups and export, `d` figures |
| `--into FOLDER` | write into an existing run folder |
| `--no-validate` | skip the checks |
| `--set NAME=VALUE` | override a value of `consts.py` for this run; `--set DICT.KEY=VALUE` for one entry |
| `--tag NAME` | append `_NAME` to the run folder name |

Examples:

```
python run.py --zonal-from results/<earlier run>                              # skip the hour of step 02
python run.py --steps 7 --into results/<run> --no-validate                     # redraw the article figures
python run.py --steps 5 --into results/<run> --risk-stages bcd --set HIGH_RISK_MIN=4   # high risk = top class only
python validate.py results/<run>                                               # run the checks on a folder
```

## Repository layout

```
run.py                     command line: runs the steps and the checks, writes run_settings.yaml
consts.py                  every setting: services, hexagons, class schemes, units, paths
utils.py                   shared code (services, provinces, map style)
step_00_… – step_07_…      one file per step (docstring at the top of each explains it)
validate.py                checks of every run
input/                     inputs and their sources (input/README.md); rasters on Zenodo
CHANGELOG.md               differences from the original analysis
CITATION.cff               how to cite the code
```

## Licence and citation

Code: MIT ([LICENSE](LICENSE)). Results and documentation: CC BY 4.0. The input files keep the licences of their
sources ([input/README.md](input/README.md)). To cite the code, see [CITATION.cff](CITATION.cff); please also cite the
article once it is published.
