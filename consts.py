"""Settings, fixed codes and file paths of the InVEST water risk pipeline.

Three parts, in this order:

1. Run settings: analysis options. These are the values to change for a sensitivity run.
2. Fixed codes and tables: the four services (``SERVICES``), the four sectors, labels and colours.
3. Paths: input files and the folder of the results.

Every name in this file can be overridden for one run with ``python run.py --set NAME=VALUE``. The code reads the
values when a step runs, and no value in this file is computed from another one in a way that an override could
leave stale, except the paths, which are built from ``INPUT_DIR`` and ``RESULTS_DIR``.
"""
from pathlib import Path

# =====================================================================================================================
# 1. Run settings
# =====================================================================================================================

# ---- General -----------------------------------------------------------------------------------------------------
SNAPSHOT_YEAR = 2023                # year of the land cover and climate used in the InVEST runs
EPOCH_LABEL = '2023 (CLC+ Backbone)'
WORK_CRS = 'EPSG:3035'              # CRS of all rasters and of the zonal statistics
PLOT_CRS = 'EPSG:3857'              # CRS of the maps
DPI = 300                           # resolution of the maps (the risk-class figures use 600)
NODATA_OUT = -9999.0                # nodata of the rasters written by step 00

# ---- Hexagon schemes (step 02) -----------------------------------------------------------------------------------
HEX_SCHEMES = ['uniform', 'ibat']
UNIFORM_APOTHEM_M = 5000            # 'uniform': one 5 km apothem hexagon around every asset
IBAT_APOTHEM_M = {'Mining': 5000, 'Power production': 2000,       # 'ibat': apothem depends on the sector
                  'Manufacturing': 1000, 'Intensive animal production': 1000}
DEFAULT_IBAT_APOTHEM_M = 1000
ALL_TOUCHED = False                 # zonal statistics count the pixels whose centre is in the hexagon (True: every
                                    # pixel the hexagon touches); False matches the landscape hexagons of step 05
CHUNK_SIZE = 500                    # hexagons per zonal statistics call (progress is printed per chunk)
TOP_N = 100                         # length of the table of the assets with the worst hexagon means

# ---- Checks (validate.py) ----------------------------------------------------------------------------------------
# Value range of each raw raster (None = no limit on that side); a pixel outside fails the run.
CHECK_VALUE_RANGE = {'water_provision': (None, None), 'quickflow': (0, None), 'runoff_retention': (0, 1),
                     'avoided_erosion': (0, None)}
CHECK_MAX_NO_DATA_SHARE = 0.02              # flag when more assets than this share have no valid pixel in the hexagon
CHECK_MIN_REGISTER_SHARE = 0.99             # flag when the assets with valid pixels hold less than this share of the
                                            # register's GVA, employment or capital stock
CHECK_MAX_OUTSIDE_PROVINCE_SHARE = 0.005    # largest share of GVA missing from the province roll-up because the asset
                                            # point lies outside every province polygon (coast)
CHECK_RTOL = 1e-9                           # relative tolerance where a value is recomputed exactly

# =====================================================================================================================
# 2. Fixed codes and tables
# =====================================================================================================================

# ---- Sectors -----------------------------------------------------------------------------------------------------
ANIMAL = 'Intensive animal production'
SECTORS_GVA = ['Mining', 'Power production', 'Manufacturing', ANIMAL]
SECTOR_SHORT = {'Manufacturing': 'Manufacturing', ANIMAL: 'Animal production',
                'Mining': 'Mining', 'Power production': 'Power'}
SCHEME_LABEL = {'uniform': 'Uniform 5 km', 'ibat': 'IBAT buffers'}

# Asset register (``ASSET_REGISTER``): one row per asset with location, GVA, employment and net capital stock.
# Sector names of the register -> sector names used in the pipeline
REGISTER_SECTORS = {'Mining': 'Mining', 'Power': 'Power production', 'Manufacturing': 'Manufacturing',
                    'Livestock': ANIMAL}
# Columns of the register -> columns of the asset tables (EUR, persons, EUR)
REGISTER_COLUMNS = {'gva_eur': 'asset_gva', 'employment': 'asset_emp', 'net_capital_stock_eur': 'asset_cap'}

# ---- Provinces and map extent ------------------------------------------------------------------------------------
PROVINCE_COL = 'Official_2'         # province
CCAA_COL = 'Official_N'             # autonomous community (kept as a label)
NEIGHBOURS = ['Portugal', 'France', 'Andorra', 'Morocco', 'Algeria', 'Gibraltar']
VIEW_BBOX_WGS84 = {'west': -11.0, 'east': 5.5, 'south': 34.5, 'north': 44.5}

# ---- Services ----------------------------------------------------------------------------------------------------
# One entry per ecosystem service. Everything that differs between the four analyses is here; the steps are the
# same for all of them.
#
#   key            stem of the file names and name of the sub-folders (e.g. zonal_4sectors_<key>)
#   title          name used in the figures of the risk classes
#   raster         file of INPUT_DIR / RASTER_DIR; ``raster_in_step_00`` (avoided erosion) is made by step 00
#   unit, fmt      unit and number format of the raw variable; fmt None = utils.fmt_erosion
#   prefix, suffix names of the zonal columns: <prefix>_mean<suffix>, _median, _min, _max
#   frac           extra column of step 02: share of pixels with a deficit (< 0) or with value 0
#   top            file of the most exposed assets of step 02: (name, ascending)
#   map            colour scale and texts of the hexagon map of step 02
SERVICES = {
    'water_provision': {
        'key': 'swy_lavail2023',
        'title': 'Water provision (local recharge)',
        'raster': 'L_avail_CLC2023.tif',
        'unit': 'mm', 'fmt': '{:.1f} mm',
        'prefix': 'lavail', 'suffix': '_mm', 'frac': 'deficit_frac',
        'mean_print': '{:>10.1f}', 'mean_header': 'mean mm',
        'top': ('lowest_recharge', True), 'map_suffix': 'lavail_map',
        'map': {'cmap': 'RdYlBu', 'scale': 'symmetric', 'extend': 'both',
                'title': 'Water provisioning (local recharge)',
                'cbar': 'Mean L_avail in hexagon (mm yr$^{-1}$)',
                'note': 'Red = water deficit (L_avail < 0)\nBlue = local recharge surplus'},
    },
    'quickflow': {
        'key': 'swy_qf2023',
        'title': 'Runoff regulation (chronic)',
        'raster': 'QF_CLC2023.tif',
        'unit': 'mm', 'fmt': '{:.1f} mm',
        'prefix': 'qf', 'suffix': '_mm', 'frac': 'zero_frac',
        'mean_print': '{:>10.1f}', 'mean_header': 'mean mm',
        'top': ('highest_quickflow', False), 'map_suffix': 'qf_map',
        'map': {'cmap': 'YlOrRd', 'scale': 'zero_p98', 'extend': 'max',
                'title': 'Quickflow',
                'cbar': 'Mean quickflow in hexagon (mm yr$^{-1}$)',
                'note': 'Red = high quickflow\n(low flood regulation)'},
    },
    'runoff_retention': {
        'key': 'ufrm_rr2023',
        'title': 'Stormwater runoff retention (acute)',
        'raster': 'Runoff_retention_index_CLC2023.tif',
        'unit': 'index, 0–1', 'fmt': '{:.3f}',
        'prefix': 'rr', 'suffix': '', 'frac': 'zero_frac',
        'mean_print': '{:>10.3f}', 'mean_header': 'mean RR',
        'top': ('lowest_retention', True), 'map_suffix': 'rr_map',
        'map': {'cmap': 'RdYlBu', 'scale': 'p2_p98', 'extend': 'both',
                'title': 'Runoff retention',
                'cbar': 'Mean runoff retention in hexagon ({unit})',
                'note': 'Red = low retention\n(low flood risk reduction)'},
    },
    'avoided_erosion': {
        'key': 'sdr_ae2023',
        'title': 'Sediment retention (avoided erosion)',
        'raster': 'avoided_erosion_CLC2023_sealed0.tif',       # written by step 00 from avoided_erosion_CLC2023.tif
        'unit': 't ha⁻¹ yr⁻¹', 'fmt': None,
        'prefix': 'ae', 'suffix': '', 'frac': 'zero_frac',
        'mean_print': '{:>10.2f}', 'mean_header': 'mean AE',
        'top': ('lowest_avoided_erosion', True), 'map_suffix': 'ae_map',
        'map': {'cmap': 'RdYlBu', 'scale': 'p2_p98', 'extend': 'both',
                'title': 'Avoided erosion',
                'cbar': 'Mean avoided erosion in hexagon ({unit})',
                'note': 'Red = low avoided erosion\n(low erosion control)'},
    },
}

# Step 04: the map of each service. ``raw``: map of the raw raster (norm: 'symmetric' = diverging at 0 with
# +-limit at the 2nd / 98th percentile, 'zero_p98' = 0 to the 98th percentile, 'zero_one' = 0 to 1, 'sqrt_p98' =
# square-root scale up to the national p98). Tokens {lim}, {hi}, {p98} in notes are replaced by the numbers of the
# scale.
MAPS = {
    'water_provision': {
        'stem': 'spain_swy_lavail2023', 'raw_suffix': 'raw_mm',
        'raw': {'title': 'Local recharge available (L_avail)', 'cmap': 'RdYlBu', 'norm': 'symmetric',
                'cbar': 'L_avail (mm yr$^{-1}$)', 'extend': 'both',
                'note': 'Red = water deficit (L_avail < 0)\nBlue = recharge surplus\n\n'
                        'Symmetric scale ±{lim} mm\n(2–98th percentile)'},
    },
    'quickflow': {
        'stem': 'spain_swy_qf2023', 'raw_suffix': 'raw_mm',
        'raw': {'title': 'Quickflow', 'cmap': 'YlOrRd', 'norm': 'zero_p98', 'cbar': 'Quickflow (mm yr$^{-1}$)',
                'extend': 'max',
                'note': 'Red = high quickflow\n(low flood regulation)\n\nScale 0–{hi} mm\n(98th percentile)'},
    },
    'runoff_retention': {
        'stem': 'spain_ufrm_rr2023', 'raw_suffix': 'raw_index',
        'raw': {'title': 'Runoff retention', 'cmap': 'RdYlBu', 'norm': 'zero_one',
                'cbar': 'Runoff retention (index, 0–1)', 'extend': 'neither',
                'note': 'Red = low retention\n(low flood risk reduction)\n\n'
                        'UFRM, single design storm:\nreflects land cover x soil only'},
    },
    'avoided_erosion': {
        'stem': 'spain_sdr_ae2023', 'raw_suffix': 'raw',
        'raw': {'title': 'Avoided erosion', 'cmap': 'RdYlBu', 'norm': 'sqrt_p98', 'cbar': 'Avoided erosion ({unit})',
                'extend': 'max',
                'note': 'Red = low avoided erosion\n(low erosion control)\n\n'
                        'Square-root scale, 0 – {p98} (national p98)\n\n'
                        'SDR: RKLS - USLE, so it rises\nwith slope and rain erosivity'},
    },
}

# Step 05 (risk classes): the raster each service is read from for the landscape hexagons, the hexagon-mean column of
# the asset table of step 03, whether high values are good, and the special class (deficit) of water provision.
# ``pixel_step`` 2 reads every second pixel, which is plenty for landscape means of 1 km and more.
# The avoided erosion landscapes are read from the same sealed-surface raster of step 00 as the asset values (the
# original analysis used the raw SDR raster for the landscapes; changed 2026-11-19 so that assets and landscapes are
# compared on the same surface).
RISK_SERVICES = {
    'water_provision': {'raster': 'L_avail_CLC2023.tif', 'col': 'lavail_mean_mm', 'unit': 'mm',
                        'higher_is_better': True, 'special': 'deficit', 'special_col': 'deficit_frac',
                        'pixel_step': 1, 'enabled': True},
    'quickflow': {'raster': 'QF_CLC2023.tif', 'col': 'qf_mean_mm', 'unit': 'mm', 'higher_is_better': False,
                  'special': None, 'pixel_step': 1, 'enabled': True},
    'runoff_retention': {'raster': 'Runoff_retention_index_CLC2023.tif', 'col': 'rr_mean', 'unit': 'index',
                         'higher_is_better': True, 'special': None, 'pixel_step': 2, 'enabled': True},
    'avoided_erosion': {'raster': 'avoided_erosion_CLC2023_sealed0.tif', 'col': 'ae_mean', 'unit': 't/ha/yr',
                        'higher_is_better': True, 'special': None, 'pixel_step': 2, 'enabled': True},
}
GRID_APOTHEMS_M = [1000, 2000, 5000]        # landscape hexagon grids
MIN_COVER = 0.5                             # a landscape hexagon counts only if >= 50% of its area has valid pixels
# Class schemes: percentiles of badness (ascending = best -> worst) and the score of the best class; the classes get
# consecutive scores from there.
# ``pcts`` is one list for all services, or a dict service -> list (scheme D). Every list of a scheme has the same
# length. D follows the WWF Water Risk Filter: 20/40/60/80 for roughly symmetric indicators, 50/75/90/95 for
# heavy-tailed ones (skewness of the 1 km landscape means: quickflow +3.3, water provision -2.3, avoided erosion -1.9,
# runoff retention +0.3; |skewness| decides).
CLASS_SCHEMES = {
    'A': {'pcts': [25, 50, 75], 'first_score': 1, 'label': 'A: quartiles (5 classes with special)'},
    'B': {'pcts': [20, 40, 60, 80], 'first_score': 0, 'label': 'B: quintiles (6 classes with special)'},
    'C': {'pcts': [10, 20, 40, 80], 'first_score': 0, 'label': 'C: Aqueduct-style widths (6 classes with special)'},
    'D': {'pcts': {'water_provision': [50, 75, 90, 95], 'quickflow': [50, 75, 90, 95],
                   'runoff_retention': [20, 40, 60, 80], 'avoided_erosion': [50, 75, 90, 95]},
          'first_score': 0, 'label': 'D: WRF-style (50/75/90/95 heavy-tailed, 20/40/60/80 symmetric)'},
}
MAIN_CLASS_SCHEMES = ['A', 'B', 'C', 'D']   # class schemes of the main analysis (step 05)
SPECIAL_SCORE = 5                           # score of the special class
SPECIAL_MIN_FRAC = 0.5                      # deficit class: >= this share of the hexagon's valid pixels is < 0
HIGH_RISK_MIN = 3                           # 'high risk' = score >= 3: the two worst classes of every scheme (Aqueduct:
                                            # high + extremely high = worst 60% of the landscapes in scheme C)
MIN_PROV_ASSETS = 10                        # provinces with fewer assets are grey on the maps
# class names of WRI Aqueduct (baseline water stress: <10% low, 10-20% low-medium, 20-40% medium-high, 40-80% high,
# >80% extremely high), here for the percentile of the landscapes from best to worst
RISK_NAMES = {0: 'Low', 1: 'Low–medium', 2: 'Medium–high', 3: 'High', 4: 'Extremely high', 5: 'Water deficit'}
MAIN_SCHEME = 'C'                           # class scheme of the figures (Aqueduct-style); A, B and D are the sensitivity check

# Step 06 (sensitivity of the risk classes to the spatial unit). Each unit replaces both the asset hexagon and the
# landscapes it is ranked against: 'hex' = asset-centred hexagons of ``apothem_m`` ranked against the landscape grid of
# the same apothem (as in step 05); 'basin' = the asset takes the mean of the basin it lies in, ranked against all
# basins of the layer (one basin = one observation, Spanish part of each basin, no cover rule). Edges are computed
# over peninsular Spain only, so the classes are relative to Spain. File paths of the basin layers are in part 3.
RUN_SENSITIVITY = True
SENSITIVITY_UNITS = {
    'hex_0.5km': {'kind': 'hex', 'apothem_m': 500, 'label': 'Hexagons 0.5 km'},
    'hex_1km': {'kind': 'hex', 'apothem_m': 1000, 'label': 'Hexagons 1 km'},
    'hex_2km': {'kind': 'hex', 'apothem_m': 2000, 'label': 'Hexagons 2 km'},
    'basin_lev7': {'kind': 'basin', 'layer': 'lev07', 'label': 'HydroBASINS level 7'},
    'basin_lev6': {'kind': 'basin', 'layer': 'lev06', 'label': 'HydroBASINS level 6'},
}
SENSITIVITY_CLASS_SCHEMES = ['A', 'B', 'C', 'D']
SENSITIVITY_MAP_SCHEMES = ['A', 'D']        # class schemes of the maps of step 06
# Units whose mean shows no hazard are left out of the percentiles and get the lowest class (as in Aqueduct):
# service -> value of no hazard. Only quickflow has one (no quickflow); for the other services 0 is the worst supply.
NO_HAZARD_VALUE = {'quickflow': 0.0}

# Step 07 (figures of the article): legend-free map panels and separate legends for linking in Illustrator /
# Affinity, charts, and one assembled PNG per figure, in <run>/figures_article/.
RUN_ARTICLE_FIGURES = True
ARTICLE_JOURNAL = 'nature'                  # column widths and font sizes: nature | science | pnas
ARTICLE_HEX_SCHEME = 'uniform'              # asset hexagons of the main-text figures
ARTICLE_MAP_DPI = 450                       # map panels and assembled figures
# Fig. 1 (assets): colours, point sizes and layout are set in step_07_article_figures.py (FIG1_*)

# Step 00 (avoided erosion only): land-cover corrections. Avoided erosion = RKLS x (1 - C x P).
SEALED_CLASSES = [1]                # sealed surfaces: avoided erosion set to 0 (C x P = 1)
NOT_LAND_CLASSES = [10, 11, 253, 254, 255]   # water, snow/ice, sea buffer, outside area: set to nodata

# =====================================================================================================================
# 3. Paths
# =====================================================================================================================

ROOT = Path(__file__).resolve().parent
INPUT_DIR = ROOT / 'input'
RESULTS_DIR = ROOT / 'results'

RASTER_DIR = INPUT_DIR / 'rasters'
ASSET_DIR = INPUT_DIR / 'assets'
# Assets sheet of Spain_water_risk_asset_database_18Nov26_v3.xlsx (register Sectoral_economic_exposure_Spain_Oct26),
# exported as CSV: continental Spain, 18,747 assets, GVA and employment 2023, net capital stock 2022
ASSET_REGISTER = ASSET_DIR / 'asset_register_18Nov26.csv'
PROVINCE_SHP = INPUT_DIR / 'boundaries' / 'provinces_peninsula_proj.shp'
NE_COUNTRIES_SHP = INPUT_DIR / 'boundaries' / 'ne_10m_admin_0_countries.shp'    # None = no neighbours on the maps

# Step 00 (avoided erosion): the raw SDR output, the stream raster and the land cover of the SDR run
AE_SDR = RASTER_DIR / 'avoided_erosion_CLC2023.tif'
STREAM_SDR = RASTER_DIR / 'stream_CLC2023.tif'          # None = do not report stream pixels separately
LULC_2023 = RASTER_DIR / 'CLCplus2023_ES_peninsula_10m.tif'

# Step 06: HydroBASINS layers (Europe tiles, standard format; polygons, any CRS; ``BASIN_ID_COL`` identifies a basin).
# A missing file skips its unit.
BASIN_FILES = {'lev07': INPUT_DIR / 'boundaries' / 'hybas_eu_lev07_v1c.shp',
               'lev06': INPUT_DIR / 'boundaries' / 'hybas_eu_lev06_v1c.shp'}
BASIN_ID_COL = 'HYBAS_ID'
