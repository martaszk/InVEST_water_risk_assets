"""Step 06: sensitivity of the risk classes to the spatial unit.

Step 05 describes an asset by the mean of a 5 km hexagon (or the IBAT size of its sector) and ranks it against
landscape hexagons of the same size. Step 06 repeats the risk classes with other units (``consts.SENSITIVITY_UNITS``),
each replacing both the asset's area and the landscapes it is ranked against:

    hex_0.5km, hex_1km, hex_2km   asset-centred hexagons of that apothem (step 02), ranked against the landscape grid
                                  of the same apothem (>= ``MIN_COVER`` of the area with data, centre in a province)
    basin_lev7, basin_lev6        the mean of the HydroBASINS basin the asset lies in, ranked against all basins of
                                  the layer with data (Spanish part of each basin, no cover rule)

Class edges are percentiles of badness over the units of peninsular Spain, one unit = one observation, so the classes
are relative to Spain (global edges would need the services for the whole world). Class schemes
``consts.SENSITIVITY_CLASS_SCHEMES`` (A, B, C and the WRF-style D). Units whose mean shows no hazard
(``consts.NO_HAZARD_VALUE``: quickflow = 0) are left out of the percentiles and get the lowest class; the deficit
class of water provision (score 5) works as in step 05. Expected high-risk share = share of the units at high risk.

Stages (``--risk-stages`` as for step 05):
    06a landscapes of every unit and class edges (one pass over each raster)
    06b score per asset x service x unit x class scheme
    06c roll-ups by score, sector and province; export of the asset values for data users
    06d figures and maps

Outputs (``risk_classes/sensitivity/`` of the run folder):
    landscape_hexagons/<service>_<unit>.csv (with the scores of the units), class_edges.csv
    asset_scores/asset_scores_2023.csv, landscape_high_share.csv
    rollups/sector_by_score_2023.csv, sector_summary_2023.csv, province_summary_2023.csv
    asset_export/asset_es_values_2023_<unit>.csv and asset_es_values_2023.xlsx: one row per asset, the value and risk
            class of every service around the asset (5 km and IBAT hexagons of step 05) and in its basin (level 7, 6)
    figures/fig_gva_by_score_<unit>_<scheme>, fig_map_<unit>_<scheme>, fig_province_high_risk_pct_<unit>_<scheme>,
            fig_units_high_risk
"""
import math
import textwrap

import geopandas as gpd
import matplotlib
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from pyproj import Transformer

import consts
import step_05_risk_classes as risk
import utils

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

SUB = 'sensitivity'
# Export for data users (06c), in the layout of the earlier export asset_es_values_2023 (one sheet per unit):
# service -> (column prefix, unit and direction of the value); sheet -> (step 05 'main' or step 06 'sens', unit name)
EXPORT_SERVICES = {
    'water_provision': ('water_provision', 'mm/yr; InVEST SWY L_avail, local recharge; low = worse'),
    'quickflow': ('runoff_regulation', 'mm/yr; InVEST SWY quickflow; HIGH = worse (low regulation)'),
    'runoff_retention': ('flood_regulation', 'index 0–1; InVEST UFRM runoff retention, 300 mm design storm; '
                                             'low = worse'),
    'avoided_erosion': ('sediment_retention', 't/ha/yr; InVEST SDR avoided erosion (sealed pixels 0); low = worse'),
}
EXPORT_UNITS = {'uniform5km': ('main', 'uniform'), 'ibat': ('main', 'ibat'),
                'basin_lev7': ('sens', 'basin_lev7'), 'basin_lev6': ('sens', 'basin_lev6')}
EXPORT_ROUND = 6                    # decimals of the service values


# =====================================================================================================================
# Units
# =====================================================================================================================

def active_units():
    """The units of ``consts.SENSITIVITY_UNITS`` that can run (basin units need their file)."""
    out = {}
    for name, unit in consts.SENSITIVITY_UNITS.items():
        if unit['kind'] == 'basin':
            path = consts.BASIN_FILES.get(unit['layer'])
            if path is None or not path.exists():
                print(f'  !! {name}: basin file {path} not found; unit skipped')
                continue
        out[name] = unit
    return out


def load_basins(unit):
    """Polygons of a basin layer in ``consts.WORK_CRS``, one row per basin (column 'basin_id')."""
    path = consts.BASIN_FILES[unit['layer']]
    basins = gpd.read_file(path)
    if consts.BASIN_ID_COL not in basins.columns:
        raise SystemExit(f'ERROR: column {consts.BASIN_ID_COL!r} not in {path.name}. Columns: {list(basins.columns)}')
    basins = basins.set_crs('EPSG:4326') if basins.crs is None else basins
    basins = basins.to_crs(consts.WORK_CRS)
    basins = basins[basins.geometry.notna() & ~basins.geometry.is_empty]
    basins = basins[[consts.BASIN_ID_COL, 'geometry']].rename(columns={consts.BASIN_ID_COL: 'basin_id'})
    return basins.reset_index(drop=True)


def no_hazard(values, key):
    """Units (or assets) whose mean shows no hazard (``consts.NO_HAZARD_VALUE``)."""
    values = np.asarray(values, dtype=float)
    if key not in consts.NO_HAZARD_VALUE:
        return np.zeros(len(values), dtype=bool)
    return np.isclose(values, consts.NO_HAZARD_VALUE[key], rtol=0, atol=1e-12)


def landscape_file(folders, key, unit):
    """Landscape table of a service and unit."""
    return folders.land / f'{key}_{unit}.csv'


# =====================================================================================================================
# 06a Landscapes and class edges
# =====================================================================================================================

def stage_landscapes(services, folders, units):
    """06a: means of every unit (one pass per raster) and class edges."""
    print('=' * 70)
    print('Step 06a landscapes of the sensitivity units and class edges')
    print('=' * 70)
    folders.land.mkdir(parents=True, exist_ok=True)
    province_union = utils.load_provinces().dissolve()[['geometry']]
    apothems = {name: unit['apothem_m'] for name, unit in units.items() if unit['kind'] == 'hex'}
    basins = {name: load_basins(unit) for name, unit in units.items() if unit['kind'] == 'basin'}
    for name, layer in basins.items():
        print(f'  {name}: {len(layer):,} basins in {consts.BASIN_FILES[units[name]["layer"]].name}')
    all_edges = []
    for key, svc in services.items():
        print(f"\n[{key}] {svc['raster']}")
        if not svc['raster'].exists():
            print('  !! raster not found; skipping')
            continue
        means = risk.landscape_means(svc, apothems=sorted(set(apothems.values())), zones=basins)
        for name in units:
            if name in apothems:
                table = risk.peninsular_only(means[apothems[name]], province_union)
            else:
                table = means[name]
                table.insert(0, 'basin_id', basins[name]['basin_id'].values[table['zone'].values])
                table = table.drop(columns='zone')
            table['special'] = risk.is_special(table['deficit_frac'].values, svc)
            table['no_hazard'] = no_hazard(table['mean'].values, key)
            table.to_csv(landscape_file(folders, key, name), index=False)
            rows = risk.edges_for(table['mean'].values, table['special'].values, svc, key, name,
                                  schemes=consts.SENSITIVITY_CLASS_SCHEMES, excluded=table['no_hazard'].values)
            for row in rows:
                row['unit'] = row.pop('grid_km')
                row['n_no_hazard'] = int(table['no_hazard'].sum())
            all_edges += rows
            edges_a = [r['edge_value'] for r in rows if r['scheme'] == consts.MAIN_SCHEME]
            print(f"  {name}: {len(table):,} units; mean {table['mean'].mean():.3f}; scheme {consts.MAIN_SCHEME} "
                  'edges ' + ' / '.join(f'{v:.3f}' for v in edges_a) + f" {svc['unit']}"
                  + (f"; no hazard {int(table['no_hazard'].sum()):,}" if table['no_hazard'].any() else ''))
    if not all_edges:
        raise SystemExit('No service processed.')
    pd.DataFrame(all_edges).to_csv(folders.land / 'class_edges.csv', index=False)
    print(f"\nWrote {folders.land / 'class_edges.csv'}")


# =====================================================================================================================
# 06b Scores
# =====================================================================================================================

def unit_edges(edges, key, unit, scheme_key):
    """Edges (badness) of one service, unit and class scheme, best to worst."""
    e = edges[(edges['service'] == key) & (edges['unit'] == unit) & (edges['scheme'] == scheme_key)]
    if e.empty:
        raise SystemExit(f'ERROR: no edges for {key} / {unit} / {scheme_key}; run 06a first.')
    return e.sort_values('k')['edge_badness'].values


def score_table(table, values, special, nohaz, edges, key, unit, svc):
    """Add score_<scheme> columns to a table (landscapes or assets) from its values."""
    bad = risk.badness(np.asarray(values, dtype=float), svc)
    for scheme_key in consts.SENSITIVITY_CLASS_SCHEMES:
        table[f'score_{scheme_key}'] = risk.score(bad, special, unit_edges(edges, key, unit, scheme_key),
                                                  consts.CLASS_SCHEMES[scheme_key]['first_score'], nohaz)
    return table


def unit_assets(svc, key, unit_name, unit, landscapes, basins):
    """Assets of one service and unit with GVA and a value.

    Hexagon units: the asset table of step 03 for that scheme. Basin units: the uniform asset table of step 03 for
    GVA and location; the value is the mean of the basin that contains the asset.

    Returns:
        DataFrame (asset_id, sector, point_x, point_y, asset_gva, asset_emp, asset_cap, value, special, unit_id), or None.
    """
    year = consts.SNAPSHOT_YEAR
    scheme = unit_name if unit['kind'] == 'hex' else 'uniform'
    path = svc['gva_dir'] / f'asset_gva_employment_{year}_{scheme}.csv'
    if not path.exists():
        print(f'\n[{key}/{unit_name}] {path} not found; skipping (run steps 02-03 with RUN_SENSITIVITY)')
        return None
    assets = pd.read_csv(path)
    assets = assets[assets['asset_gva'].notna()].copy().reset_index(drop=True)
    if unit['kind'] == 'hex':
        assets = assets[assets[svc['col']].notna()].reset_index(drop=True)
        assets['value'] = assets[svc['col']].astype(float)
        assets['special'] = (risk.is_special(assets[svc['special_col']].values, svc) if svc.get('special')
                             else False)
        assets['unit_id'] = ''
        return assets
    points = gpd.GeoDataFrame(assets, geometry=gpd.points_from_xy(assets['point_x'], assets['point_y']),
                              crs=consts.WORK_CRS)
    joined = gpd.sjoin(points, basins, how='left', predicate='within')
    joined = joined[~joined.index.duplicated(keep='first')]
    values = landscapes.set_index('basin_id')
    assets['unit_id'] = joined['basin_id'].values
    assets['value'] = assets['unit_id'].map(values['mean'])
    assets['special'] = assets['unit_id'].map(values['special']).eq(True)
    n_out = int(assets['value'].isna().sum())
    if n_out:
        print(f'  [{key}/{unit_name}] {n_out:,} assets outside every basin with data; not scored')
    return assets[assets['value'].notna()].reset_index(drop=True)


def stage_scores(services, folders, units):
    """06b: score of the units and of the assets, per service, unit and class scheme."""
    print('=' * 70)
    print('Step 06b asset risk scores of the sensitivity units')
    print('=' * 70)
    folders.score.mkdir(parents=True, exist_ok=True)
    path = folders.land / 'class_edges.csv'
    if not path.exists():
        raise SystemExit(f'ERROR: {path} not found; run 06a first.')
    edges = pd.read_csv(path)
    provinces = utils.load_provinces()
    basins = {name: load_basins(unit) for name, unit in units.items() if unit['kind'] == 'basin'}
    frames, share_rows = [], []
    for key, svc in services.items():
        for unit_name, unit in units.items():
            if edges[(edges['service'] == key) & (edges['unit'] == unit_name)].empty:
                continue
            land_path = landscape_file(folders, key, unit_name)
            landscapes = pd.read_csv(land_path)
            special = landscapes['special'].astype(str).str.lower().eq('true').values
            nohaz = landscapes['no_hazard'].astype(str).str.lower().eq('true').values
            landscapes = score_table(landscapes, landscapes['mean'], special, nohaz, edges, key, unit_name, svc)
            landscapes.to_csv(land_path, index=False)
            expected = {}
            for scheme_key in consts.SENSITIVITY_CLASS_SCHEMES:
                expected[scheme_key] = float((landscapes[f'score_{scheme_key}'] >= consts.HIGH_RISK_MIN).mean())
                share_rows.append({'service': key, 'unit': unit_name, 'scheme': scheme_key,
                                   'pct_landscapes_high': 100 * expected[scheme_key],
                                   'pct_landscapes_deficit': 100 * special.mean(),
                                   'pct_landscapes_no_hazard': 100 * nohaz.mean(), 'n_landscapes': len(landscapes)})

            assets = unit_assets(svc, key, unit_name, unit, landscapes, basins.get(unit_name))
            if assets is None or assets.empty:
                continue
            assets = score_table(assets, assets['value'], assets['special'].values,
                                 no_hazard(assets['value'].values, key), edges, key, unit_name, svc)
            for scheme_key in consts.SENSITIVITY_CLASS_SCHEMES:
                assets[f'expected_high_{scheme_key}'] = expected[scheme_key]
            assets.insert(0, 'unit', unit_name)
            assets.insert(0, 'service', key)
            frames.append(assets)
            main = consts.MAIN_SCHEME
            high = assets[f'score_{main}'] >= consts.HIGH_RISK_MIN
            print(f"[{key}/{unit_name}] {len(assets):,} assets; high risk (scheme {main}): {100 * high.mean():.1f}% "
                  f"of assets (units: {100 * expected[main]:.1f}%), "
                  f"{100 * assets.loc[high, 'asset_gva'].sum() / assets['asset_gva'].sum():.1f}% of GVA")

    if not frames:
        raise SystemExit('Nothing scored.')
    table = pd.concat(frames, ignore_index=True)
    points = gpd.GeoDataFrame(table, geometry=gpd.points_from_xy(table['point_x'], table['point_y']),
                              crs=consts.WORK_CRS)
    joined = gpd.sjoin(points, provinces[['province', 'ccaa', 'geometry']], how='left', predicate='within').drop(
        columns=['index_right', 'geometry'], errors='ignore')
    schemes = consts.SENSITIVITY_CLASS_SCHEMES
    columns = (['service', 'unit', 'asset_id', 'sector', 'province', 'ccaa', 'unit_id', 'value', 'special']
               + [f'score_{k}' for k in schemes] + [f'expected_high_{k}' for k in schemes]
               + ['asset_gva', 'asset_emp', 'asset_cap', 'point_x', 'point_y'])
    out = pd.DataFrame(joined)[columns]
    out.to_csv(folders.score / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv', index=False)
    pd.DataFrame(share_rows).to_csv(folders.score / 'landscape_high_share.csv', index=False)
    print(f"\nWrote asset_scores_{consts.SNAPSHOT_YEAR}.csv ({len(out):,} rows) and landscape_high_share.csv")


# =====================================================================================================================
# 06c Roll-ups
# =====================================================================================================================

def stage_rollups(folders):
    """06c: GVA, employment and assets by score; sector and province summaries."""
    print('=' * 70)
    print('Step 06c roll-ups of the sensitivity units')
    print('=' * 70)
    path = folders.score / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv'
    if not path.exists():
        raise SystemExit(f'ERROR: {path} not found; run 06b first.')
    table = pd.read_csv(path)
    table['special'] = table['special'].astype(str).str.lower().eq('true')
    by_score, sectors, provinces = risk.rollup_tables(table.rename(columns={'unit': 'scheme'}),
                                                      consts.SENSITIVITY_CLASS_SCHEMES, unit_col='unit')
    folders.roll.mkdir(parents=True, exist_ok=True)
    year = consts.SNAPSHOT_YEAR
    by_score.to_csv(folders.roll / f'sector_by_score_{year}.csv', index=False)
    sectors.to_csv(folders.roll / f'sector_summary_{year}.csv', index=False)
    provinces.to_csv(folders.roll / f'province_summary_{year}.csv', index=False)
    print(f'\n% of sector GVA at high risk (score >= {consts.HIGH_RISK_MIN}), all four sectors')
    t = sectors[sectors['sector'] == 'ALL'].pivot_table(index=['service', 'unit'], columns='class_scheme',
                                                        values='high_gva_pct', sort=False)
    print(t.round(1).to_string())
    print(f'\nWrote sector_by_score_{year}.csv, sector_summary_{year}.csv, province_summary_{year}.csv')
    export_assets(folders)


def export_sheet(scores, unit, kind):
    """One sheet of the export: one row per asset, the value and risk class of every service in this unit."""
    d = scores[scores['unit'] == unit]
    base = d.drop_duplicates('asset_id').set_index('asset_id')
    out = pd.DataFrame(index=base.index)
    out['sector'], out['province'] = base['sector'], base['province']
    out['point_x'], out['point_y'] = base['point_x'], base['point_y']
    lon, lat = Transformer.from_crs(consts.WORK_CRS, 'EPSG:4326', always_xy=True).transform(
        out['point_x'].values, out['point_y'].values)
    out['lon'], out['lat'] = lon, lat
    out['gva_eur'], out['employment'], out['net_capital_stock_eur'] = (base['asset_gva'], base['asset_emp'],
                                                                       base['asset_cap'])
    if kind == 'main':
        out['apothem_m'] = (base['apothem_km'] * 1000).round().astype('Int64')
    else:
        out['basin_id'] = base['unit_id'].astype('Int64')
    for service, (name, _) in EXPORT_SERVICES.items():
        g = d[d['service'] == service].set_index('asset_id')
        out[f'{name}_value'] = g['value'].round(EXPORT_ROUND)
        out[f'{name}_risk_class'] = g[f'score_{consts.MAIN_SCHEME}'].astype('Int64')
    return out.reset_index().sort_values(['sector', 'asset_id']).reset_index(drop=True)


def export_variables():
    """Definition of every column of the export."""
    names = ', '.join(f'{score} {name}' for score, name in consts.RISK_NAMES.items())
    rows = [('asset_id', 'Asset identifier, as in the asset register and Spain_water_risk_asset_database.', ''),
            ('sector', 'Sector of the asset.', ''),
            ('province', 'Province of the asset point.', ''),
            ('point_x / point_y', 'Asset point.', f'm, {consts.WORK_CRS}'),
            ('lon / lat', 'Asset point.', 'degrees, WGS84'),
            ('gva_eur, employment, net_capital_stock_eur', 'GVA, jobs and net capital stock of the asset (asset '
                                                           'register).', 'EUR, jobs, EUR'),
            ('apothem_m', 'Hexagon sheets: apothem of the hexagon around the asset (uniform5km 5,000 m; ibat 1,000 m '
                          'animal production and manufacturing, 2,000 m power, 5,000 m mining).', 'm'),
            ('basin_id', 'Basin sheets: HYBAS_ID of the HydroBASINS basin the asset lies in.', '')]
    for name, units in EXPORT_SERVICES.values():
        rows.append((f'{name}_value', 'Mean of the service over the hexagon (hexagon sheets) or over the Spanish part '
                                      'of the basin (basin sheets).', units))
        rows.append((f'{name}_risk_class', f'Risk class against Spain\'s units of the same kind (hexagons of the same '
                                           f'apothem, or all basins of the level), Aqueduct-style thresholds at the '
                                           f'10th, 20th, 40th and 80th percentile: {names} (water provision only: '
                                           f'half or more of the pixels below 0). High risk = class >= '
                                           f'{consts.HIGH_RISK_MIN}.', 'class'))
    return pd.DataFrame(rows, columns=['column', 'description', 'units'])


def export_assets(folders):
    """06c export: the asset values of steps 05 and 06 as one sheet per unit (``EXPORT_UNITS``), CSV and Excel."""
    year = consts.SNAPSHOT_YEAR
    run_dir = folders.root.parent.parent
    tables = {'main': risk.Folders(run_dir).score / f'asset_scores_{year}.csv',
              'sens': folders.score / f'asset_scores_{year}.csv'}
    scores = {k: pd.read_csv(p).rename(columns={'scheme': 'unit'}) for k, p in tables.items() if p.exists()}
    out = folders.root / 'asset_export'
    out.mkdir(parents=True, exist_ok=True)
    sheets = {}
    for sheet, (kind, unit) in EXPORT_UNITS.items():
        if kind in scores and unit in set(scores[kind]['unit']):
            sheets[sheet] = export_sheet(scores[kind], unit, kind)
            sheets[sheet].to_csv(out / f'asset_es_values_{year}_{sheet}.csv', index=False, encoding='utf-8-sig')
    readme = pd.DataFrame({'note': [
        f'Asset-level ecosystem service values and risk classes, {year} snapshot (CLC+ Backbone land cover).',
        'One sheet per spatial unit: uniform5km = 5 km hexagon around every asset (main analysis); ibat = IBAT sector '
        'hexagon; basin_lev7 / basin_lev6 = the HydroBASINS level 7 / 6 basin the asset lies in.',
        'Values are raw model outputs (absolute units), the mean over the unit. Risk classes rank the unit against '
        'all units of the same kind in peninsular Spain, so they are relative to Spain.',
        'runoff_regulation is quickflow: a HIGH value means LOW regulation (higher risk class).',
        'Blank values: no valid pixel in the hexagon, or no basin with data (mostly coastal assets).',
        f'Written by step 06 of the pipeline (run folder {run_dir.name}).']})
    with pd.ExcelWriter(out / f'asset_es_values_{year}.xlsx', engine='openpyxl') as xl:
        for sheet, table in sheets.items():
            table.to_excel(xl, sheet_name=sheet, index=False)
        export_variables().to_excel(xl, sheet_name='variables', index=False)
        readme.to_excel(xl, sheet_name='readme', index=False)
    shape = ', '.join(f'{s} {len(t):,} x {t.shape[1]}' for s, t in sheets.items())
    print(f'Wrote asset_export/asset_es_values_{year}_<unit>.csv and .xlsx ({shape})')


# =====================================================================================================================
# 06d Figures and maps
# =====================================================================================================================

def fig_unit_map(folders, services, unit_name, unit, scheme_key, basins, assets):
    """Map of the units of peninsular Spain coloured by risk class, 2 x 2 panels (one per service), assets on top."""
    from pyproj import Transformer
    present = [k for k in services if landscape_file(folders, k, unit_name).exists()]
    if not present:
        return
    spain, neighbours, view_box = utils.map_layers()
    colors = risk.score_colors(scheme_key)
    n = len(present)
    ncols = 2 if n > 1 else 1
    nrows = math.ceil(n / ncols)
    bounds = view_box.total_bounds
    aspect = (bounds[3] - bounds[1]) / (bounds[2] - bounds[0])
    fig, grid = plt.subplots(nrows, ncols, figsize=(risk.PNAS_DOUBLE, risk.PNAS_DOUBLE / ncols * aspect * nrows + 0.9),
                             squeeze=False)
    for ax in grid.flat[n:]:
        ax.set_axis_off()
    axes = grid.flat[:n]
    to_plot = Transformer.from_crs(consts.WORK_CRS, consts.PLOT_CRS, always_xy=True)
    used = set()
    for j, (ax, key) in enumerate(zip(axes, present)):
        land = pd.read_csv(landscape_file(folders, key, unit_name))
        land_colors = [colors.get(int(s), risk.NO_DATA) for s in land[f'score_{scheme_key}']]
        used.update(int(s) for s in land[f'score_{scheme_key}'].unique())
        if unit['kind'] == 'basin':
            layer = basins.merge(land[['basin_id']].assign(_c=land_colors), on='basin_id', how='inner')
            layer = gpd.clip(layer, utils.load_provinces().dissolve()[['geometry']])   # the Spanish part was scored
            layer.to_crs(consts.PLOT_CRS).plot(ax=ax, color=layer['_c'], edgecolor='white', linewidth=0.1,
                                               zorder=3)
        else:
            x, y = to_plot.transform(land['cx'].values, land['cy'].values)
            utils.decorate_map(ax, neighbours, spain, view_box, labels=False, compass=False, scalebar=False,
                               compact=True)    # sets the extent, needed for the marker size
            fig.canvas.draw()
            width_pts = ax.get_window_extent().width * 72 / fig.dpi
            x0, x1 = ax.get_xlim()
            # flat-to-flat width 2a, about 1.3 x longer in EPSG:3857 at 40 degrees N; x 1.15 so neighbours overlap
            size = (2 * unit['apothem_m'] * 1.3 * 1.15 * width_pts / (x1 - x0)) ** 2
            ax.scatter(x, y, s=max(size, 0.05), c=land_colors, marker='H', linewidths=0, zorder=3, rasterized=True)
        ax_points = assets[assets['service'] == key]
        if not ax_points.empty:
            px, py = to_plot.transform(ax_points['point_x'].values, ax_points['point_y'].values)
            ax.scatter(px, py, s=0.04, color='#333333', alpha=0.35, linewidths=0, zorder=6, rasterized=True)
        utils.decorate_map(ax, neighbours, spain, view_box, labels=False, compass=False, scalebar=(j == n - 1),
                           compact=True)
        ax.set_title(f"{chr(97 + j)}  {services[key]['short']}", loc='left', fontsize=7.5, fontweight='bold',
                     color=risk.INK)
    labels = risk.legend_labels(scheme_key, present, services)
    handles = [Patch(facecolor=colors[s], edgecolor='white', label=f'{s} {consts.RISK_NAMES[s]} · {labels.get(s, "")}')
               for s in sorted(colors) if s in used]
    handles.append(Line2D([], [], marker='o', linestyle='', color='#333333', markersize=2, label='assets'))
    fig.subplots_adjust(wspace=0.04, hspace=0.12)
    fig.canvas.draw()
    y0 = min(ax.get_position().y0 for ax in axes)
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, y0 - 0.01), ncol=3, frameon=False,
               fontsize=5.5, handlelength=1.4, columnspacing=1.0,
               title=f'Risk class of the units — scheme {scheme_key}, {unit["label"]} (relative to peninsular Spain)',
               title_fontsize=6.5)
    risk.save_figure(folders, fig, f'fig_map_{unit_name}_{scheme_key}', dpi=consts.DPI)


def fig_units_high_risk(folders, services, sectors, main_sectors):
    """% of GVA at high risk per service across the units (main units of step 05 first) and class schemes."""
    d = sectors[sectors['sector'] == 'ALL'].rename(columns={'unit': 'scheme_unit'})
    if main_sectors is not None:
        m = main_sectors[main_sectors['sector'] == 'ALL'].rename(columns={'hex_scheme': 'scheme_unit'})
        d = pd.concat([m, d], ignore_index=True)
    order = list(dict.fromkeys(d['scheme_unit']))
    present = risk.services_present(d)
    if not present:
        return
    schemes = consts.SENSITIVITY_CLASS_SCHEMES
    offset = dict(zip(schemes, np.linspace(-0.24, 0.24, len(schemes))))
    fig, axes = plt.subplots(1, len(present), figsize=(risk.PNAS_DOUBLE, 0.9 + 0.26 * len(order)), sharey=True,
                             squeeze=False)
    y = np.arange(len(order))
    for j, (ax, key) in enumerate(zip(axes[0], present)):
        dd = d[d['service'] == key]
        for i, unit_name in enumerate(order):
            r = dd[dd['scheme_unit'] == unit_name].set_index('class_scheme')
            values = [r.loc[k, 'high_gva_pct'] for k in schemes if k in r.index]
            if values:
                ax.plot([min(values), max(values)], [i, i], color=risk.GRID, linewidth=3, solid_capstyle='round',
                        zorder=1)
            for k in schemes:
                if k in r.index:
                    ax.scatter(r.loc[k, 'high_gva_pct'], i + offset[k], s=16, marker=risk.SCHEME_MARKERS[k],
                               color=risk.SCHEME_COLORS[k], edgecolor='white', linewidth=0.5, zorder=3)
        ax.set_yticks(y)
        ax.set_yticklabels([utils.scheme_label(u) for u in order])
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.grid(axis='x', color=risk.GRID, linewidth=0.5, zorder=0)
        ax.tick_params(axis='y', length=0)
        for spine in ('top', 'right', 'left'):
            ax.spines[spine].set_visible(False)
        ax.set_xlabel('% of GVA at high risk', color=risk.INK_SOFT)
        title = textwrap.fill(f"{chr(97 + j)}  {services[key]['short']}", 24)
        ax.set_title(title, loc='left', fontsize=6.5, fontweight='bold', color=risk.INK)
    handles = [Line2D([], [], marker=risk.SCHEME_MARKERS[k], linestyle='', color=risk.SCHEME_COLORS[k], markersize=5,
                      label=consts.CLASS_SCHEMES[k]['label'].split(' (')[0]) for k in schemes]
    fig.tight_layout(w_pad=1.5, rect=(0, 0.1, 1, 1))
    fig.legend(handles=handles, loc='lower center', ncol=len(handles), frameon=False, fontsize=6,
               bbox_to_anchor=(0.5, 0.0))
    risk.save_figure(folders, fig, 'fig_units_high_risk')


def stage_figures(services, folders, units, run_dir):
    """06d: per unit the GVA by score, the map of the units and the provincial map; one overview figure."""
    print('=' * 70)
    print('Step 06d figures and maps of the sensitivity units')
    print('=' * 70)
    risk.set_font()
    year = consts.SNAPSHOT_YEAR
    by_score = pd.read_csv(folders.roll / f'sector_by_score_{year}.csv')
    sectors = pd.read_csv(folders.roll / f'sector_summary_{year}.csv')
    provinces = pd.read_csv(folders.roll / f'province_summary_{year}.csv')
    assets = pd.read_csv(folders.score / f'asset_scores_{year}.csv',
                         usecols=['service', 'unit', 'asset_id', 'point_x', 'point_y'])
    main_path = risk.Folders(run_dir).roll / f'sector_summary_{year}.csv'
    main_sectors = pd.read_csv(main_path) if main_path.exists() else None
    for unit_name, unit in units.items():
        if unit_name not in set(by_score['unit']):
            continue
        basins = load_basins(unit) if unit['kind'] == 'basin' else None
        for scheme_key in consts.SENSITIVITY_CLASS_SCHEMES:
            risk.fig_by_score(folders, services, by_score, unit_name, scheme_key, unit_col='unit')
        for scheme_key in consts.SENSITIVITY_MAP_SCHEMES:
            fig_unit_map(folders, services, unit_name, unit, scheme_key, basins,
                         assets[assets['unit'] == unit_name].drop_duplicates(['service', 'asset_id']))
            risk.fig_province(folders, services, provinces, sectors, unit_name, scheme_key, 'high_risk_pct',
                              unit_col='unit')
    fig_units_high_risk(folders, services, sectors, main_sectors)
    print(f'Done. Figures in: {folders.fig}')


# =====================================================================================================================
# Run
# =====================================================================================================================

def run(run_dir, stages='abcd'):
    """Run the sensitivity of the risk classes on the results of a run folder.

    Args:
        run_dir: Run folder that holds, for every enabled service, the asset tables of step 03 (including the hexagon
            units of ``consts.SENSITIVITY_UNITS``).
        stages: Which stages to run, in order: 'a' landscapes and edges (slow), 'b' scores, 'c' roll-ups,
            'd' figures and maps.
    """
    services = risk.risk_services(run_dir)
    folders = risk.Folders(run_dir, SUB)
    units = active_units()
    if not units:
        print('No sensitivity unit to run.')
        return
    if 'a' in stages:
        stage_landscapes(services, folders, units)
    if 'b' in stages:
        stage_scores(services, folders, units)
    if 'c' in stages:
        stage_rollups(folders)
    if 'd' in stages:
        stage_figures(services, folders, units, run_dir)

