"""Step 02: zonal statistics of the raw raster in a hexagon around every asset, for the four sectors and every
hexagon scheme.

Assets: the asset register ``consts.ASSET_REGISTER`` (Manufacturing zone centroids, Intensive animal production,
Mining, Power production; continental Spain). Hexagons: scheme 'uniform' gives every asset a 5 km apothem hexagon; scheme
'ibat' gives each sector its own apothem (``consts.IBAT_APOTHEM_M``); with ``consts.RUN_SENSITIVITY`` the hexagon units
of step 06 add schemes of one apothem each (e.g. 'hex_0.5km'). A pixel belongs to a hexagon when its centre
lies inside (``consts.ALL_TOUCHED = False``; True counts every pixel the hexagon touches). Each hexagon is described
by its 2023 state, read from the RAW raster, independent of the exposure rule::

    <prefix>_mean / median / min / max   value of the raster inside the hexagon
    deficit_frac | zero_frac             share of valid pixels with a value < 0 (water provision) or = 0 (others)
    n_pix                                number of valid pixels

The risk classes (step 05) score the assets from the hexagon mean, so changing the class schemes never needs this
step again. Runtime scales with the number of pixels per hexagon: minutes at 26 m, about half an hour at 10 m.

Outputs (``<service>/zonal_4sectors_<key>/``, per scheme):
    <key>_<scheme>_assets_zonal_stats.csv       one row per asset
    <key>_<scheme>_assets_hexagons.gpkg         hexagons with the statistics (for QGIS)
    <key>_<scheme>_<top>.csv                    the ``consts.TOP_N`` assets with the worst hexagon means
    <key>_<scheme>_<map>.png                    map of the hexagon means (uniform and ibat only)
    zonal_settings.json                         what the tables depend on (input files, ALL_TOUCHED, hexagon size per
                                                scheme); ``run.py --zonal-from`` reuses a table only if its record
                                                matches the run
"""
import json
import math
import shutil
from pathlib import Path

import geopandas as gpd
import matplotlib
import numpy as np
import pandas as pd
import rasterio
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, TwoSlopeNorm
from rasterstats import zonal_stats
from shapely.geometry import Polygon

import consts
import utils

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

MAP_ALPHA = 0.8
RECORD_NAME = 'zonal_settings.json'     # what the zonal tables depend on; checked when they are reused


# =====================================================================================================================
# Assets and hexagons
# =====================================================================================================================

def make_hexagon(cx, cy, apothem):
    """Build a flat-sided hexagon.

    Args:
        cx: X of the centre.
        cy: Y of the centre.
        apothem: Distance from the centre to the middle of a side (m).

    Returns:
        Shapely Polygon.
    """
    radius = apothem * 2 / math.sqrt(3)
    points = [(cx + radius * math.cos(math.radians(60 * i)), cy + radius * math.sin(math.radians(60 * i)))
              for i in range(6)]
    points.append(points[0])
    return Polygon(points)


def load_assets():
    """Read the assets of the four sectors from the asset register (continental Spain).

    Returns:
        GeoDataFrame with asset_id, sector and point geometry in ``consts.WORK_CRS``.
    """
    print(f'\nLoading assets from {consts.ASSET_REGISTER.name}...')
    table = utils.load_register()
    assets = gpd.GeoDataFrame(table[['asset_id', 'sector']],
                              geometry=gpd.points_from_xy(table['longitude'], table['latitude']),
                              crs='EPSG:4326').to_crs(consts.WORK_CRS)
    for name, n in assets['sector'].value_counts().items():
        print(f'  {name:<28} {n:>7,} assets')
    print(f"  {'TOTAL':<28} {len(assets):>7,}")
    return assets



def build_hexagons(assets, scheme):
    """Build the hexagon of every asset.

    Args:
        assets: Result of ``load_assets``.
        scheme: Hexagon scheme ('uniform', 'ibat' or a hexagon unit of step 06).

    Returns:
        GeoDataFrame with asset_id, sector, apothem_m, point_x, point_y and the hexagon geometry.
    """
    apothem = np.array([utils.asset_apothem(sector, scheme) for sector in assets['sector']], dtype=float)
    points = assets.geometry.values
    return gpd.GeoDataFrame({
        'asset_id': assets['asset_id'].values, 'sector': assets['sector'].values, 'apothem_m': apothem,
        'point_x': [p.x for p in points], 'point_y': [p.y for p in points],
        'geometry': [make_hexagon(p.x, p.y, a) for p, a in zip(points, apothem)],
    }, crs=consts.WORK_CRS)


# =====================================================================================================================
# Zonal statistics
# =====================================================================================================================

def make_add_stats(svc):
    """Build the extra statistic passed to rasterstats.

    Args:
        svc: ``utils.Service``.

    Returns:
        Dict name -> function of a masked array: the deficit or zero share.
    """
    deficit = svc.cfg['frac'] == 'deficit_frac'

    def fraction(array):
        values = array.compressed()
        if not values.size:
            return np.nan
        return float((values < 0).mean() if deficit else (values == 0).mean())

    return {svc.cfg['frac']: fraction}


def zonal(svc, hexagons, nodata, add_stats):
    """Compute the zonal statistics of all hexagons, in chunks.

    Args:
        svc: ``utils.Service``.
        hexagons: Result of ``build_hexagons``.
        nodata: Nodata value of the raster.
        add_stats: Result of ``make_add_stats``.

    Returns:
        DataFrame in the order of ``hexagons`` with the statistics named for the service.
    """
    out = []
    n = len(hexagons)
    n_chunks = math.ceil(n / consts.CHUNK_SIZE)
    for i in range(n_chunks):
        first, last = i * consts.CHUNK_SIZE, min((i + 1) * consts.CHUNK_SIZE, n)
        print(f'      chunk {i + 1}/{n_chunks} ({first:,}-{last:,})', flush=True)
        out.extend(zonal_stats(hexagons.geometry.iloc[first:last], str(svc.raster),
                               stats=['mean', 'median', 'min', 'max', 'count'], add_stats=add_stats, nodata=nodata,
                               all_touched=consts.ALL_TOUCHED))
    names = dict(zip(['mean', 'median', 'min', 'max'], svc.zonal_columns))
    return pd.DataFrame(out).rename(columns={**names, 'count': 'n_pix'})


# =====================================================================================================================
# Map of the hexagon means
# =====================================================================================================================

def map_norm(svc, results):
    """Build the colour scale of the hexagon maps, shared by both schemes.

    Args:
        svc: ``utils.Service``.
        results: Dict scheme -> hexagon table.

    Returns:
        Tuple (matplotlib Normalize, text describing the scale).
    """
    pooled = pd.concat([h[svc.value_col].dropna() for h in results.values()])
    scale = svc.cfg['map']['scale']
    if scale == 'symmetric':
        limit = float(max(abs(pooled.quantile(0.02)), abs(pooled.quantile(0.98)))) or 1.0
        return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit), f'Symmetric scale ±{limit:.0f} {svc.cfg["unit"]}'
    if scale == 'zero_p98':
        upper = float(pooled.quantile(0.98)) or 1.0
        return Normalize(0, upper), f'Scale 0–{upper:.0f} {svc.cfg["unit"]} (98th pct)'
    low, high = float(pooled.quantile(0.02)), float(pooled.quantile(0.98))
    norm = Normalize(low, high if high > low else low + 1e-3)
    return norm, f'Scale {svc.fmt(norm.vmin)}–{svc.fmt(norm.vmax)} (2–98th pct)'


def make_map(svc, hexagons, scheme, norm, scale_text, layers, out_png):
    """Draw the map of the hexagon means.

    Args:
        svc: ``utils.Service``.
        hexagons: Hexagon table of one scheme.
        scheme: 'uniform' or 'ibat'.
        norm: Colour scale from ``map_norm``.
        scale_text: Text of the scale for the legend.
        layers: Result of ``utils.map_layers``.
        out_png: File to write.
    """
    spain, neighbours, view_box = layers
    style = svc.cfg['map']
    plot = hexagons.to_crs(consts.PLOT_CRS).sort_values('apothem_m', ascending=False)   # small IBAT hexagons on top
    fig, (ax, ax_leg) = plt.subplots(1, 2, figsize=(16, 10), gridspec_kw={'width_ratios': [3, 1]})
    plot.plot(ax=ax, column=svc.value_col, cmap=style['cmap'], norm=norm, linewidth=0, alpha=MAP_ALPHA, zorder=4,
              missing_kwds={'color': '#cccccc', 'alpha': 0.3})
    utils.decorate_map(ax, neighbours, spain, view_box)
    n_valid = int(plot[svc.value_col].notna().sum())
    ax.set_title(f'{style["title"]} around assets — {consts.EPOCH_LABEL}\n{utils.scheme_label(scheme)} — '
                 f'n = {n_valid:,}', fontsize=13, fontweight='bold', pad=12, loc='left')
    ax_leg.set_axis_off()
    box = ax_leg.get_position()
    cax = fig.add_axes([box.x0 + 0.02, box.y0 + box.height * 0.225, 0.035, box.height * 0.55])
    mappable = ScalarMappable(norm=norm, cmap=plt.get_cmap(style['cmap']))
    mappable.set_array([])
    colorbar = fig.colorbar(mappable, cax=cax, orientation='vertical', extend=style['extend'])
    colorbar.set_label(style['cbar'].replace('{unit}', svc.cfg['unit']), fontsize=10, fontweight='bold', labelpad=10)
    colorbar.ax.tick_params(labelsize=9)
    fig.text(box.x0 + 0.07, box.y0 + 0.16, f"{style['note']}\n\n{scale_text}\nshared across both schemes",
             fontsize=8, color='#555555', ha='left', va='center')
    fig.savefig(out_png, dpi=consts.DPI, bbox_inches='tight', facecolor='white')
    plt.close(fig)


# =====================================================================================================================
# Run
# =====================================================================================================================

def zonal_record(svc):
    """Everything the zonal tables depend on, so that reused tables can be checked against this run.

    Args:
        svc: ``utils.Service``.

    Returns:
        Dict (JSON-ready): raster and asset register (name, size in bytes), ``ALL_TOUCHED`` and, under 'schemes',
        the hexagon size of every scheme.
    """
    register = Path(consts.ASSET_REGISTER)
    record = {'raster': [svc.raster.name, svc.raster.stat().st_size],
              'assets': [register.name, register.stat().st_size], 'all_touched': consts.ALL_TOUCHED,
              'schemes': {scheme: utils.scheme_spec(scheme) for scheme in utils.asset_schemes()}}
    return json.loads(json.dumps(record))


OLD_SCHEME_KEYS = ('hex_schemes', 'uniform_apothem_m', 'ibat_apothem_m', 'default_ibat_apothem_m')
# Keys and column of the tables written while step 02 still computed the normalised score (removed 2026-11-25). The
# score does not change the other columns, so such tables are reused; the column is dropped when they are copied.
OLD_SCORE_KEYS = ('norm_lo', 'norm_hi', 'invert')
OLD_SCORE_COLUMN = 'score_mean'


def record_schemes(record):
    """Hexagon size of every scheme in a record (also reads records written before 'schemes' existed)."""
    if 'schemes' in record:
        return record['schemes']
    sizes = {'uniform': record.get('uniform_apothem_m'),
             'ibat': {**record.get('ibat_apothem_m', {}), 'default': record.get('default_ibat_apothem_m')}}
    return {scheme: sizes.get(scheme) for scheme in record.get('hex_schemes', [])}


def reuse(svc, reuse_dir, schemes):
    """Copy the zonal tables of an earlier run instead of recomputing them, scheme by scheme.

    A table is reused only if its record (``RECORD_NAME``, written by this step) matches the inputs and settings of
    this run and the hexagon size of its scheme is the same; a different input or setting stops the run, because no
    table would fit. Schemes without a table there are computed.

    Args:
        svc: ``utils.Service``.
        reuse_dir: An earlier run folder, its service folder, its ``zonal_4sectors_<key>`` folder, or any folder with
            the tables and their record.
        schemes: Hexagon schemes of this run.

    Returns:
        Set of the schemes whose tables were reused.
    """
    candidates = [Path(reuse_dir) / sub for sub in ('', svc.zonal_dir.name, Path(svc.name) / svc.zonal_dir.name)]
    found = [folder for folder in candidates if any((folder / svc.zonal_file(s).name).exists() for s in schemes)]
    if not found:
        print(f'  no zonal tables of {svc.name} in {reuse_dir}; computing them')
        return set()
    reuse_dir = found[0]
    record_file = reuse_dir / RECORD_NAME
    if not record_file.exists():
        raise SystemExit(f'ERROR: {reuse_dir} has no {RECORD_NAME}, so its zonal tables cannot be checked against '
                         'the settings of this run. Run without --zonal-from to compute them.')
    stored, current = json.loads(record_file.read_text(encoding='utf-8')), zonal_record(svc)
    common = [key for key in sorted(set(stored) | set(current)) if key not in ('schemes',) + OLD_SCHEME_KEYS + OLD_SCORE_KEYS]
    differ = [key for key in common if stored.get(key) != current.get(key)]
    if differ:
        lines = '\n'.join(f'    {key}: tables {stored.get(key)!r}, this run {current.get(key)!r}' for key in differ)
        raise SystemExit(f'ERROR: the zonal tables in {reuse_dir} do not fit this run:\n{lines}\n'
                         'Run without --zonal-from to compute them.')
    stored_schemes = record_schemes(stored)
    reused = {s for s in schemes if stored_schemes.get(s) == current['schemes'][s]
              and (reuse_dir / svc.zonal_file(s).name).exists()}
    same_folder = reuse_dir.resolve() == svc.zonal_dir.resolve()
    svc.make_dirs('zonal_dir')
    for scheme in schemes:
        name = svc.zonal_file(scheme).name
        if scheme not in reused:
            print(f'  {name}: not in {reuse_dir} with this hexagon size; computing it')
        elif same_folder:
            print(f'  {name}: already here (record matches)')
        else:
            table = pd.read_csv(reuse_dir / name, dtype=str, keep_default_na=False)    # as text: numbers unchanged
            if OLD_SCORE_COLUMN in table.columns:
                table.drop(columns=OLD_SCORE_COLUMN).to_csv(svc.zonal_dir / name, index=False)
            else:
                shutil.copy2(reuse_dir / name, svc.zonal_dir / name)
            print(f'  reused {name} from {reuse_dir} (record matches)')
    return reused


def run(svc, zonal_from=None):
    """Compute the zonal statistics of one service for every hexagon scheme (``utils.asset_schemes``).

    Args:
        svc: ``utils.Service``.
        zonal_from: Folder with zonal tables of an earlier run; the tables that fit this run are copied and only the
            other schemes are computed (the slow step). None = compute all.

    Returns:
        Dict scheme -> table of the computed hexagons with their statistics (empty when all tables were reused).
    """
    cfg = svc.cfg
    print('=' * 70)
    print(f'Step 02 zonal statistics - {svc.name} - {consts.EPOCH_LABEL} snapshot')
    print('=' * 70)
    schemes = utils.asset_schemes()
    reused = reuse(svc, zonal_from, schemes) if zonal_from is not None else set()
    todo = [scheme for scheme in schemes if scheme not in reused]
    svc.make_dirs('zonal_dir')
    if not todo:
        (svc.zonal_dir / RECORD_NAME).write_text(json.dumps(zonal_record(svc), indent=2), encoding='utf-8')
        return {}
    if not svc.raster.exists():
        raise SystemExit(f'ERROR: raster not found: {svc.raster}')
    add_stats = make_add_stats(svc)
    with rasterio.open(svc.raster) as src:
        nodata = src.nodata
        print(f'Raster: {svc.raster.name}  {src.res[0]:.1f} m  nodata={nodata}  {src.crs}')
        if str(src.crs).upper() != consts.WORK_CRS:
            raise SystemExit(f'ERROR: raster CRS {src.crs} is not {consts.WORK_CRS}.')

    assets = load_assets()
    results = {}
    top_name, top_ascending = cfg['top']
    columns = ['asset_id', 'sector', 'apothem_m', 'point_x', 'point_y', *svc.zonal_columns, cfg['frac'], 'n_pix']
    for scheme in todo:
        print('\n' + '=' * 70)
        print(f'HEXAGON SCHEME: {scheme}  ({utils.scheme_label(scheme)})')
        print('=' * 70)
        hexagons = build_hexagons(assets, scheme)
        for sector, apothem in sorted(hexagons.groupby('sector')['apothem_m'].first().items()):
            print(f'    {sector:<18} {apothem / 1000:.1f} km')
        stats = zonal(svc, hexagons, nodata, add_stats)
        hexagons = gpd.GeoDataFrame(pd.concat([hexagons.reset_index(drop=True), stats], axis=1), geometry='geometry',
                                    crs=consts.WORK_CRS)
        n_missing = int(hexagons[svc.value_col].isna().sum())
        if n_missing:
            print(f'    !! {n_missing:,} assets have no valid pixels (outside the raster)')
        stem = svc.zonal_dir / f'{svc.key}_{scheme}'
        hexagons[columns].to_csv(f'{stem}_assets_zonal_stats.csv', index=False)
        hexagons.to_file(f'{stem}_assets_hexagons.gpkg', driver='GPKG')
        (hexagons[hexagons[svc.value_col].notna()].sort_values(svc.value_col, ascending=top_ascending)
         .head(consts.TOP_N)[columns].to_csv(f'{stem}_{top_name}.csv', index=False))
        results[scheme] = hexagons
        valid = hexagons[hexagons[svc.value_col].notna()]
        print(f"\n    {'sector':<28}{'n':>7}{cfg['mean_header']:>10}{'median':>11}")
        print('    ' + '-' * 56)
        for sector, group in list(valid.groupby('sector')) + [('ALL', valid)]:
            print(f"    {sector:<28}{len(group):>7,}{cfg['mean_print'].format(group[svc.value_col].mean())}"
                  f"{group[svc.value_col].median():>11.3f}")

    (svc.zonal_dir / RECORD_NAME).write_text(json.dumps(zonal_record(svc), indent=2), encoding='utf-8')

    main = {scheme: table for scheme, table in results.items() if scheme in consts.HEX_SCHEMES}
    if main:
        print('\nBuilding maps...')
        norm, scale_text = map_norm(svc, main)
        layers = utils.map_layers()
        for scheme, hexagons in main.items():
            out = svc.zonal_dir / f'{svc.key}_{scheme}_{cfg["map_suffix"]}.png'
            make_map(svc, hexagons, scheme, norm, scale_text, layers, out)
            print(f'  map: {out.name}')
    print(f'\nDone. Outputs in: {svc.zonal_dir}')
    return results
