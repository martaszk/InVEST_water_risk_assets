"""Helpers used by more than one step of the pipeline: the service object (settings, paths, labels), the
province layer and the common map style.
"""
from pathlib import Path

import pandas as pd

import consts


def fmt_erosion(value):
    """Format avoided erosion (t ha-1 yr-1): two decimals, none above 100.

    Args:
        value: Number.

    Returns:
        Text.
    """
    return f'{value:.2f}' if abs(value) < 100 else f'{value:,.0f}'


class Service:
    """One ecosystem service of ``consts.SERVICES``: its settings, folders and labels.

    Attributes:
        name: Key in ``consts.SERVICES`` (e.g. 'water_provision').
        key: Stem of the file names (e.g. 'swy_lavail2023').
        run_dir: Folder of the current run.
        dist_dir, zonal_dir, gva_dir, map_dir: Output folders of the steps.
        value_col: Column of the hexagon mean in the zonal table.
    """

    def __init__(self, name, run_dir):
        """Read the settings of one service.

        Args:
            name: Key in ``consts.SERVICES``.
            run_dir: Folder of the run; the service writes to sub-folders of ``run_dir / name``.
        """
        if name not in consts.SERVICES:
            raise SystemExit(f'ERROR: unknown service {name!r}; choose from {list(consts.SERVICES)}')
        self.name = name
        self.cfg = consts.SERVICES[name]
        self.key = self.cfg['key']
        self.run_dir = Path(run_dir)
        self.root = self.run_dir / name
        self.dist_dir = self.root / 'distribution'
        self.zonal_dir = self.root / f'zonal_4sectors_{self.key}'
        self.gva_dir = self.root / f'gva_employment_{self.key}'
        self.map_dir = self.root / 'maps'
        self.prefix, self.suffix = self.cfg['prefix'], self.cfg['suffix']
        self.value_col = f'{self.prefix}_mean{self.suffix}'
        self.zonal_columns = [f'{self.prefix}_{stat}{self.suffix}' for stat in ('mean', 'median', 'min', 'max')]

    # ---- paths ---------------------------------------------------------------------------------------------------
    @property
    def raster(self):
        """Path of the raw raster of the service (``consts.RASTER_DIR``)."""
        return Path(consts.RASTER_DIR) / self.cfg['raster']

    @property
    def summary_file(self):
        """Path of the pixel distribution summary written by step 01."""
        return self.dist_dir / f'{self.key}_distribution_summary.csv'

    def zonal_file(self, scheme):
        """Path of the per-asset zonal table of step 02 for one hexagon scheme."""
        return self.zonal_dir / f'{self.key}_{scheme}_assets_zonal_stats.csv'

    def make_dirs(self, *attributes):
        """Create output folders.

        Args:
            *attributes: Names of the folder attributes (e.g. 'zonal_dir').
        """
        for attribute in attributes:
            getattr(self, attribute).mkdir(parents=True, exist_ok=True)

    # ---- numbers and labels --------------------------------------------------------------------------------------
    def fmt(self, value):
        """Format a value of the raw variable with its unit, as in tables and legends."""
        if self.cfg['fmt'] is None:
            return fmt_erosion(value)
        return self.cfg['fmt'].format(value)

    def summary_values(self):
        """Read the summary table of step 01.

        Returns:
            Series metric -> value.
        """
        if not self.summary_file.exists():
            raise SystemExit(f'ERROR: {self.summary_file} not found. Run step 01 first.')
        return pd.read_csv(self.summary_file).set_index('metric')['value']


# =====================================================================================================================
# Hexagon schemes and class schemes
# =====================================================================================================================

def asset_schemes():
    """Hexagon schemes of the asset tables of steps 02 and 03.

    Returns:
        The main schemes (``consts.HEX_SCHEMES``) and, with ``consts.RUN_SENSITIVITY``, the hexagon units of step 06.
    """
    extra = ([name for name, unit in consts.SENSITIVITY_UNITS.items() if unit['kind'] == 'hex']
             if consts.RUN_SENSITIVITY else [])
    return list(consts.HEX_SCHEMES) + [name for name in extra if name not in consts.HEX_SCHEMES]


def asset_apothem(sector, scheme):
    """Apothem (m) of the hexagon around an asset of a sector in a hexagon scheme."""
    if scheme == 'uniform':
        return consts.UNIFORM_APOTHEM_M
    if scheme == 'ibat':
        return consts.IBAT_APOTHEM_M.get(sector, consts.DEFAULT_IBAT_APOTHEM_M)
    unit = consts.SENSITIVITY_UNITS.get(scheme)
    if unit and unit['kind'] == 'hex':
        return unit['apothem_m']
    raise SystemExit(f'ERROR: unknown hexagon scheme {scheme!r}')


def scheme_spec(scheme):
    """What defines the hexagons of a scheme (for the record of step 02): one apothem, or one per sector."""
    if scheme == 'ibat':
        return {**consts.IBAT_APOTHEM_M, 'default': consts.DEFAULT_IBAT_APOTHEM_M}
    return asset_apothem(None, scheme)


def scheme_label(scheme):
    """Label of a hexagon scheme or a sensitivity unit, for figures."""
    if scheme in consts.SCHEME_LABEL:
        return consts.SCHEME_LABEL[scheme]
    return consts.SENSITIVITY_UNITS[scheme]['label']


def scheme_pcts(scheme_key, service):
    """Percentiles of badness that bound the classes of a class scheme for one service."""
    pcts = consts.CLASS_SCHEMES[scheme_key]['pcts']
    return list(pcts[service]) if isinstance(pcts, dict) else list(pcts)


def n_classes(scheme_key):
    """Number of percentile classes of a class scheme (the same for every service)."""
    pcts = consts.CLASS_SCHEMES[scheme_key]['pcts']
    return len(next(iter(pcts.values())) if isinstance(pcts, dict) else pcts) + 1


# =====================================================================================================================
# Provinces and maps
# =====================================================================================================================

def load_register():
    """Read the asset register (``consts.ASSET_REGISTER``), one row per asset.

    Returns:
        DataFrame with asset_id, sector (pipeline names, ``consts.REGISTER_SECTORS``), latitude, longitude (WGS84)
        and asset_gva, asset_emp, asset_cap (``consts.REGISTER_COLUMNS``).
    """
    path = Path(consts.ASSET_REGISTER)
    if not path.exists():
        raise SystemExit(f'ERROR: asset register not found: {path}')
    table = pd.read_csv(path)
    needed = ['asset_id', 'sector', 'latitude', 'longitude'] + list(consts.REGISTER_COLUMNS)
    missing = [c for c in needed if c not in table.columns]
    if missing:
        raise SystemExit(f'ERROR: column(s) {missing} not in {path.name}. Columns: {list(table.columns)}')
    unknown = sorted(set(table['sector']) - set(consts.REGISTER_SECTORS))
    if unknown:
        raise SystemExit(f'ERROR: sector(s) {unknown} of {path.name} not in consts.REGISTER_SECTORS')
    if not table['asset_id'].is_unique:
        raise SystemExit(f'ERROR: asset_id is not unique in {path.name}')
    table['sector'] = table['sector'].map(consts.REGISTER_SECTORS)
    table = table.rename(columns=consts.REGISTER_COLUMNS)
    return table[['asset_id', 'sector', 'latitude', 'longitude'] + list(consts.REGISTER_COLUMNS.values())]


def load_provinces():
    """Read the provinces, dissolved on ``consts.PROVINCE_COL``, with the autonomous community kept as a label.

    Returns:
        GeoDataFrame with province, ccaa and geometry in ``consts.WORK_CRS``.
    """
    import geopandas as gpd
    provinces = gpd.read_file(consts.PROVINCE_SHP)
    provinces = provinces.set_crs(consts.WORK_CRS) if provinces.crs is None else provinces.to_crs(consts.WORK_CRS)
    for column in (consts.PROVINCE_COL, consts.CCAA_COL):
        if column not in provinces.columns:
            raise SystemExit(f'Column {column!r} not in {Path(consts.PROVINCE_SHP).name}. '
                             f'Available: {list(provinces.columns)}')
    provinces = provinces[[consts.PROVINCE_COL, consts.CCAA_COL, 'geometry']].rename(
        columns={consts.PROVINCE_COL: 'province', consts.CCAA_COL: 'ccaa'})
    return provinces.dissolve(by='province', as_index=False, aggfunc='first')


def map_layers():
    """Return the layers shared by all maps.

    Returns:
        Tuple (outline of Spain, neighbouring countries or None, view box) in ``consts.PLOT_CRS``.
    """
    import geopandas as gpd
    from shapely.geometry import box
    view = consts.VIEW_BBOX_WGS84
    view_box = gpd.GeoDataFrame(geometry=[box(view['west'], view['south'], view['east'], view['north'])],
                                crs='EPSG:4326').to_crs(consts.PLOT_CRS)
    spain = load_provinces().dissolve().to_crs(consts.PLOT_CRS)[['geometry']]
    neighbours = None
    if consts.NE_COUNTRIES_SHP and Path(consts.NE_COUNTRIES_SHP).exists():
        try:
            world = gpd.read_file(consts.NE_COUNTRIES_SHP).to_crs(consts.PLOT_CRS)
            neighbours = gpd.clip(world[world['NAME'].isin(consts.NEIGHBOURS)], view_box)
        except Exception as error:
            print(f'  (neighbours skipped: {str(error)[:60]})')
    return spain, neighbours, view_box


def decorate_map(ax, neighbours, spain, view_box, labels=True, compass=True, scalebar=True, compact=False):
    """Apply the map style: neighbours, outline of Spain, compass rose, scale bar and extent.

    Args:
        ax: Matplotlib axes.
        neighbours: Neighbouring countries, or None.
        spain: Outline of Spain.
        view_box: View box from ``map_layers``.
        labels: False for small panels (no country names, no middle scale label).
        compass: False to leave out the compass rose.
        scalebar: False to leave out the scale bar.
        compact: with ``labels=False``, one '200 km' label above the bar (small multiples of the risk classes).
    """
    from pyproj import Transformer
    if neighbours is not None:
        neighbours.plot(ax=ax, facecolor='#e8e5dc', edgecolor='#888888', linewidth=0.5, alpha=0.6, zorder=2)
        if labels:
            transformer = Transformer.from_crs('EPSG:4326', consts.PLOT_CRS, always_xy=True)
            for name, (lon, lat) in {'Portugal': (-8.5, 39.5), 'France': (1.5, 43.8), 'Morocco': (-5.0, 35.0)}.items():
                x, y = transformer.transform(lon, lat)
                ax.text(x, y, name, ha='center', va='center', fontsize=8, fontstyle='italic', color='#777777',
                        zorder=7)
    spain.plot(ax=ax, facecolor='none', edgecolor='#333333', linewidth=1.0, zorder=5)
    bounds = view_box.total_bounds
    ax.set_xlim(bounds[0], bounds[2])
    ax.set_ylim(bounds[1], bounds[3])
    ax.set_facecolor('#e6eef3')
    width, height = bounds[2] - bounds[0], bounds[3] - bounds[1]
    cx, cy = bounds[2] - width * 0.08, bounds[1] + height * 0.13
    if compass:
        _compass(ax, cx, cy, height * 0.04)
    bar, bx, by, tick = 200_000, cx - 100_000, bounds[1] + height * 0.04, height * 0.005
    if scalebar:
        ax.plot([bx, bx + bar], [by, by], color='black', linewidth=2, zorder=8, solid_capstyle='butt')
        for x in (bx, bx + bar):
            ax.plot([x, x], [by - tick, by + tick], color='black', linewidth=1.5, zorder=8)
        ax.plot([bx + bar / 2] * 2, [by - tick * 0.6, by + tick * 0.6], color='black', linewidth=1, zorder=8)
        if compact and not labels:
            ax.text(bx + bar / 2, by + tick * 2.5, '200 km', ha='center', va='bottom', fontsize=5.5, zorder=8)
        else:
            ticks = (((bx, '0'), (bx + bar / 2, '100'), (bx + bar, '200 km')) if labels
                     else ((bx, '0'), (bx + bar, '200 km')))
            for x, text in ticks:
                ax.text(x, by - tick * 2.8, text, ha='center', va='top' if compact else 'baseline',
                        fontsize=7 if labels else 6, zorder=8)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel('')
    ax.set_ylabel('')
    for spine in ax.spines.values():
        spine.set_visible(False)


def _compass(ax, x, y, size, zorder=9):
    """Draw the compass rose of the map style."""
    import matplotlib.pyplot as plt
    dark, light = '#333333', '#cccccc'
    for xs, ys, color in [((x, x - size * 0.15, x), (y + size, y, y + size * 0.15), dark),
                          ((x, x + size * 0.15, x), (y + size, y, y + size * 0.15), light),
                          ((x, x - size * 0.15, x), (y - size, y, y - size * 0.15), light),
                          ((x, x + size * 0.15, x), (y - size, y, y - size * 0.15), dark),
                          ((x + size, x, x + size * 0.15), (y, y - size * 0.15, y), dark),
                          ((x + size, x, x + size * 0.15), (y, y + size * 0.15, y), light),
                          ((x - size, x, x - size * 0.15), (y, y - size * 0.15, y), light),
                          ((x - size, x, x - size * 0.15), (y, y + size * 0.15, y), dark)]:
        ax.fill(xs, ys, color=color, zorder=zorder)
    ax.add_patch(plt.Circle((x, y), size * 0.08, color='white', ec='#333333', linewidth=0.8, zorder=zorder + 1))
    offset = size * 1.25
    ax.text(x, y + offset, 'N', ha='center', va='center', fontsize=9, fontweight='bold', color='#333333',
            zorder=zorder + 1)
    for dx, dy, text in ((0, -offset, 'S'), (offset, 0, 'E'), (-offset, 0, 'W')):
        ax.text(x + dx, y + dy, text, ha='center', va='center', fontsize=7, color='#666666', zorder=zorder + 1)
