"""Step 07: figures of the article (3 main text, 4 supplementary). All the code that draws them is in this file.

Built from the tables of steps 05 and 06 (and the rasters for Fig. 3a and S1); nothing is recomputed. Main-text figures use
the hexagon scheme ``consts.ARTICLE_HEX_SCHEME`` (uniform 5 km) and the class scheme ``consts.MAIN_SCHEME`` (C,
Aqueduct-style thresholds: 10/20/40/80th percentiles).

    Fig1   assets used in the analysis, one panel per sector, and a table of assets, GVA, employment and net capital
           stock per sector (house style of the Spain asset maps)
    Fig2   share of the GVA at high risk, for all four services at once (compound risk) and for each service: a per
           province (maps), b per sector (heat map)
    Fig3   the assets in their landscapes: a mean of each service in the 5 km asset hexagons (classes of Fig. S1),
           b the asset hexagons (GVA-weighted) in the distribution of Spain's 5 km landscapes, with the class edges,
           c risk class of the asset hexagons (Aqueduct class names and percentile ranges); one column per service
    FigS1  the four InVEST services (raw values)
    FigS2_1  risk class of the units: a 5 km landscape hexagons (main), b 1 km hexagons, c HydroBASINS level 7
             (step 06); one column per service
    FigS2_2  share of assets at a high or extremely high risk and b extremely high risk across spatial units
             (hexagons 0.5-5 km, IBAT, basins) and class schemes (Aqueduct-style thresholds, quartiles, quintiles)
    FigS3  zoom on the assets of a 30 x 30 km window (Cinco Villas): their unit under 5 km hexagons and level 6
           basins, risk class of a water provision and b runoff retention, over the CLC+ land cover; locator map

Workflow (after M. Kummu and X. Huggins): every map panel is written WITHOUT
legend, title or panel letter, at its final width, to a stable file name; legends are written separately (SVG with
editable text + PNG; no PDF). Place both as LINKS in one Illustrator / Affinity file (one artboard per figure); a re-run
overwrites them at the same size, so the links update in place. Charts are written complete. ``Fig*.png`` are the
assembled figures (panels, legends, letters and titles at their true size), for review or direct use. Fig. 1 (assets)
is one PNG in the house style of the Spain asset maps (background,
compass rose, scale bar, country names).

Sections of this file:
    1 Settings
    2 Journal style, colour maps, map canvas and export
    3 Layout, map layers and assembly of the figures
    4 Main text: Fig. 1 (assets), Fig. 2 (provinces and sectors), Fig. 3 (the assets in their landscapes)
    5 Supplementary: Fig. S1, S2.1, S2.2, S3
    6 Run

Outputs (``figures_article/`` of the run folder):
    maps/fig<N><panel>_<name>.png          legend-free map panels (transparent, ARTICLE_MAP_DPI)
    legends/legend_<name>.svg / .png       legends
    charts/fig<N>_<name>.png               charts (complete, with axes and panel letters)
    Fig1.png ... Fig3.png, FigS1.png, FigS2_1.png, FigS2_2.png, FigS3.png   assembled figures
    manifest.csv                           every file with its size in mm (for the artboards)
"""
import csv
import datetime
import shutil
import sys
import textwrap
import warnings
from pathlib import Path

import geopandas as gpd
import matplotlib as mpl
import numpy as np
import pandas as pd
import rasterio
import shapely
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from pyproj import Transformer
from rasterio.enums import Resampling
from shapely.geometry import box as shapely_box

import consts
import step_05_risk_classes as risk
import utils

mpl.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

# =====================================================================================================================
# 1 Settings
# =====================================================================================================================

SUB = 'figures_article'
LEGEND_FORMATS = ('svg', 'png')     # no PDF output
LEGEND_DPI = 600                    # PNG copy of the legends
CHART_DPI = 600                     # charts (complete figures with axes)
GAP = 2.0                           # mm between panels
TITLE_H = 4.0                       # mm for a row of panel titles
INK, SOFT, GRID = '#1a1a1a', '#595959', '#e3e3e3'
NEIGHBOUR = '#efefef'
SERVICES = ['water_provision', 'quickflow', 'runoff_retention', 'avoided_erosion']
SERVICE_NAME = {'water_provision': 'Water provision (local recharge)', 'quickflow': 'Runoff regulation (chronic)',
                'runoff_retention': 'Stormwater runoff retention (acute)',
                'avoided_erosion': 'Sediment retention (avoided erosion)'}
# names of the class schemes in the figures (consts.CLASS_SCHEMES keys A-D are not shown)
SCHEME_NAME = {'A': 'quartiles', 'B': 'quintiles', 'C': 'Aqueduct-style thresholds', 'D': 'WRF-style classes'}
CODE = {'water_provision': 'WP', 'quickflow': 'QF', 'runoff_retention': 'RR', 'avoided_erosion': 'SR'}
UNIT = {'water_provision': 'Local recharge (mm yr$^{-1}$)', 'quickflow': 'Quickflow (mm yr$^{-1}$)',
        'runoff_retention': 'Runoff retention index (0–1)',
        'avoided_erosion': 'Avoided erosion (t ha$^{-1}$ yr$^{-1}$)'}
# raw maps (Fig. 3a and S1): one Crameri palette for all services (sequential, low = light, high = dark), centre,
# rounding of the quantile breaks
RAW_PALETTE = 'batlow_r'
# quickflow takes the palette reversed (high = dark becomes high = light): high quickflow is poor runoff regulation,
# so in every panel dark = good provision (low risk) and light = poor provision (high risk)
RAW_STYLE = {'water_provision': (RAW_PALETTE, None, 10), 'quickflow': (RAW_PALETTE.removesuffix('_r'), None, 1),
             'runoff_retention': (RAW_PALETTE, None, 0.01), 'avoided_erosion': (RAW_PALETTE, None, 1)}
SPAIN_FILL = '#dedede'              # Spain under the asset hexagons of Fig. 3, so that the light classes stand out
SECTORS = ['Mining', 'Power production', 'Manufacturing', consts.ANIMAL]    # order of the panels of Fig. 1
# sector names in the chart rows (as in Fig. 1, wrapped to fit the row labels)
SECTOR_ROW = {'Manufacturing': 'Manufacturing', 'Power production': 'Power\nproduction',
              consts.ANIMAL: 'Intensive\nanimal\nproduction', 'Mining': 'Mining', 'ALL': 'All sectors'}
UNITS = ['hex_0.5km', 'hex_1km', 'hex_2km', 'ibat', 'uniform', 'basin_lev7', 'basin_lev6']
UNIT_LABEL = {'hex_0.5km': 'Hexagons 0.5 km', 'hex_1km': 'Hexagons 1 km', 'hex_2km': 'Hexagons 2 km',
              'ibat': 'Sector buffers (IBAT)', 'uniform': 'Hexagons 5 km', 'basin_lev7': 'Basins, level 7',
              'basin_lev6': 'Basins, level 6'}


# =====================================================================================================================
# 2 Journal style, colour maps, map canvas and export (M. Sylla, after M. Kummu and X. Huggins)
# =====================================================================================================================

MM = 1 / 25.4                       # inches per mm
FONT_FAMILY = ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans']
MISSING_COLOR = '#e6e6e6'           # no-data fill
BORDER_COLOR = '#595959'            # outlines (grey35)
BORDER_LW = 0.15                    # pt, hairline outlines
# Journal presets (consts.ARTICLE_JOURNAL): column widths in mm and font sizes in pt. Check the current author
# guidelines before submission.
JOURNALS = {
    'nature':  {'widths': {'single': 89, 'onehalf': 120, 'double': 183},
                'font': 7, 'font_small': 6, 'font_label': 8, 'max_height': 247},
    'science': {'widths': {'single': 57, 'double': 121, 'triple': 184},
                'font': 7, 'font_small': 6, 'font_label': 8, 'max_height': 230},
    'pnas':    {'widths': {'single': 87, 'onehalf': 114, 'double': 178},
                'font': 7, 'font_small': 6, 'font_label': 8, 'max_height': 225},
}
DECILES_1_99 = np.r_[0.01, np.arange(0.1, 0.91, 0.1), 0.99]   # quantile levels of the raw maps


def journal():
    return JOURNALS[consts.ARTICLE_JOURNAL]


def set_style():
    """Journal typography and line settings for matplotlib."""
    j = journal()
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': FONT_FAMILY,
        'font.size': j['font'],
        'axes.titlesize': j['font'],
        'axes.labelsize': j['font'],
        'xtick.labelsize': j['font_small'],
        'ytick.labelsize': j['font_small'],
        'legend.fontsize': j['font_small'],
        'axes.linewidth': 0.5,
        'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
        'xtick.major.size': 2, 'ytick.major.size': 2,
        'lines.linewidth': 0.75,
        'pdf.fonttype': 42,             # editable TrueType text in PDF/EPS
        'ps.fonttype': 42,
        'svg.fonttype': 'none',         # text stays text in SVG
        'mathtext.default': 'regular',  # $^{-1}$ in the main font
        'axes.unicode_minus': True,
        'savefig.dpi': consts.ARTICLE_MAP_DPI,
        'figure.dpi': 100,
        'image.interpolation': 'nearest',
        'image.resample': False,
    })


def font_size(kind='font'):
    """Font size (pt) of the journal: 'font', 'font_small' or 'font_label'."""
    return journal()[kind]


def page_width():
    """Double-column width of the journal (mm)."""
    return journal()['widths']['double']


# --- class breaks and colour maps ------------------------------------------------------------------------------------

def weighted_quantile(values, q):
    """Quantiles of the finite values."""
    v = np.asarray(values, dtype=float).ravel()
    return np.quantile(v[np.isfinite(v)], np.atleast_1d(np.asarray(q, dtype=float)))


def quantile_breaks(values, q=DECILES_1_99, accuracy=None):
    """Class breaks at quantiles (1%, deciles, 99% by default, as in Matti Kummu's maps), rounded to ``accuracy``;
    duplicates are dropped. Every class then holds about the same share of the data."""
    br = weighted_quantile(values, q)
    if accuracy is not None:
        br = np.round(br / accuracy) * accuracy
        br = np.round(br, max(0, -int(np.floor(np.log10(accuracy)))))
    br = np.unique(br)
    if len(br) < 3:
        warnings.warn('quantile_breaks: fewer than 2 classes after rounding, use a finer accuracy.')
    return br


def luminance(c):
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


def get_palette(name):
    """Matplotlib colour map: Crameri names (batlow, lajolla, ...; package cmcrameri) or any matplotlib name; a
    trailing '_r' reverses it."""
    base, reverse = name.removesuffix('_r'), name.endswith('_r')
    cm = None
    try:
        import cmcrameri.cm as cmc
        cm = getattr(cmc, base, None)
    except ImportError:
        pass
    if cm is None:
        try:
            cm = mpl.colormaps[base]
        except KeyError:
            fallback = {'batlow': 'viridis', 'lajolla': 'YlOrBr'}.get(base, 'viridis')
            warnings.warn(f"'{base}' not found (install cmcrameri); using '{fallback}'.")
            cm = mpl.colormaps[fallback]
    return cm.reversed() if reverse else cm


def class_cmap(palette, breaks, center=None, data=None):
    """Classed (stepped) colour map and norm for the breaks; values outside the breaks take the end colours.

    Args:
        palette: Palette name (``get_palette``).
        breaks: Class edges.
        center: For diverging palettes: the value at the palette midpoint.
        data: Values of the map; sets whether the legend needs end triangles (only where data fall outside the breaks).
    """
    breaks = np.asarray(breaks, dtype=float)
    cm = get_palette(palette)
    mids = (breaks[:-1] + breaks[1:]) / 2
    if center is None:
        pos = np.linspace(0, 1, len(mids))
    else:
        m = max(abs(breaks[0] - center), abs(breaks[-1] - center))
        pos = 0.5 + (mids - center) / (2 * m)
    trim = [0.0, 1.0]                   # near-white ends of sequential palettes are cut, so no class vanishes
    if center is None:
        if luminance(cm(0.0)) > 0.9:
            trim[0] = 0.12
        if luminance(cm(1.0)) > 0.9:
            trim[1] = 0.88
    cols = cm(trim[0] + pos * (trim[1] - trim[0]))
    cmap = ListedColormap(cols)
    cmap.set_under(cols[0])
    cmap.set_over(cols[-1])
    cmap.set_bad(MISSING_COLOR)
    norm = BoundaryNorm(breaks, cmap.N)
    if data is not None:
        v = np.asarray(data, dtype=float)
        v = v[np.isfinite(v)]
        lo, hi = v.min() < breaks[0], v.max() > breaks[-1]
        norm._mm_extend = {(True, True): 'both', (True, False): 'min', (False, True): 'max'}.get((lo, hi), 'neither')
    return cmap, norm


def categorical_cmap(colors, start=0):
    """Colour map for integer classes start, start + 1, ... (e.g. risk score 0-5)."""
    cmap = ListedColormap(colors)
    cmap.set_bad(MISSING_COLOR)
    return cmap, BoundaryNorm(np.arange(start - 0.5, start + len(colors) + 0.5, 1), cmap.N)


def risk_colors():
    """Score -> colour (0-5, light = low), sampled from Crameri lajolla (colour-blind safe, prints well in grey)."""
    cm = get_palette('lajolla')
    if luminance(cm(0.0)) < luminance(cm(1.0)):         # score 0 is the lightest colour
        cm = cm.reversed()
    return dict(enumerate(mpl.colors.to_hex(c) for c in cm(np.linspace(0.08, 0.92, 6))))


# --- map canvas and layers -------------------------------------------------------------------------------------------

def extent_of(gdf, pad=0.01):
    """(xmin, xmax, ymin, ymax) of a GeoDataFrame, padded by a share of its larger side. All panels of a figure use
    the same extent, so that they align."""
    x0, y0, x1, y1 = gdf.total_bounds
    p = pad * max(x1 - x0, y1 - y0)
    return (x0 - p, x1 + p, y0 - p, y1 + p)


def map_canvas(extent, width_mm):
    """Figure whose axes fill the canvas exactly, at the aspect ratio of the extent: no margins, so the pixel size is
    the same at every run (safe for linking)."""
    x0, x1, y0, y1 = extent
    height_mm = width_mm * (y1 - y0) / (x1 - x0)
    fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect('equal', adjustable='box')
    ax.set_axis_off()
    fig._mm_size = (width_mm, height_mm)
    fig._mm_extent = tuple(extent)
    return fig, ax


def restore_extent(ax):
    """geopandas and imshow may change the limits; keep the extent of the canvas."""
    x0, x1, y0, y1 = ax.figure._mm_extent
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_axis_off()


def plot_polygons(ax, gdf, column, cmap, norm, linewidth=0.0, zorder=1):
    """Choropleth or hexagon map; NaN in the missing colour."""
    has = gdf[column].notna()
    if (~has).any():
        gdf[~has].plot(ax=ax, color=MISSING_COLOR, edgecolor='none', linewidth=0, zorder=zorder)
    if has.any():
        gdf[has].plot(ax=ax, column=column, cmap=cmap, norm=norm, edgecolor='none' if linewidth == 0 else 'face',
                      linewidth=linewidth, zorder=zorder + 0.1)
    restore_extent(ax)


def plot_outline(ax, gdf, color=BORDER_COLOR, linewidth=BORDER_LW, zorder=5):
    """Boundaries as hairlines on top."""
    gdf.boundary.plot(ax=ax, color=color, linewidth=linewidth, zorder=zorder)
    restore_extent(ax)


def plot_raster(ax, arr, extent, cmap, norm, zorder=1):
    """Raster layer; NaN cells are transparent."""
    cm = cmap.copy()
    cm.set_bad((0, 0, 0, 0))
    ax.imshow(np.ma.masked_invalid(arr), extent=extent, cmap=cm, norm=norm, origin='upper', interpolation='nearest',
              zorder=zorder, rasterized=True)
    restore_extent(ax)


def add_scalebar(ax, length_km, loc=(0.05, 0.05), height_frac=0.008):
    """Scale bar for a projected map in metres; loc is the lower left corner in axes fraction."""
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    L = length_km * 1000
    bx, by = x0 + loc[0] * (x1 - x0), y0 + loc[1] * (y1 - y0)
    h = height_frac * (y1 - y0)
    ax.add_patch(Rectangle((bx, by), L, h, facecolor='black', edgecolor='none', zorder=20))
    ax.text(bx + L / 2, by + h * 1.8, f'{length_km:g} km', ha='center', va='bottom',
            fontsize=font_size('font_small'), color='black', zorder=20)


# --- export: map panels, legends, manifest ---------------------------------------------------------------------------

def manifest(out, kind, name, paths, size_mm, dpi):
    """Add or replace one file in ``manifest.csv`` (its size in mm, for the artboards)."""
    f = out.root / 'manifest.csv'
    rows = []
    if f.exists():
        with open(f, newline='') as fh:
            rows = [r for r in csv.DictReader(fh) if not (r['kind'] == kind and r['name'] == name)]
    rows.append({'kind': kind, 'name': name, 'files': ';'.join(str(p) for p in paths),
                 'width_mm': f'{size_mm[0]:.1f}', 'height_mm': f'{size_mm[1]:.1f}', 'dpi': dpi,
                 'updated': datetime.datetime.now().isoformat(timespec='seconds')})
    rows.sort(key=lambda r: (r['kind'], r['name']))
    with open(f, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def save_map(out, fig, name):
    """Save a legend-free map panel to maps/<name>.png (transparent, at exactly the canvas size, so linked files keep
    their dimensions between runs) and close it.

    Returns:
        Path of the PNG.
    """
    dpi = consts.ARTICLE_MAP_DPI
    path = out.maps / f'{name}.png'
    fig.savefig(path, dpi=dpi, transparent=True, pad_inches=0, facecolor='none')
    manifest(out, 'map', name, [path], fig._mm_size, dpi)
    plt.close(fig)
    return path


def fmt_number(fmt, x):
    """Number with a true minus sign (U+2212), as journals want."""
    return fmt.format(0.0 if abs(x) < 1e-12 else x).replace('-', '−')


def colour_bar(fig, rect, cmap, norm, fmt, bar_width_mm):
    """Horizontal colour bar with labels at the class edges; every n-th edge so that the labels do not overlap."""
    fs = font_size('font_small')
    cax = fig.add_axes(rect)
    extend = getattr(norm, '_mm_extend', 'both' if isinstance(norm, BoundaryNorm) else 'neither')
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal', extend=extend,
                      extendfrac=0.04, drawedges=False, spacing='uniform')   # equal width for uneven classes
    cb.outline.set_linewidth(0)
    cb.ax.tick_params(length=1.5, width=0.4, pad=1.2, labelsize=fs)
    br = norm.boundaries
    label_mm = max(len(fmt_number(fmt, b)) for b in br) * 0.55 * fs * 0.3528 + 1.0   # character about 0.55 em
    every = max(1, int(np.ceil(label_mm / (bar_width_mm / max(len(br) - 1, 1)))))
    hit = np.where(np.isclose(br, 0.0))[0]                  # anchored at 0 if 0 is an edge
    ticks = br[(np.arange(len(br)) - (hit[0] if len(hit) else 0)) % every == 0]
    cb.set_ticks(ticks)
    cb.set_ticklabels([fmt_number(fmt, x) for x in ticks])
    cb.ax.minorticks_off()


def save_legend_fig(out, fig, name, size):
    """Save a legend to legends/legend_<name>.svg and .png and close it.

    Returns:
        Path of the PNG.
    """
    out.legends.mkdir(exist_ok=True)
    paths = [out.legends / f'legend_{name}.{ext}' for ext in LEGEND_FORMATS]
    for p in paths:
        fig.savefig(p, dpi=LEGEND_DPI, transparent=True, pad_inches=0)
    manifest(out, 'legend', name, paths, size, LEGEND_DPI)
    plt.close(fig)
    return paths[-1]


def save_legend(out, cmap, norm, name, title, width_mm, fmt='{:g}'):
    """Stand-alone colour-bar legend of a classed map."""
    height_mm = 11 if title else 7
    fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
    bar_y, bar_h = (0.38, 0.22) if title else (0.55, 0.32)
    colour_bar(fig, [0.04, bar_y, 0.92, bar_h], cmap, norm, fmt, width_mm * 0.92)
    if title:
        fig.text(0.04, 0.97, title, ha='left', va='top', fontsize=font_size('font'))
    return save_legend_fig(out, fig, name, (width_mm, height_mm))


def save_class_legend(out, colors, labels, name, title, width_mm, height_mm, missing_label=None):
    """Legend of a categorical map (risk classes, shares of GVA): a row of equal swatches, a label under each."""
    if missing_label:
        colors, labels = list(colors) + [MISSING_COLOR], list(labels) + [missing_label]
    n = len(colors)
    fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
    ax = fig.add_axes([0.02, 0, 0.96, 1])
    ax.set_xlim(0, n)
    ax.set_ylim(0, height_mm)
    ax.set_axis_off()
    y = height_mm - (5 if title else 1.5) - 2.6
    for k, (c, lab) in enumerate(zip(colors, labels)):
        ax.add_patch(Rectangle((k + 0.06, y), 0.88, 2.4, facecolor=c, edgecolor='none'))
        ax.text(k + 0.5, y - 0.6, str(lab), ha='center', va='top', fontsize=font_size('font_small'))
    if title:
        ax.text(0, height_mm - 0.5, title, ha='left', va='top', fontsize=font_size('font'))
    return save_legend_fig(out, fig, name, (width_mm, height_mm))


# =====================================================================================================================
# 3 Layout, map layers and assembly of the figures
# =====================================================================================================================

class Out:
    """Output folders of step 07 in a run folder."""

    def __init__(self, run_dir):
        self.run = run_dir
        self.root = run_dir / SUB
        self.maps = self.root / 'maps'
        self.legends = self.root / 'legends'
        self.charts = self.root / 'charts'
        self.rc = run_dir / 'risk_classes'
        self.sens = self.rc / 'sensitivity'
        for folder in (self.root, self.maps, self.charts):
            folder.mkdir(parents=True, exist_ok=True)


def service_titles(width_mm, fontsize=None, bold=False):
    """Service names for panels of this width: the full names if all four fit, else all without the brackets."""
    size = fontsize or font_size('font')
    em = 0.55 if bold else 0.5                      # mean character width of Arial, in em
    fits = all(len(name) * em * size * 0.3528 <= width_mm for name in SERVICE_NAME.values())
    return dict(SERVICE_NAME) if fits else {k: name.split(' (')[0] for k, name in SERVICE_NAME.items()}


def panel_width(n=4, left=0.0):
    """Width (mm) of one of n map panels side by side on the double-column page."""
    return (page_width() - left - (n - 1) * GAP) / n


class Layers:
    """Map layers in ``consts.WORK_CRS`` (EPSG:3035, equal area): provinces, outline of Spain, neighbours, extent."""

    def __init__(self):
        self.provinces = utils.load_provinces()
        self.spain = self.provinces.dissolve()[['geometry']]
        self.extent = extent_of(self.provinces, pad=0.015)
        x0, x1, y0, y1 = self.extent
        self.aspect = (y1 - y0) / (x1 - x0)
        self.neighbours = None
        if consts.NE_COUNTRIES_SHP and consts.NE_COUNTRIES_SHP.exists():
            world = gpd.read_file(consts.NE_COUNTRIES_SHP).to_crs(consts.WORK_CRS)
            world = world[world['NAME'] != 'Spain']
            self.neighbours = gpd.clip(world, shapely_box(x0, y0, x1, y1))

    def canvas(self, width_mm):
        """Legend-free map canvas with the neighbours drawn underneath."""
        fig, ax = map_canvas(self.extent, width_mm=width_mm)
        if self.neighbours is not None:
            self.neighbours.plot(ax=ax, color=NEIGHBOUR, edgecolor='none', zorder=0)
        return fig, ax

    def finish(self, ax, scalebar=False):
        """Outline of Spain on top (hairline) and an optional 200 km scale bar."""
        plot_outline(ax, self.spain, linewidth=0.3, zorder=8)
        if scalebar:
            add_scalebar(ax, 200, loc=(0.66, 0.05))


HIGH_RISK_TEXT = f'high risk (score ≥ {consts.HIGH_RISK_MIN}: high or extremely high)'


def scheme_pcts(scheme_key):
    """Percentile edges of a scheme (the first list for a scheme with one list per service) and its first score."""
    pcts = consts.CLASS_SCHEMES[scheme_key]['pcts']
    return (pcts if isinstance(pcts, list) else next(iter(pcts.values()))), consts.CLASS_SCHEMES[scheme_key]['first_score']


def top_class(scheme_key):
    """Highest class of a scheme from its percentiles (score 4 for quartiles and Aqueduct-style); the special class (5,
    water deficit) is drawn in this colour on the risk maps, as it covers too few units to be seen."""
    pcts, first = scheme_pcts(scheme_key)
    return first + len(pcts)


def class_label(s, scheme_key, inline=False):
    """Score, Aqueduct class name and percentile range of the landscapes (best -> worst): '3 High\\n40–80%', or
    '3 High (40–80%)' with inline."""
    if s == consts.SPECIAL_SCORE:
        return f'{s} {consts.RISK_NAMES[s]}'
    pcts, first = scheme_pcts(scheme_key)
    k = s - first
    rng = f'<{pcts[0]}%' if k == 0 else f'>{pcts[-1]}%' if k == len(pcts) else f'{pcts[k - 1]}–{pcts[k]}%'
    return f'{s} {consts.RISK_NAMES[s]} ({rng})' if inline else f'{s} {consts.RISK_NAMES[s]}\n{rng}'


def risk_legend(out, name, scores, scheme_key, title):
    """Class legend of the risk scores present on the maps: score, Aqueduct class name and percentile range."""
    colors = risk_colors()
    labels = [class_label(s, scheme_key) for s in scores]
    return save_class_legend(out, [colors[s] for s in scores], labels, name, title=title, width_mm=24 * len(scores),
                             height_mm=15)


def hex_raster(cx, cy, values, apothem):
    """Flat-topped hexagons (centres in EPSG:3035) as a raster of 1 x 2 cells per hexagon (crisp at any size).

    Returns:
        Tuple (array with NaN outside the hexagons, extent (xmin, xmax, ymin, ymax)).
    """
    dx = np.sqrt(3) * apothem          # column spacing of the hexagon grid
    x0, y0 = cx.min(), cy.min()
    cols = np.rint((cx - x0) / dx).astype(int)
    rows = np.rint((cy - y0) / apothem).astype(int)     # odd columns are shifted by one apothem
    k = rows.max() + 2
    arr = np.full((k, cols.max() + 1), np.nan)
    for r in (rows, rows + 1):                          # cell r covers [y0 + (r-1)a, y0 + ra]
        arr[(k - 1) - r, cols] = values
    extent = (x0 - dx / 2, x0 - dx / 2 + arr.shape[1] * dx, y0 - apothem, y0 + (k - 1) * apothem)
    return arr, extent


def landscape_scores(out, key, km, scheme_key):
    """Landscape hexagons of step 05 with their score, from the class edges of 05a."""
    svc = risk.risk_services(out.run)[key]
    land = pd.read_csv(out.rc / 'landscape_hexagons' / f'{key}_landscape_{km}km.csv')
    edges = pd.read_csv(out.rc / 'landscape_hexagons' / 'class_edges.csv')
    special = risk.is_special(land['deficit_frac'].values, svc)
    land['score'] = risk.score(risk.badness(land['mean'].values, svc), special,
                               risk.edges_of(edges, key, scheme_key, km),
                               consts.CLASS_SCHEMES[scheme_key]['first_score'])
    return land


def plot_scores(ax, arr, extent, scores_present):
    colors = risk_colors()
    cmap, norm = categorical_cmap([colors[s] for s in range(6)], start=0)
    plot_raster(ax, arr, extent, cmap, norm, zorder=2)
    scores_present.update(int(s) for s in np.unique(arr[np.isfinite(arr)]))


def assemble(out, name, height_mm, items, texts, lines=()):
    """Place PNG files at their true size on a page of the double-column width and add letters and titles.

    Args:
        out: ``Out``.
        name: File name without extension (e.g. 'FigS1').
        height_mm: Page height.
        items: [(png path, x mm, y mm from the top, width mm), ...].
        texts: [(text, x mm, y mm from the top, dict of matplotlib text options), ...].
        lines: [((x0, y0), (x1, y1)), ...] in mm from the top left: hairlines on top (frames, ticks).
    """
    W, H = page_width(), height_mm
    fig = plt.figure(figsize=(W * MM, H * MM))
    for path, x, y, w in items:
        img = plt.imread(path)
        h = w * img.shape[0] / img.shape[1]
        ax = fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
        ax.imshow(img, interpolation='antialiased', resample=True)
        ax.set_axis_off()
    for text, x, y, kw in texts:
        fig.text(x / W, 1 - y / H, text, **{'va': 'top', 'ha': 'left', **kw})
    for (xa, ya), (xb, yb) in lines:
        fig.add_artist(Line2D([xa / W, xb / W], [1 - ya / H, 1 - yb / H], transform=fig.transFigure, color=INK,
                              linewidth=0.5, solid_capstyle='projecting'))
    path = out.root / f'{name}.png'
    fig.savefig(path, dpi=consts.ARTICLE_MAP_DPI, facecolor='white')
    plt.close(fig)
    manifest(out, 'figure', name, [path], (W, H), consts.ARTICLE_MAP_DPI)
    print(f'  Saved: {path.name}')


def letter(k, x, y, title=None):
    """Panel letter (8 pt bold) and an optional title (7 pt) at (x, y) mm."""
    out = [(chr(97 + k), x, y, {'fontsize': font_size('font_label'), 'fontweight': 'bold'})]
    if title:
        out.append((title, x + 3.2, y + 0.4, {'fontsize': font_size('font')}))
    return out


def legend_height(path, width_mm):
    img = plt.imread(path)
    return width_mm * img.shape[0] / img.shape[1]


def save_chart(out, fig, name, figure_name):
    """Save a complete chart to charts/ and copy it as the assembled figure."""
    path = out.charts / f'{name}.png'
    fig.savefig(path, dpi=CHART_DPI, facecolor='white')
    size = tuple(np.array(fig.get_size_inches()) / MM)
    plt.close(fig)
    manifest(out, 'chart', name, [path], size, CHART_DPI)
    shutil.copyfile(path, out.root / f'{figure_name}.png')
    manifest(out, 'figure', figure_name, [out.root / f'{figure_name}.png'], size, CHART_DPI)
    print(f'  Saved: {figure_name}.png (charts/{path.name})')


def style_axes(ax, left=False):
    for side in ('top', 'right') + (() if left else ('left',)):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis='y', length=0)


# =====================================================================================================================
# 4 Main text
# =====================================================================================================================

def analysed_assets(out):
    """One row per analysed asset (with GVA and valid pixels in at least one service): sector and location."""
    a = pd.read_csv(out.rc / 'asset_scores' / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv',
                    usecols=['service', 'scheme', 'asset_id', 'sector', 'point_x', 'point_y', 'asset_gva',
                             'asset_emp', 'asset_cap'])
    a = a[a['scheme'] == consts.ARTICLE_HEX_SCHEME]
    return a.drop_duplicates('asset_id')


# ---------------------------------------------------------------------------------------------------------------------
# Fig. 1: the assets used in the analysis, the four sectors in four map panels (2 x 2) and a table underneath, in the
# house style of the Spain asset maps (adapted from ``Plot_assets_4sectors_new.py``, FinBio / Bank of Spain project;
# Natural Earth read from ``consts.NE_COUNTRIES_SHP``). Web Mercator, unlike the other figures.
#
#      a  Mining                b  Power production
#     +----------------------+----------------------+
#     |                      |                      |
#     +----------------------+----------------------+
#      c  Manufacturing         d  Intensive animal production
#     +----------------------+----------------------+
#     |                      |                      |
#     +----------------------+----------------------+
#      Sector | Assets | GVA (EUR bn) | Employment | Net capital stock (EUR bn)    <- one row per sector + all
#
# All four sectors are drawn as points; Manufacturing at the zone centroids used in the analysis.
# ---------------------------------------------------------------------------------------------------------------------

FIG1_COLORS = {'Mining': '#000000', 'Power production': '#e03a3a', 'Manufacturing': '#1f5fbf',
               consts.ANIMAL: '#f1b614'}
FIG1_PT_SIZE = {'Mining': 4, 'Power production': 2, 'Manufacturing': 2, consts.ANIMAL: 2}    # points^2
FIG1_PT_ALPHA = 0.7
FIG1_TEXT_PT = 5                    # country names, compass and scale-bar labels
FIG1_OUTLINE_LW = 0.5               # outline of the peninsula
FIG1_NEIGHBOUR_LW = 0.25
FIG1_SEA = '#e6eef3'                # pale blue sea
FIG1_LAND = '#fbfaf7'               # off-white peninsular Spain
FIG1_NEIGHBOUR = '#e8e5dc'          # neighbouring countries + Spanish islands
FIG1_NEIGHBOUR_EDGE = '#888888'
FIG1_SCALE_BAR_PANEL = 3            # 0..3, the panel that carries the scale bar
FIG1_SCALE_BAR_KM = 200
FIG1_COAST_BUFFER_M = 2_000         # peninsular filter (report only), true metres; 0 = strict 10m coastline
FIG1_CRS = 'EPSG:3857'
FIG1_METRIC_CRS = 'EPSG:3035'       # for the coastal buffer (true metres)
FIG1_PAD = 0.03                     # padding around the peninsula extent
FIG1_TABLE_GAP = 3.0                # mm between the maps and the table
FIG1_TABLE_ROW = 3.4                # mm
FIG1_TABLE_HEADER = 7.0             # mm, two-line header
FIG1_TABLE_COLUMNS = [('Sector', 'left'), ('Assets', 'right'), ('GVA\n(EUR bn)', 'right'),
                      ('Employment', 'right'), ('Net capital stock\n(EUR bn)', 'right')]
FIG1_TABLE_X = [0.0, 0.47, 0.64, 0.81, 0.985]   # right edge (left for the sector) of each column, share of the width
FIG1_SWATCH = 1.6                   # mm, colour key of the sector, left of its name


def fig1_boundaries():
    """Peninsula (largest polygon of Spain: no islands, Ceuta, Melilla), other Spanish land, neighbours and the map
    extent, in FIG1_CRS; and the buffered peninsula in metres for the peninsular filter."""
    print('  Loading country boundaries (Natural Earth 10m)...')
    world = gpd.read_file(consts.NE_COUNTRIES_SHP)
    spain_parts = (world[world['NAME'] == 'Spain'].to_crs(FIG1_METRIC_CRS)
                   .explode(index_parts=False).reset_index(drop=True))
    idx = spain_parts.area.idxmax()
    peninsula_m = spain_parts.loc[[idx]]
    mask_geom = peninsula_m.geometry.iloc[0]
    if FIG1_COAST_BUFFER_M > 0:
        mask_geom = mask_geom.buffer(FIG1_COAST_BUFFER_M)
    shapely.prepare(mask_geom)

    peninsula = peninsula_m.to_crs(FIG1_CRS)
    px0, py0, px1, py1 = peninsula.total_bounds
    padx, pady = (px1 - px0) * FIG1_PAD, (py1 - py0) * FIG1_PAD
    extent = (px0 - padx, py0 - pady, px1 + padx, py1 + pady)
    view = gpd.GeoDataFrame(geometry=[shapely_box(*extent)], crs=FIG1_CRS)
    world_p = world.to_crs(FIG1_CRS)
    neighbours = gpd.clip(world_p[world_p['NAME'].isin(['Portugal', 'France', 'Andorra', 'Morocco', 'Algeria',
                                                        'Gibraltar'])], view)
    other_spain = gpd.clip(spain_parts.drop(index=idx).to_crs(FIG1_CRS), view)
    return {'peninsula': peninsula, 'other_spain': other_spain, 'neighbours': neighbours, 'extent': extent,
            'mask_geom_metric': mask_geom}


def fig1_assets_by_sector(assets, b):
    """GeoDataFrames in FIG1_CRS per sector from a table with sector, point_x, point_y (EPSG:3035). Every analysed
    asset is drawn; the assets outside the buffered peninsula are only reported."""
    out = {}
    for sector in SECTORS:
        d = assets[assets['sector'] == sector]
        g = gpd.GeoDataFrame(d, geometry=gpd.points_from_xy(d['point_x'], d['point_y']),
                             crs=consts.WORK_CRS).to_crs(FIG1_CRS)
        keep = shapely.intersects(g.geometry.to_crs(FIG1_METRIC_CRS).values, b['mask_geom_metric'])
        print(f'  {sector}: {keep.sum():,} peninsular, {int((~keep).sum()):,} dropped '
              f'(islands / Ceuta / Melilla / outside)')
        if not keep.all():
            print(f'    ({int((~keep).sum())} drawn anyway: analysed assets on the coast, outside the '
                  f'generalised 10m outline)')
        out[sector] = g
    return out


def fig1_compass_rose(ax, x, y, size, zorder=9):
    s = size
    dk, lt = '#333333', '#cccccc'
    ax.fill([x, x - s*0.15, x], [y + s, y, y + s*0.15], color=dk, zorder=zorder)
    ax.fill([x, x + s*0.15, x], [y + s, y, y + s*0.15], color=lt, zorder=zorder)
    ax.fill([x, x - s*0.15, x], [y - s, y, y - s*0.15], color=lt, zorder=zorder)
    ax.fill([x, x + s*0.15, x], [y - s, y, y - s*0.15], color=dk, zorder=zorder)
    ax.fill([x + s, x, x + s*0.15], [y, y - s*0.15, y], color=dk, zorder=zorder)
    ax.fill([x + s, x, x + s*0.15], [y, y + s*0.15, y], color=lt, zorder=zorder)
    ax.fill([x - s, x, x - s*0.15], [y, y - s*0.15, y], color=lt, zorder=zorder)
    ax.fill([x - s, x, x - s*0.15], [y, y + s*0.15, y], color=dk, zorder=zorder)
    d, w = s * 0.6, s * 0.08
    for dx, dy in [(1, 1), (-1, 1), (1, -1), (-1, -1)]:
        tip_x = x + dx * d * 0.707
        tip_y = y + dy * d * 0.707
        ax.fill([tip_x, x - dy*w, x], [tip_y, y + dx*w, y], color=dk, alpha=0.5, zorder=zorder-1)
        ax.fill([tip_x, x + dy*w, x], [tip_y, y - dx*w, y], color=lt, alpha=0.7, zorder=zorder-1)
    ax.add_patch(plt.Circle((x, y), s*0.08, color='white', ec='#333333', linewidth=0.4, zorder=zorder+1))
    off = s * 1.25
    for label, lx, ly, color in (('N', x, y + off, '#333333'), ('S', x, y - off, '#666666'),
                                 ('E', x + off, y, '#666666'), ('W', x - off, y, '#666666')):
        ax.text(lx, ly, label, ha='center', va='center', fontsize=FIG1_TEXT_PT, color=color, zorder=zorder+1)


def fig1_scale_bar(ax, extent, centre_x, bar_km=FIG1_SCALE_BAR_KM):
    """Scale bar with true length: Web Mercator units are stretched by 1/cos(latitude), so the drawn length is
    corrected at the bar's latitude."""
    x0, y0, x1, y1 = extent
    map_h = y1 - y0
    bar_y = y0 + map_h * 0.05
    _, lat = Transformer.from_crs(FIG1_CRS, 'EPSG:4326', always_xy=True).transform(centre_x, bar_y)
    bar_len = bar_km * 1000 / np.cos(np.radians(lat))
    bar_x = centre_x - bar_len / 2
    tick_h = map_h * 0.008
    ax.plot([bar_x, bar_x + bar_len], [bar_y, bar_y], color='black', linewidth=1, zorder=8, solid_capstyle='butt')
    for bx in (bar_x, bar_x + bar_len):
        ax.plot([bx, bx], [bar_y, bar_y + tick_h], color='black', linewidth=0.75, zorder=8)
    ax.plot([bar_x + bar_len/2] * 2, [bar_y, bar_y + tick_h*0.6], color='black', linewidth=0.5, zorder=8)
    label_y = bar_y - tick_h * 1.6
    ax.text(bar_x, label_y, '0', ha='center', va='top', fontsize=FIG1_TEXT_PT, zorder=8)
    ax.text(bar_x + bar_len/2, label_y, f'{bar_km // 2}', ha='center', va='top', fontsize=FIG1_TEXT_PT, zorder=8)
    ax.text(bar_x + bar_len, label_y, f'{bar_km} km', ha='left', va='top', fontsize=FIG1_TEXT_PT, zorder=8)


def fig1_panel_base(ax, b):
    """Sea, neighbours (with names), other Spanish land, the peninsula and its outline."""
    x0, y0, x1, y1 = b['extent']
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    # sea background (a patch, so it survives set_axis_off)
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=FIG1_SEA, edgecolor='none', zorder=0))
    b['neighbours'].plot(ax=ax, facecolor=FIG1_NEIGHBOUR, edgecolor=FIG1_NEIGHBOUR_EDGE,
                         linewidth=FIG1_NEIGHBOUR_LW, zorder=2)
    if not b['other_spain'].empty:     # Balearics etc.: context only, no assets
        b['other_spain'].plot(ax=ax, facecolor=FIG1_NEIGHBOUR, edgecolor=FIG1_NEIGHBOUR_EDGE,
                              linewidth=FIG1_NEIGHBOUR_LW, zorder=2)
    b['peninsula'].plot(ax=ax, facecolor=FIG1_LAND, edgecolor='none', zorder=3)
    b['peninsula'].plot(ax=ax, facecolor='none', edgecolor='#333333', linewidth=FIG1_OUTLINE_LW, zorder=5)
    tr = Transformer.from_crs('EPSG:4326', FIG1_CRS, always_xy=True)
    for name, (lon, lat) in {'Portugal': (-8.3, 39.6), 'France': (1.2, 43.75), 'Morocco': (-5.0, 35.4)}.items():
        px, py = tr.transform(lon, lat)
        if x0 < px < x1 and y0 < py < y1:
            ax.text(px, py, name, ha='center', va='center', fontsize=FIG1_TEXT_PT, fontstyle='italic',
                    color='#777777', zorder=7)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect('equal')
    ax.set_axis_off()


def fig1_table_rows(g):
    """One row per sector and one for all sectors: name, colour, count, GVA, employment, capital stock."""
    rows = [(sector, FIG1_COLORS[sector], len(d), d['asset_gva'].sum(), d['asset_emp'].sum(), d['asset_cap'].sum())
            for sector, d in ((s, g[s]) for s in SECTORS)]
    totals = [sum(r[k] for r in rows) for k in range(2, 6)]
    rows.append(('All sectors', None, *totals))
    return rows


def fig1_table(ax, rows, width_mm, height_mm):
    """Booktabs-style table on an axes whose data units are mm from the top left."""
    ax.set_xlim(0, width_mm)
    ax.set_ylim(height_mm, 0)
    ax.set_axis_off()
    fs = font_size('font')
    rule = dict(color=INK, solid_capstyle='butt')
    xs = [f * width_mm for f in FIG1_TABLE_X]
    y = FIG1_TABLE_HEADER
    for (name, align), x in zip(FIG1_TABLE_COLUMNS, xs):
        ax.text(x, y - 0.8, name, ha=align, va='bottom', fontsize=fs, fontweight='bold', multialignment=align,
                color=INK)
    ax.plot([0, width_mm], [0, 0], lw=0.6, **rule)
    ax.plot([0, width_mm], [y, y], lw=0.35, **rule)
    for k, (name, color, n, gva, emp, cap) in enumerate(rows):
        last = k == len(rows) - 1
        if last:
            ax.plot([0, width_mm], [y, y], lw=0.35, **rule)
        yc = y + FIG1_TABLE_ROW / 2
        if color is not None:
            ax.add_patch(Rectangle((0, yc - FIG1_SWATCH / 2), FIG1_SWATCH, FIG1_SWATCH, facecolor=color,
                                   edgecolor='none'))
        cells = [name, f'{n:,}', f'{gva / 1e9:,.1f}', f'{emp:,.0f}', f'{cap / 1e9:,.1f}']
        for (_, align), x, text in zip(FIG1_TABLE_COLUMNS, xs, cells):
            x = x + FIG1_SWATCH + 1.2 if align == 'left' else x
            ax.text(x, yc, text, ha=align, va='center', fontsize=fs, fontweight='bold' if last else 'normal',
                    color=INK)
        y += FIG1_TABLE_ROW
    ax.plot([0, width_mm], [y, y], lw=0.6, **rule)


def fig1(out):
    """Assets used in the analysis: 2 x 2 maps (one per sector) and the table of the sectors underneath, at the
    double-column width."""
    b = fig1_boundaries()
    g = fig1_assets_by_sector(analysed_assets(out), b)
    x0, y0, x1, y1 = b['extent']
    w, h = x1 - x0, y1 - y0
    W = page_width()
    pw = (W - GAP) / 2
    ph = pw * h / w
    rows = fig1_table_rows(g)
    table_h = FIG1_TABLE_HEADER + FIG1_TABLE_ROW * len(rows) + 0.5
    table_top = 2 * (TITLE_H + ph) + FIG1_TABLE_GAP
    H = table_top + table_h

    def box(x, y, bw, bh):          # mm from the top left -> figure fraction
        return [x / W, 1 - (y + bh) / H, bw / W, bh / H]

    fig = plt.figure(figsize=(W * MM, H * MM))
    for i, sector in enumerate(SECTORS):
        col, row = i % 2, i // 2
        px, py = col * (pw + GAP), row * (TITLE_H + ph)
        ax = fig.add_axes(box(px, py + TITLE_H, pw, ph))
        fig1_panel_base(ax, b)
        gi = g[sector]
        if gi.empty:
            ax.text(0.5, 0.5, 'no data', transform=ax.transAxes, ha='center', va='center',
                    fontsize=font_size('font'), color='#b00', zorder=10)
        else:
            ax.scatter(gi.geometry.x, gi.geometry.y, s=FIG1_PT_SIZE.get(sector, 2), c=FIG1_COLORS[sector],
                       alpha=FIG1_PT_ALPHA, linewidths=0, zorder=6)
        if i == 1:                           # single compass, upper-right map
            fig1_compass_rose(ax, x1 - w * 0.07, y1 - h * 0.10, h * 0.05)
        if i == FIG1_SCALE_BAR_PANEL:
            fig1_scale_bar(ax, b['extent'], x1 - w * 0.19)
        fig.text(px / W, 1 - (py + 0.5) / H, chr(97 + i), fontsize=font_size('font_label'), fontweight='bold',
                 va='top', color=INK)
        fig.text((px + 3.2) / W, 1 - (py + 0.9) / H, sector, fontsize=font_size('font'), va='top', color=INK)
    fig1_table(fig.add_axes(box(0, table_top, W, table_h)), rows, W, table_h)
    path = out.root / 'Fig1.png'
    fig.savefig(path, dpi=consts.ARTICLE_MAP_DPI, facecolor='white')
    plt.close(fig)
    manifest(out, 'figure', 'Fig1', [path], (W, H), consts.ARTICLE_MAP_DPI)
    print(f'  Saved: {path.name}')


# ---------------------------------------------------------------------------------------------------------------------
# Fig. 2: provinces and sectors at high risk
# ---------------------------------------------------------------------------------------------------------------------

FIG2_BINS = [0, 10, 25, 50, 75, 90, 100]     # % of provincial GVA at high risk, shared by the maps of Fig. 2
FIG2_PALETTE = 'lajolla_r'                   # shares of GVA (Fig. 2): Crameri lajolla, as the risk classes


def services_at_high_risk(out):
    """Per asset scored for all four services (5 km asset hexagons, main scheme): sector, province, GVA and the number
    of services at high risk (score >= HIGH_RISK_MIN), 0-4."""
    score = f'score_{consts.MAIN_SCHEME}'
    a = pd.read_csv(out.rc / 'asset_scores' / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv',
                    usecols=['service', 'scheme', 'asset_id', 'sector', 'province', 'asset_gva', score])
    a = a[a['scheme'] == consts.ARTICLE_HEX_SCHEME]
    s = a.pivot_table(index='asset_id', columns='service', values=score)[SERVICES].dropna()
    g = a.drop_duplicates('asset_id').set_index('asset_id').loc[s.index, ['sector', 'province', 'asset_gva']]
    g['n_high'] = (s >= consts.HIGH_RISK_MIN).sum(axis=1).astype(int)
    return g


def compound_shares(g):
    """Share (%) of the assets and of the GVA of a group with all four services at high risk."""
    all4 = g['n_high'] == len(SERVICES)
    return 100 * all4.mean(), 100 * g.loc[all4, 'asset_gva'].sum() / g['asset_gva'].sum()


def province_maps(out, layers, pw):
    """Map panels of the share of provincial GVA at high risk: first all four services at once (compound risk), then
    one per service; one shared colour scale and legend.

    Returns:
        ([png, ...] in column order, legend png, national share of the GVA at compound risk).
    """
    hs, scheme_key = consts.ARTICLE_HEX_SCHEME, consts.MAIN_SCHEME
    pv = pd.read_csv(out.rc / 'rollups' / f'province_summary_{consts.SNAPSHOT_YEAR}.csv')
    pv = pv[(pv['hex_scheme'] == hs) & (pv['class_scheme'] == scheme_key)]
    g = services_at_high_risk(out)
    all4 = pd.DataFrame([{'province': p, 'n_assets': len(d), 'share': compound_shares(d)[1]}
                         for p, d in g.groupby('province')])
    cmap, norm = class_cmap(FIG2_PALETTE, FIG2_BINS)
    tables = [('all_four', all4)] + \
             [(key, pv[pv['service'] == key].rename(columns={'high_gva_pct': 'share'})) for key in SERVICES]
    paths, missing = [], False
    for j, (name, t) in enumerate(tables):
        m = layers.provinces.merge(t[['province', 'share', 'n_assets']], on='province', how='left')
        m['value'] = m['share'].where(m['n_assets'].fillna(0) >= consts.MIN_PROV_ASSETS)
        missing |= bool(m['value'].isna().any())
        fig, ax = layers.canvas(pw)
        plot_polygons(ax, m, 'value', cmap, norm, zorder=2)
        plot_outline(ax, layers.provinces, color='white', linewidth=0.2, zorder=6)
        layers.finish(ax, scalebar=(j == len(SERVICES)))
        paths.append(save_map(out, fig, f'fig2a_gva_{name}'))
    colors = [cmap(i) for i in range(len(FIG2_BINS) - 1)]
    labels = [f'{FIG2_BINS[i]}–{FIG2_BINS[i + 1]}%' for i in range(len(FIG2_BINS) - 1)]
    legend = save_class_legend(out, colors, labels, 'fig2_provinces', width_mm=120, height_mm=10,
                               title=f'Share of the GVA at {HIGH_RISK_TEXT}',
                               missing_label=f'< {consts.MIN_PROV_ASSETS} assets' if missing else None)
    return paths, legend, compound_shares(g)[1]


FIG2_LEFT = 22.0                    # mm left of the columns of Fig. 2, for the sector names of the heat map
FIG2_CELL_H = 6.0                   # mm, height of a row of the heat map of Fig. 2b


def fig2(out, layers):
    """Provinces and sectors at high risk, one column for all four services at once (compound risk, left of a dividing
    line) and one per service: a maps of the share of provincial GVA at high risk; b heat map of the share of each
    sector's GVA at high risk, in the colours of the maps."""
    W = page_width()
    n = len(SERVICES) + 1
    pw = (W - FIG2_LEFT - (n - 1) * GAP) / n
    xs = [FIG2_LEFT + j * (pw + GAP) for j in range(n)]
    paths, legend, nat = province_maps(out, layers, pw)
    ph = pw * layers.aspect
    lw = 120

    # b: % of each sector's GVA at high risk, all four services and each service
    sm = pd.read_csv(out.rc / 'rollups' / f'sector_summary_{consts.SNAPSHOT_YEAR}.csv')
    sm = sm[(sm['class_scheme'] == consts.MAIN_SCHEME) & (sm['hex_scheme'] == consts.ARTICLE_HEX_SCHEME)]
    g = services_at_high_risk(out)
    cells = pd.DataFrame(index=SECTORS, columns=['all_four'] + SERVICES, dtype=float)
    for sector in SECTORS:
        cells.loc[sector, 'all_four'] = compound_shares(g[g['sector'] == sector])[1]
        for key in SERVICES:
            r = sm[(sm['sector'] == sector) & (sm['service'] == key)]
            cells.loc[sector, key] = r['high_gva_pct'].iloc[0] if len(r) else np.nan
    cmap, norm = class_cmap(FIG2_PALETTE, FIG2_BINS)

    maps_y = 2 * TITLE_H                               # panel title, then the column titles
    row_b = maps_y + ph + 2
    heat_y = row_b + TITLE_H + 0.5
    heat_h = FIG2_CELL_H * len(SECTORS)
    legend_y = heat_y + heat_h + 2.5
    H = legend_y + legend_height(legend, lw) + 1
    fig = plt.figure(figsize=(W * MM, H * MM))

    def box(x, y, bw, bh):              # mm from the top left -> figure fraction
        return [x / W, 1 - (y + bh) / H, bw / W, bh / H]

    def image(path, x, y, w):
        img = plt.imread(path)
        ax = fig.add_axes(box(x, y, w, w * img.shape[0] / img.shape[1]))
        ax.imshow(img, interpolation='antialiased')
        ax.set_axis_off()

    def text(s, x, y, **kw):
        fig.text(x / W, 1 - y / H, s, **{'va': 'top', 'ha': 'left', 'color': INK, **kw})

    # a: maps
    names = service_titles(pw)
    text('a', 0, 0.3, fontsize=font_size('font_label'), fontweight='bold')
    text('Share of the provincial GVA at high risk', 3.2, 0.7, fontsize=font_size('font'))
    for x, title, p in zip(xs, [f'All four services ({nat:.0f}%)'] + [names[k] for k in SERVICES], paths):
        text(title, x, TITLE_H + 0.7, fontsize=font_size('font'))
        image(p, x, maps_y, pw)

    # b: heat map, one cell per sector and column, in the colour classes of the maps
    text('b', 0, row_b + 0.3, fontsize=font_size('font_label'), fontweight='bold')
    text("Share of each sector's GVA at high risk", 3.2, row_b + 0.7, fontsize=font_size('font'))
    ax = fig.add_axes(box(0, heat_y, W, heat_h))
    ax.set_xlim(0, W)
    ax.set_ylim(heat_h, 0)
    ax.set_axis_off()
    fs = font_size('font_small')
    for i, sector in enumerate(SECTORS):
        y0 = i * FIG2_CELL_H
        ax.text(FIG2_LEFT - 1.5, y0 + FIG2_CELL_H / 2, SECTOR_ROW[sector].replace('\n', ' ')
                if sector != consts.ANIMAL else 'Intensive animal\nproduction', ha='right', va='center', fontsize=fs,
                linespacing=1.0, color=INK)
        for x, col in zip(xs, cells.columns):
            v = cells.loc[sector, col]
            if not np.isfinite(v):
                continue
            ax.add_patch(plt.Rectangle((x, y0 + 0.3), pw, FIG2_CELL_H - 0.6, facecolor=cmap(norm(v)),
                                       edgecolor='none'))
            ax.text(x + pw / 2, y0 + FIG2_CELL_H / 2, f'{v:.0f}%', ha='center', va='center', fontsize=fs,
                    color='white' if v >= FIG2_BINS[3] else INK)

    # line between the compound column and the service columns, through both panels
    x_line = (xs[1] - GAP / 2) / W
    fig.add_artist(Line2D([x_line, x_line], [1 - TITLE_H / H, 1 - (heat_y + heat_h) / H],
                          transform=fig.transFigure, color=SOFT, linewidth=0.5))
    image(legend, FIG2_LEFT + (W - FIG2_LEFT - lw) / 2, legend_y, lw)
    save_chart(out, fig, 'fig2_provinces_and_sectors', 'Fig2')


# ---------------------------------------------------------------------------------------------------------------------
# Fig. 3: the assets in their landscapes (a value around each asset, b its risk class, c the distributions)
# ---------------------------------------------------------------------------------------------------------------------

FIG3_ROW_GAP = 3.0                  # mm between the rows of Fig. 3
FIG3_HIST_H = 24.0                  # mm, height of the histograms of Fig. 3c


def read_plot_raster(path, extent, target_px=1200):
    """Raster averaged down to about target_px across the map extent (native EPSG:3035)."""
    with rasterio.open(path) as src:
        factor = max(1, int(np.ceil((extent[1] - extent[0]) / src.res[0] / target_px)))
        h, w = src.height // factor, src.width // factor
        arr = src.read(1, out_shape=(h, w), resampling=Resampling.average, masked=True)
        arr = arr.astype('float64').filled(np.nan)
        b = src.bounds
    return arr, (b.left, b.left + w * factor * src.res[0], b.top - h * factor * src.res[1], b.top)


def raw_classes(services, key, layers):
    """Raster of one service for the map and its classes (quantiles of the raster: 1%, deciles, 99%), shared by
    Fig. S1 (pixels) and Fig. 3a (asset hexagons) so that both use the same colours for the same values.

    Returns:
        (array, extent, cmap, norm, number format of the legend).
    """
    arr, extent = read_plot_raster(services[key]['raster'], layers.extent)
    palette, center, accuracy = RAW_STYLE[key]
    values = arr[np.isfinite(arr)]
    breaks = quantile_breaks(values, accuracy=accuracy)
    if center is not None and not np.isclose(breaks, center).any():
        breaks = np.sort(np.r_[breaks, center])
    cmap, norm = class_cmap(palette, breaks, center=center, data=values)
    return arr, extent, cmap, norm, '{:.2f}' if accuracy < 1 else '{:g}'


def raw_panels(out, layers, pw, name, draw, scalebar=True):
    """Four map panels (one per service) in the classes of the raw rasters, each with its colour legend.

    Args:
        out: ``Out``.
        layers: ``Layers``.
        pw: Panel width (mm).
        name: Function (panel index, service) -> file name of the panel and its legend.
        draw: Function (ax, key, arr, extent, cmap, norm) drawing the data of one service on a map canvas.
        scalebar: Scale bar on the last panel.

    Returns:
        [(map png, legend png)] per service.
    """
    services = risk.risk_services(out.run)
    panels = []
    for j, key in enumerate(SERVICES):
        arr, extent, cmap, norm, fmt = raw_classes(services, key, layers)
        fig, ax = layers.canvas(pw)
        draw(ax, key, arr, extent, cmap, norm)
        layers.finish(ax, scalebar=scalebar and j == 3)
        stem = name(j, key)
        legend = save_legend(out, cmap, norm, stem, title=UNIT[key], width_mm=pw, fmt=fmt)
        panels.append((save_map(out, fig, stem), legend))
    return panels


def hex_polygons(cx, cy, apothem):
    """Flat-sided hexagons around the centres (EPSG:3035), as in step 02 (``make_hexagon``)."""
    radius = np.asarray(apothem, dtype=float) * 2 / np.sqrt(3)
    angles = np.radians(60 * np.arange(7))
    xs = np.asarray(cx)[:, None] + radius[:, None] * np.cos(angles)
    ys = np.asarray(cy)[:, None] + radius[:, None] * np.sin(angles)
    return shapely.polygons(np.stack([xs, ys], axis=-1))


def asset_hexagons(out):
    """Asset hexagons of the main-text scheme (5 km) with the mean of each service and the score of the main
    class scheme, from the asset scores of step 05."""
    score = f'score_{consts.MAIN_SCHEME}'
    a = pd.read_csv(out.rc / 'asset_scores' / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv',
                    usecols=['service', 'scheme', 'apothem_km', 'value', score, 'asset_gva', 'point_x', 'point_y'])
    a = a[(a['scheme'] == consts.ARTICLE_HEX_SCHEME) & a['value'].notna()].rename(columns={score: 'score'})
    return a


def hex_layer(d, column):
    """GeoDataFrame of asset hexagons (in the row order of d, so later rows are drawn on top)."""
    return gpd.GeoDataFrame(d[[column]], crs=consts.WORK_CRS,
                            geometry=hex_polygons(d['point_x'], d['point_y'], d['apothem_km'] * 1000))


def asset_value_panels(out, layers, pw, a):
    """Fig. 3a: mean of each service in the asset hexagons, in the classes and colours of Fig. S1; where hexagons
    overlap, the riskier value is drawn on top."""
    services = risk.risk_services(out.run)

    def draw(ax, key, arr, extent, cmap, norm):
        d = a[a['service'] == key].copy()
        d['bad'] = risk.badness(d['value'].values, services[key])
        layers.spain.plot(ax=ax, color=SPAIN_FILL, edgecolor='none', zorder=1)
        plot_polygons(ax, hex_layer(d.sort_values('bad'), 'value'), 'value', cmap, norm, linewidth=0, zorder=2)
    return raw_panels(out, layers, pw, lambda j, key: f'fig3a_{key}', draw, scalebar=False)


def asset_risk_panels(out, layers, pw, a):
    """Fig. 3c: risk class of the asset hexagons (main scheme); higher classes drawn on top, score 5 (water deficit)
    in the colour of the top class.

    Returns:
        ([map png per service], legend png, number of classes in the legend).
    """
    scheme_key = consts.MAIN_SCHEME
    top = top_class(scheme_key)
    colors = risk_colors()
    cmap, norm = categorical_cmap([colors[s] for s in range(6)], start=0)
    paths, present = [], set()
    for j, key in enumerate(SERVICES):
        d = a[a['service'] == key].copy()
        d['score'] = np.minimum(d['score'], top)
        present.update(int(s) for s in d['score'].unique())
        fig, ax = layers.canvas(pw)
        layers.spain.plot(ax=ax, color=SPAIN_FILL, edgecolor='none', zorder=1)
        plot_polygons(ax, hex_layer(d.sort_values('score'), 'score'), 'score', cmap, norm, linewidth=0, zorder=2)
        layers.finish(ax, scalebar=(j == 3))
        paths.append(save_map(out, fig, f'fig3c_{key}'))
    legend = risk_legend(out, 'fig3c_risk', sorted(present), scheme_key,
                         f"Risk class ({SCHEME_NAME[scheme_key]}; percentile of Spain's 5 km landscapes)")
    return paths, legend, len(present)


def distributions(axes, out, a):
    """Fig. 3b: distribution of the 5 km landscape means and of the asset hexagons (GVA-weighted), with the class
    edges of the main scheme and the high-risk range; one axes per service.

    Returns:
        Legend handles.
    """
    scheme_key, km = consts.MAIN_SCHEME, 5
    high_edge = consts.HIGH_RISK_MIN - scheme_pcts(scheme_key)[1] - 1     # class edge where high risk starts
    edges = pd.read_csv(out.rc / 'landscape_hexagons' / 'class_edges.csv')
    services = risk.risk_services(out.run)
    colors = risk_colors()
    fs = font_size('font_small')
    for ax, key in zip(axes, SERVICES):
        land = pd.read_csv(out.rc / 'landscape_hexagons' / f'{key}_landscape_{km}km.csv')['mean'].values
        aa = a[a['service'] == key]
        root = key in ('quickflow', 'avoided_erosion')         # square-root axis for the skewed indicators
        f = np.sqrt if root else (lambda v: v)
        lo, hi = np.percentile(np.r_[land, aa['value']], [0.5, 98])
        bins = np.linspace(f(max(lo, 0)) if root else lo, f(hi), 50)
        ax.hist(f(land), bins=bins, density=True, color='#cfcfcf', zorder=1)
        ax.hist(f(aa['value'].values), bins=bins, density=True, weights=aa['asset_gva'].values, histtype='step',
                color=colors[4], linewidth=0.9, zorder=3)
        e = edges[(edges['service'] == key) & (edges['scheme'] == scheme_key) & np.isclose(edges['grid_km'], km)]
        e = e.sort_values('k')['edge_value'].values
        for v in e:
            ax.axvline(f(v), color=INK, linewidth=0.4, linestyle=(0, (2, 1.5)), zorder=2)
        edge = f(e[high_edge])                                  # start of the high-risk range
        if services[key]['higher_is_better']:
            ax.axvspan(bins[0], edge, color=colors[4], alpha=0.12, zorder=0)
        else:
            ax.axvspan(edge, bins[-1], color=colors[4], alpha=0.12, zorder=0)
        ax.set_xlim(bins[0], bins[-1])
        ax.set_yticks([])
        style_axes(ax)
        ax.tick_params(axis='x', labelsize=fs)
        if root:
            ticks = np.array([0, 10, 25, 50, 100, 200, 400, 800])
            ticks = ticks[f(ticks) <= bins[-1]]
            ax.set_xticks(f(ticks))
            ax.set_xticklabels([str(t) for t in ticks])
        ax.set_xlabel(UNIT[key] + (', √ axis' if root else ''), fontsize=fs, labelpad=1.5)
    return [Patch(facecolor='#cfcfcf', label=f'{km} km landscapes of peninsular Spain'),
            Line2D([], [], color=colors[4], linewidth=0.9, label=f'asset hexagons ({km} km), GVA-weighted'),
            Line2D([], [], color=INK, linewidth=0.5, linestyle=(0, (2, 1.5)),
                   label=f'class edges ({SCHEME_NAME[scheme_key]})'),
            Patch(facecolor=colors[4], alpha=0.25, label='high or extremely high risk')]


def fig3(out, layers):
    """The assets in their landscapes, one column per service: a mean of the service in each asset hexagon (classes
    of Fig. S1), b the asset hexagons in the distribution of Spain's landscapes, c risk class of each asset hexagon."""
    W = page_width()
    pw = panel_width()
    ph = pw * layers.aspect
    a = asset_hexagons(out)
    values = asset_value_panels(out, layers, pw, a)
    risks, risk_leg, n_classes = asset_risk_panels(out, layers, pw, a)
    xs = [j * (pw + GAP) for j in range(4)]
    lw = 24 * n_classes

    # vertical layout (mm from the top): a values, b distributions, c risk classes
    y_names = 0.0
    y_a = TITLE_H                                       # title of row a
    maps_a = y_a + TITLE_H
    leg_a = maps_a + ph + 1
    y_b = leg_a + max(legend_height(lg, pw) for _, lg in values) + FIG3_ROW_GAP
    hist_top = y_b + TITLE_H + 1
    leg_b = hist_top + FIG3_HIST_H + 8.5                # below the tick labels and axis titles
    y_c = leg_b + 4 + FIG3_ROW_GAP
    maps_c = y_c + TITLE_H
    leg_c = maps_c + ph + 1
    H = leg_c + legend_height(risk_leg, lw) + 1
    fig = plt.figure(figsize=(W * MM, H * MM))

    def box(x, y, bw, bh):              # mm from the top left -> figure fraction
        return [x / W, 1 - (y + bh) / H, bw / W, bh / H]

    def image(path, x, y, w):
        img = plt.imread(path)
        ax = fig.add_axes(box(x, y, w, w * img.shape[0] / img.shape[1]))
        ax.imshow(img, interpolation='antialiased')
        ax.set_axis_off()

    def text(s, x, y, **kw):
        fig.text(x / W, 1 - y / H, s, **{'va': 'top', 'ha': 'left', 'color': INK, **kw})

    def row_title(k, y, title):
        text(chr(97 + k), 0, y + 0.3, fontsize=font_size('font_label'), fontweight='bold')
        text(title, 3.2, y + 0.7, fontsize=font_size('font'))

    names = service_titles(pw)
    for x, key in zip(xs, SERVICES):
        text(names[key], x, y_names + 0.7, fontsize=font_size('font'))
    row_title(0, y_a, 'Ecosystem service provision around the assets (mean of the 5 km asset hexagon)')
    for x, (m, lg) in zip(xs, values):
        image(m, x, maps_a, pw)
        image(lg, x, leg_a, pw)
    row_title(1, y_b, "The assets in the distribution of Spain's 5 km landscapes")
    axes = [fig.add_axes(box(x, hist_top, pw, FIG3_HIST_H)) for x in xs]
    handles = distributions(axes, out, a)
    fig.legend(handles=handles, loc='upper center', ncol=4, frameon=False, bbox_to_anchor=(0.5, 1 - leg_b / H),
               borderaxespad=0)
    row_title(2, y_c, "Risk class of the assets (asset hexagon ranked against Spain's 5 km landscapes)")
    for x, m in zip(xs, risks):
        image(m, x, maps_c, pw)
    image(risk_leg, (W - lw) / 2, leg_c, lw)
    save_chart(out, fig, 'fig3_assets_in_their_landscapes', 'Fig3')


# =====================================================================================================================
# 5 Supplementary
# =====================================================================================================================

def figS1(out, layers):
    """The four InVEST services (raw values), classed at quantiles (1%, deciles, 99%)."""
    pw = panel_width()
    ph = pw * layers.aspect

    def draw(ax, key, arr, extent, cmap, norm):
        plot_raster(ax, arr, extent, cmap, norm, zorder=2)
    items, texts = [], []
    for j, (key, (m, lg)) in enumerate(zip(SERVICES, raw_panels(out, layers, pw,
                                                                lambda j, key: f'figS1{chr(97 + j)}_{key}', draw))):
        x = j * (pw + GAP)
        items += [(m, x, TITLE_H, pw), (lg, x, TITLE_H + ph + 1, pw)]
        texts += letter(j, x, 0.5, service_titles(pw - 3.2)[key])
    assemble(out, 'FigS1', TITLE_H + ph + 1 + 12, items, texts)


# ---------------------------------------------------------------------------------------------------------------------
# Fig. S2.1: risk classes of three spatial units. Fig. S2.2: share of assets at high and at extremely high risk across
# spatial units and class schemes
# ---------------------------------------------------------------------------------------------------------------------

# class schemes of the charts of Fig. S2.2: quartiles grey, quintiles open, the main scheme (Aqueduct-style) black
S2_SCHEMES = {'A': ('o', '#8c8c8c', '#8c8c8c', 'Quartile classes'),
              'B': ('s', 'white', '#595959', 'Quintile classes'),
              'C': ('D', INK, INK, 'Aqueduct-style thresholds')}
S2_OFFSET = dict(zip(S2_SCHEMES, (-0.18, 0.0, 0.18)))         # vertical offset of the markers within a row
S2_MAP_LEFT = 24.0                  # mm left of the map columns of Fig. S2.1, for the row labels
S2_LEFT = 30.0                      # mm left of the chart columns of Fig. S2.2, for the spatial units
S2_ROW_GAP = 1.5                    # mm between the map rows
S2_CHART_ROW = 4.6                  # mm per spatial unit in the charts
S2_CHART_TRIM = 2.5                 # mm the chart panels are narrower than the columns (room for the '100' labels)


def unit_maps(out, layers, pw, stem):
    """Risk class maps of the main scheme: 5 km landscape hexagons (step 05), 1 km hexagons and HydroBASINS level 7
    (step 06), one column per service. Score 5 (water deficit) is merged into the top class.

    Returns:
        (rows [(label, [png per service])], legend png, number of classes in the legend).
    """
    import step_06_sensitivity as sens
    land_dir = out.sens / 'landscape_hexagons'
    hex_unit, basin_unit, scheme_key, km = 'hex_1km', 'basin_lev7', consts.MAIN_SCHEME, 5
    top = top_class(scheme_key)
    colors = risk_colors()
    cmap, norm = categorical_cmap([colors[s] for s in range(6)], start=0)
    basins = sens.load_basins(consts.SENSITIVITY_UNITS[basin_unit])
    rows = [(f'Hexagons {km} km', []), ('Hexagons 1 km', []), ('Basins, level 7', [])]
    present = set()
    for j, key in enumerate(SERVICES):
        land = landscape_scores(out, key, km, scheme_key)
        arr, extent = hex_raster(land['cx'].values, land['cy'].values, np.minimum(land['score'].values, top),
                                 km * 1000)
        fig, ax = layers.canvas(pw)
        plot_scores(ax, arr, extent, present)
        layers.finish(ax)
        rows[0][1].append(save_map(out, fig, f'{stem}{chr(97 + j)}_hex_{km}km_{key}'))
        land = pd.read_csv(land_dir / f'{key}_{hex_unit}.csv')
        arr, extent = hex_raster(land['cx'].values, land['cy'].values,
                                 np.minimum(land[f'score_{scheme_key}'].values, top),
                                 consts.SENSITIVITY_UNITS[hex_unit]['apothem_m'])
        fig, ax = layers.canvas(pw)
        plot_scores(ax, arr, extent, present)
        layers.finish(ax)
        rows[1][1].append(save_map(out, fig, f'{stem}{chr(101 + j)}_{hex_unit}_{key}'))
        b = pd.read_csv(land_dir / f'{key}_{basin_unit}.csv')
        layer = gpd.clip(basins.merge(b[['basin_id', f'score_{scheme_key}']], on='basin_id', how='inner'),
                         layers.spain)
        layer['score'] = np.minimum(layer[f'score_{scheme_key}'], top)
        present.update(int(s) for s in layer['score'].unique())
        fig, ax = layers.canvas(pw)
        plot_polygons(ax, layer, 'score', cmap, norm, zorder=2)
        plot_outline(ax, layer, color='white', linewidth=0.1, zorder=6)
        layers.finish(ax, scalebar=(j == 3))
        rows[2][1].append(save_map(out, fig, f'{stem}{chr(105 + j)}_{basin_unit}_{key}'))
    legend = risk_legend(out, f'{stem}_risk', sorted(present), scheme_key,
                         f"Risk class ({SCHEME_NAME[scheme_key]}; percentile of Spain's landscapes of the same unit)")
    return rows, legend, len(present)


def figS2_1(out, layers):
    """Risk class maps of the main scheme for three spatial units (rows a-c: 5 km and 1 km landscape hexagons,
    HydroBASINS level 7), one column per service."""
    if not (out.sens / 'landscape_hexagons').exists():
        print('  FigS2_1 skipped: no results of step 06')
        return
    W = page_width()
    pw = (W - S2_MAP_LEFT - 3 * GAP) / 4
    ph = pw * layers.aspect
    rows, legend, n_classes = unit_maps(out, layers, pw, 'figS2_1')
    xs = [S2_MAP_LEFT + j * (pw + GAP) for j in range(4)]
    names = service_titles(pw)
    items, texts = [], []
    for x, key in zip(xs, SERVICES):
        texts.append((names[key], x, 0.9, {'fontsize': font_size('font')}))
    for r, (label, paths) in enumerate(rows):
        y = TITLE_H + r * (ph + S2_ROW_GAP)
        items += [(p, x, y, pw) for x, p in zip(xs, paths)]
        texts += [(chr(97 + r), 0, y + 0.5, {'fontsize': font_size('font_label'), 'fontweight': 'bold'}),
                  (label, 3.2, y + 0.9, {'fontsize': font_size('font')})]
    lw = 24 * n_classes
    legend_y = TITLE_H + len(rows) * ph + (len(rows) - 1) * S2_ROW_GAP + 1.5
    items.append((legend, S2_MAP_LEFT + (W - S2_MAP_LEFT - lw) / 2, legend_y, lw))
    assemble(out, 'FigS2_1', legend_y + legend_height(legend, lw) + 1, items, texts)


def unit_shares(out, min_score):
    """Share of all assets (%) with a score >= min_score, per service, spatial unit and class scheme, for the asset
    hexagons of step 05 (uniform, IBAT) and the units of step 06."""
    main = pd.read_csv(out.rc / 'rollups' / f'sector_by_score_{consts.SNAPSHOT_YEAR}.csv')
    sens = pd.read_csv(out.sens / 'rollups' / f'sector_by_score_{consts.SNAPSHOT_YEAR}.csv')
    d = pd.concat([main.rename(columns={'hex_scheme': 'unit'}), sens], ignore_index=True)
    d = d[(d['sector'] == 'ALL') & (d['score'] >= min_score)]
    return d.groupby(['service', 'unit', 'class_scheme'], as_index=False)['n_pct'].sum().rename(columns={'n_pct': 'pct'})


def unit_dots(ax, d, units, key):
    """Share of the assets per spatial unit (rows) and class scheme (markers), one service."""
    dd = d[d['service'] == key]
    for i, u in enumerate(units):
        r = dd[dd['unit'] == u].set_index('class_scheme')
        values = [r.loc[k, 'pct'] for k in S2_SCHEMES if k in r.index]
        if values:
            ax.plot([min(values), max(values)], [i, i], color='#d9d9d9', linewidth=1.0, zorder=1)
        for k, (marker, face, edge, _) in S2_SCHEMES.items():
            if k in r.index:
                ax.scatter(r.loc[k, 'pct'], i + S2_OFFSET[k], s=11, marker=marker, facecolor=face,
                           edgecolor=edge, linewidth=0.5, zorder=3)
    if consts.ARTICLE_HEX_SCHEME in units:
        i = units.index(consts.ARTICLE_HEX_SCHEME)
        ax.axhspan(i - 0.5, i + 0.5, color='#f2f2f2', zorder=0, linewidth=0)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 50, 100])
    ax.set_xticks([25, 75], minor=True)
    ax.tick_params(axis='x', which='minor', length=0)
    ax.grid(axis='x', which='both', color='#ececec', linewidth=0.4, zorder=0)
    style_axes(ax)


def figS2_2(out, layers):
    """Share of the assets at high risk (a: score >= HIGH_RISK_MIN, high or extremely high) and at extremely high risk
    (b: the top class) across spatial units and class schemes, one column per service."""
    if not (out.sens / 'rollups' / f'sector_by_score_{consts.SNAPSHOT_YEAR}.csv').exists():
        print('  FigS2_2 skipped: no results of step 06')
        return
    top = top_class(consts.MAIN_SCHEME)
    rows = []
    for min_score, title, axis in (
            (consts.HIGH_RISK_MIN, 'High or extremely high risk', 'high or extremely high risk'),
            (top, 'Extremely high risk', 'extremely high risk')):
        expected = ', '.join(
            f"{SCHEME_NAME[k]} {100 - scheme_pcts(k)[0][min_score - scheme_pcts(k)[1] - 1]}%" for k in ('C', 'A', 'B'))
        rows.append((unit_shares(out, min_score),
                     f'{title} (score ≥ {min_score}; share of the landscapes: {expected})' if min_score < top else
                     f'{title} (score {min_score}, the top class; share of the landscapes: {expected})',
                     f'% of assets at {axis}'))
    units = [u for u in UNITS if u in set(rows[0][0]['unit'])]
    W = page_width()
    pw = (W - S2_LEFT - 3 * GAP) / 4
    chart_h = S2_CHART_ROW * len(units)
    row_h = TITLE_H + 1 + chart_h + 10                  # title, chart, tick labels and axis title
    H = TITLE_H + len(rows) * row_h + 6
    fig = plt.figure(figsize=(W * MM, H * MM))

    def box(x, y, bw, bh):              # mm from the top left -> figure fraction
        return [x / W, 1 - (y + bh) / H, bw / W, bh / H]

    def text(s, x, y, **kw):
        fig.text(x / W, 1 - y / H, s, **{'va': 'top', 'ha': 'left', 'color': INK, **kw})

    names = service_titles(pw)
    xs = [S2_LEFT + j * (pw + GAP) for j in range(4)]
    for x, key in zip(xs, SERVICES):
        text(names[key], x, 0.9, fontsize=font_size('font'))
    mid = (S2_LEFT + W) / 2
    for r, (d, title, axis) in enumerate(rows):
        y = TITLE_H + r * row_h
        text(chr(97 + r), 0, y + 0.3, fontsize=font_size('font_label'), fontweight='bold')
        text(title, 3.2, y + 0.7, fontsize=font_size('font'))
        top_y = y + TITLE_H + 1
        axes = []
        for j, key in enumerate(SERVICES):
            ax = fig.add_axes(box(xs[j], top_y, pw - S2_CHART_TRIM, chart_h), sharey=axes[0] if axes else None)
            unit_dots(ax, d, units, key)
            if j == 0:
                ax.set_yticks(range(len(units)))
                ax.set_yticklabels([UNIT_LABEL[u] for u in units])
                ax.invert_yaxis()
                for label, u in zip(ax.get_yticklabels(), units):
                    if u == consts.ARTICLE_HEX_SCHEME:
                        label.set_fontweight('bold')
            else:
                ax.tick_params(axis='y', labelleft=False)
            axes.append(ax)
        fig.text(mid / W, 1 - (top_y + chart_h + 6.5) / H, axis, ha='center', va='center')
    handles = [Line2D([], [], marker=m, linestyle='', markerfacecolor=f, markeredgecolor=e, markeredgewidth=0.6,
                      markersize=4, label=t) for m, f, e, t in S2_SCHEMES.values()]
    fig.legend(handles=handles, loc='lower center', ncol=len(handles), frameon=False,
               bbox_to_anchor=(mid / W, 0.0), borderaxespad=0.2)
    save_chart(out, fig, 'figS2_2_assets_at_risk_by_spatial_unit', 'FigS2_2')


# ---------------------------------------------------------------------------------------------------------------------
# Fig. S3: a zoom on a group of assets, and how the spatial unit changes their risk class
#
#                     Hexagons 5 km (main)   Hexagons 1 km     Basins, level 6
#      a  <service>  +-----------------+  +-----------------+  +-----------------+
#                    |  land cover +   |  |  land cover +   |  |                 |
#                    +-----------------+  +-----------------+  +-----------------+
#      b  <service>  +-----------------+  +-----------------+  +-----------------+
#      [locator]     |  hexagons       |  |  hexagons       |  |  basins         |
#                    +-----------------+  +-----------------+  +-----------------+
#                          legend: risk classes, sectors
# ---------------------------------------------------------------------------------------------------------------------

# Window: the Cinco Villas plain around Sadaba, Biota and Ejea de los Caballeros (Zaragoza), the Arba and Riguel valleys
# of the Bardenas irrigation district: semi-arid (about 400 mm a year), inland flat land (UFRM, behind runoff
# retention, uses no terrain), two sectors and two level-6 basins. Both services drop below the high-risk line from the
# asset hexagons to the basins (13 -> 7 assets each), and none rises, as in Spain overall (Fig. S2.2). Cordoba cannot
# show this: none of its assets drops in water provision under basins.
S3_WINDOW = (3_375_000, 2_185_000, 30_000)   # x0, y0 (EPSG:3035) and side (m) of the window: its assets are shown
S3_SECTORS = ['Manufacturing', 'Power production']       # sectors shown (the two of the window)
S3_PAD = 6_000                      # m around the window, so that the 5 km hexagons of its assets fit
S3_SERVICES = ['water_provision', 'runoff_retention']    # rows a and b
S3_UNITS = [(consts.ARTICLE_HEX_SCHEME, 'Hexagons 5 km (main)'), ('basin_lev6', 'Basins, level 6')]
S3_LEFT = 29.0                      # mm left of the map columns, for the row labels, latitudes and the locator map
S3_LOCATOR_W = 20.0                 # mm, locator map of the window
S3_MARKER = {'Manufacturing': 's', 'Power production': 'o', 'Mining': '^', consts.ANIMAL: 'D'}
S3_CLASSES = [0, 1, 2, 3, 4]        # risk classes in the legend (all of the scheme; colours of ``risk_colors``)
# land cover under the hexagons: the CLC+ Backbone classes of ``consts.LULC_2023`` grouped into four land types, more
# transparent than the (opaque) hexagons; no legend. CLC+ has no cropland or orchard class: olive groves and orchards
# are woody broadleaved evergreen, so the woody group takes an olive tone instead of the forest greens of CLC+. The
# other groups take the CLC+ colour of the class in brackets.
S3_LAND_GROUPS = [([1], 1),                         # sealed (CLC+ red)
                  ([2, 3, 4, 5], '#8f9a4a'),        # woody: forest, orchards, olive groves, shrubs (olive)
                  ([6, 7, 8, 9], 7),                # herbaceous and sparse: cropland, grassland (CLC+ pale yellow)
                  ([10, 11], 10)]                   # water (CLC+ blue)
S3_LAND_COVER_ALPHA = 0.3
S3_BASIN_FRAME_LW = 3.0             # pt, white frame of the basin panels (half of it falls inside the panel)
S3_LAND_COVER_PX = 1000             # pixels across the window (about 40 m; mode resampling of the 10 m raster)
S3_GRATICULE_STEP = 0.1             # degrees between the longitude and latitude ticks of the hexagon panels
S3_TICK = 0.8                       # mm, length of those ticks (outside the panel frame)


def zoom_assets(out):
    """Assets in the window of Fig. S3, with the score of the main scheme per service and spatial unit (5 km asset
    hexagons of step 05; 1 km hexagons and basins of step 06). Only assets scored for every service in every unit.

    Returns:
        DataFrame, one row per asset, service and unit: asset_id, sector, province, point_x, point_y, service, unit,
        unit_id (basin id, or -1 for hexagons), apothem_m (hexagons), score (5 = water deficit merged into the top class).
    """
    x0, y0, side = S3_WINDOW
    score = f'score_{consts.MAIN_SCHEME}'
    cols = ['service', 'asset_id', 'sector', 'province', 'point_x', 'point_y', score]
    m = pd.read_csv(out.rc / 'asset_scores' / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv',
                    usecols=cols + ['scheme', 'apothem_km'])
    m = m[m['scheme'] == consts.ARTICLE_HEX_SCHEME].rename(columns={'scheme': 'unit'})
    m['apothem_m'] = m.pop('apothem_km') * 1000
    m['unit_id'] = -1
    s = pd.read_csv(out.sens / 'asset_scores' / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv',
                    usecols=cols + ['unit', 'unit_id'])
    s = s[s['unit'].isin([u for u, _ in S3_UNITS])].copy()
    s['apothem_m'] = s['unit'].map(lambda u: consts.SENSITIVITY_UNITS[u].get('apothem_m', np.nan))
    s['unit_id'] = s['unit_id'].fillna(-1).astype('int64')
    d = pd.concat([m, s], ignore_index=True)
    d = d[d['point_x'].between(x0, x0 + side) & d['point_y'].between(y0, y0 + side) & d['sector'].isin(S3_SECTORS)]
    d = d.dropna(subset=[score])
    n = d.groupby('asset_id').size()
    d = d[d['asset_id'].isin(n[n == len(SERVICES) * len(S3_UNITS)].index)].rename(columns={score: 'score'})
    d['score'] = np.minimum(d['score'], top_class(consts.MAIN_SCHEME)).astype(int)
    return d


def zoom_land_cover(extent):
    """Land cover of the window as an RGBA image: the land types of ``S3_LAND_GROUPS`` (colours of the raster's
    colour table, i.e. the CLC+ Backbone legend, or a hex colour), at ``S3_LAND_COVER_ALPHA``; other values
    transparent."""
    x0, x1, y0, y1 = extent
    with rasterio.open(consts.LULC_2023) as src:
        win = rasterio.windows.from_bounds(x0, y0, x1, y1, transform=src.transform)
        ny = round(S3_LAND_COVER_PX * (y1 - y0) / (x1 - x0))
        lc = src.read(1, window=win, out_shape=(ny, S3_LAND_COVER_PX), resampling=Resampling.mode, boundless=True,
                      fill_value=src.nodata)
        table = src.colormap(1)
    rgba = np.zeros(lc.shape + (4,))
    for classes, colour in S3_LAND_GROUPS:
        rgb = np.array(table[colour][:3]) / 255 if isinstance(colour, int) else mpl.colors.to_rgb(colour)
        rgba[np.isin(lc, classes)] = [*rgb, S3_LAND_COVER_ALPHA]
    return rgba


def graticule_ticks(extent, step=S3_GRATICULE_STEP):
    """Where the meridians cross the bottom edge and the parallels the left edge of a projected map, every ``step``
    degrees (the map is in EPSG:3035, so they cross at uneven spacing).

    Returns:
        (longitudes, latitudes): lists of (fraction of the edge, label); longitudes from the left, latitudes from
        the top.
    """
    x0, x1, y0, y1 = extent
    to_ll = Transformer.from_crs(consts.WORK_CRS, 'EPSG:4326', always_xy=True)
    to_xy = Transformer.from_crs('EPSG:4326', consts.WORK_CRS, always_xy=True)
    lon, lat = to_ll.transform([x0, x1, x0, x1], [y0, y0, y1, y1])
    bottom, left = shapely.LineString([(x0, y0), (x1, y0)]), shapely.LineString([(x0, y0), (x0, y1)])
    t = np.linspace(0, 1, 200)

    def crossings(values, edge, meridian):
        ticks = []
        for v in values:
            lons = np.full(200, v) if meridian else min(lon) - 0.1 + (max(lon) - min(lon) + 0.2) * t
            lats = min(lat) - 0.1 + (max(lat) - min(lat) + 0.2) * t if meridian else np.full(200, v)
            p = shapely.LineString(np.column_stack(to_xy.transform(lons, lats))).intersection(edge)
            if p.geom_type == 'Point':
                frac = (p.x - x0) / (x1 - x0) if meridian else (y1 - p.y) / (y1 - y0)
                ticks.append((frac, f"{abs(v):.1f}°{('W' if v < 0 else 'E') if meridian else ('S' if v < 0 else 'N')}"))
        return ticks

    def every(lo, hi):
        return np.arange(np.ceil(lo / step), np.floor(hi / step) + 1) * step

    return crossings(every(min(lon), max(lon)), bottom, True), crossings(every(min(lat), max(lat)), left, False)


def zoom_panel(out, layers, pw, extent, d, unit, cmap, norm, basins, name, land_cover=None, scalebar=False):
    """One map of Fig. S3: the unit of each asset (its hexagon, or the basin it lies in) in the colour of its risk
    class, higher classes drawn on top, over the land cover (hexagon panels), and the assets as markers in the sector
    colours of Fig. 1. Basin panels get a white frame."""
    column = 'score'
    fig, ax = map_canvas(extent, pw)
    x0, x1, y0, y1 = extent
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=FIG1_SEA, edgecolor='none', zorder=-1))
    layers.spain.plot(ax=ax, color=SPAIN_FILL if land_cover is None else 'white', edgecolor='none', zorder=0)
    if land_cover is not None:
        ax.imshow(land_cover, extent=extent, origin='upper', interpolation='nearest', zorder=1, rasterized=True)
    layers.spain.boundary.plot(ax=ax, color=SOFT, linewidth=0.3, zorder=7)
    inland = layers.provinces.boundary.union_all().difference(layers.spain.boundary.iloc[0].buffer(100))
    gpd.GeoSeries([inland], crs=consts.WORK_CRS).plot(ax=ax, color=SOFT, linewidth=0.4, linestyle=(0, (3, 2)),
                                                      zorder=7)
    restore_extent(ax)
    if unit.startswith('basin'):
        b = basins.merge(d.groupby('unit_id', as_index=False)[column].first(), left_on='basin_id', right_on='unit_id')
        plot_polygons(ax, b, column, cmap, norm, zorder=2)
        plot_outline(ax, basins, color='white', linewidth=0.6, zorder=6)
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor='none', edgecolor='white',
                               linewidth=S3_BASIN_FRAME_LW, zorder=15))
    else:
        h = d.sort_values(column)
        gpd.GeoDataFrame(h[[column]], crs=consts.WORK_CRS,
                         geometry=hex_polygons(h['point_x'], h['point_y'], h['apothem_m'])).plot(
            ax=ax, column=column, cmap=cmap, norm=norm, edgecolor='white', linewidth=0.3, zorder=2)
        restore_extent(ax)
    for sector, g in d.drop_duplicates('asset_id').groupby('sector'):
        ax.scatter(g['point_x'], g['point_y'], s=9, marker=S3_MARKER[sector], facecolor=FIG1_COLORS[sector],
                   edgecolor='white', linewidth=0.4, zorder=10)
    if scalebar:
        add_scalebar(ax, 10, loc=(0.72, 0.05))
    return save_map(out, fig, name)


def zoom_locator(out, layers, extent):
    """Locator map: Spain, the province of the window (darker) and the window (black frame)."""
    x0, x1, y0, y1 = extent
    fig, ax = layers.canvas(S3_LOCATOR_W)
    layers.spain.plot(ax=ax, color=SPAIN_FILL, edgecolor='none', zorder=1)
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    prov = layers.provinces[layers.provinces.contains(shapely.Point(cx, cy))]
    prov.plot(ax=ax, color='#a6a6a6', edgecolor='none', zorder=2)
    plot_outline(ax, layers.provinces, color='white', linewidth=0.2, zorder=3)
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor='none', edgecolor=INK, linewidth=0.6, zorder=9))
    layers.finish(ax)
    return save_map(out, fig, 'figS3_locator'), (prov['province'].iloc[0] if len(prov) else '')


def zoom_sector_legend(out, sectors, width_mm):
    """Key of the asset markers (sectors of the window)."""
    fig = plt.figure(figsize=(width_mm * MM, 5 * MM))
    handles = [Line2D([], [], marker=S3_MARKER[s], linestyle='', markerfacecolor=FIG1_COLORS[s],
                      markeredgecolor='white', markeredgewidth=0.4, markersize=4, label=s) for s in sectors]
    fig.legend(handles=handles, loc='center left', ncol=1, frameon=False, borderaxespad=0, handletextpad=0.3,
               labelspacing=0.3, fontsize=font_size('font_small'))
    return save_legend_fig(out, fig, 'figS3_sectors', (width_mm, 5))


def figS3(out, layers):
    """A zoom on the assets of one window (``S3_WINDOW``) and their risk class under three spatial units (columns: 5 km
    asset hexagons, 1 km asset hexagons, the HydroBASINS level 6 basin of the asset), one row per service of
    ``S3_SERVICES``; land cover under the hexagons. Labels under the maps: assets at high risk out of all assets."""
    if not (out.sens / 'asset_scores').exists():
        print('  FigS3 skipped: no results of step 06')
        return
    import step_06_sensitivity as sens
    scheme_key = consts.MAIN_SCHEME
    d = zoom_assets(out)
    n_assets = d['asset_id'].nunique()

    x0, y0, side = S3_WINDOW
    extent = (x0 - S3_PAD, x0 + side + S3_PAD, y0 - S3_PAD, y0 + side + S3_PAD)
    basins = gpd.clip(sens.load_basins(consts.SENSITIVITY_UNITS['basin_lev6']),
                      shapely_box(extent[0], extent[2], extent[1], extent[3]))
    W, n_cols = page_width(), len(S3_UNITS)
    pw = (W - S3_LEFT - (n_cols - 1) * GAP) / n_cols
    ph = pw * (extent[3] - extent[2]) / (extent[1] - extent[0])
    xs = [S3_LEFT + j * (pw + GAP) for j in range(n_cols)]

    colors, classes = risk_colors(), S3_CLASSES
    cmap, norm = categorical_cmap([colors[s] for s in range(6)], start=0)
    land_cover = zoom_land_cover(extent)

    items, texts, lines, y = [], [], [], TITLE_H
    fs = font_size('font_small')
    names = service_titles(pw)
    lon_ticks, lat_ticks = graticule_ticks(extent)
    for x, (_, label) in zip(xs, S3_UNITS):
        texts.append((label, x, 0.9, {'fontsize': font_size('font')}))
    for r, key in enumerate(S3_SERVICES):
        dr = d[d['service'] == key]
        texts += [(chr(97 + r), 0, y + 0.5, {'fontsize': font_size('font_label'), 'fontweight': 'bold'}),
                  (textwrap.fill(names[key], 12), 3.2, y + 0.9, {'fontsize': font_size('font'), 'linespacing': 1.1})]
        for j, (x, (unit, _)) in enumerate(zip(xs, S3_UNITS)):
            du = dr[dr['unit'] == unit]
            lc = None if unit.startswith('basin') else land_cover
            items.append((zoom_panel(out, layers, pw, extent, du, unit, cmap, norm, basins,
                                     f'figS3{chr(97 + n_cols * r + j)}_{key}_{unit}', land_cover=lc,
                                     scalebar=(j == n_cols - 1 and r == len(S3_SERVICES) - 1)), x, y, pw))
            if lc is not None:          # hexagon panels: frame, and longitudes and latitudes outside it
                lines += [((x, y), (x + pw, y)), ((x + pw, y), (x + pw, y + ph)), ((x + pw, y + ph), (x, y + ph)),
                          ((x, y + ph), (x, y))]
                for frac, label in lon_ticks:
                    lines.append(((x + frac * pw, y + ph), (x + frac * pw, y + ph + S3_TICK)))
                    texts.append((label, x + frac * pw, y + ph + S3_TICK + 0.3, {'fontsize': fs, 'ha': 'center'}))
                for frac, label in lat_ticks:
                    lines.append(((x, y + frac * ph), (x - S3_TICK, y + frac * ph)))
                    texts.append((label, x - S3_TICK - 0.4, y + frac * ph, {'fontsize': fs, 'ha': 'right',
                                                                             'va': 'center'}))
            texts.append((f"{(du['score'] >= consts.HIGH_RISK_MIN).sum()} of {n_assets} assets at high risk",
                          x, y + ph + 4.0, {'fontsize': fs, 'color': SOFT}))
        y += ph + 7.5
    lw, key_w = 24 * len(classes), 34
    legend = save_class_legend(out, [colors[s] for s in classes],
                               [class_label(s, scheme_key) for s in classes], 'figS3_risk',
                               title=f"Risk class ({SCHEME_NAME[scheme_key]}; percentile of Spain's landscapes of the "
                                     f"same unit)", width_mm=lw, height_mm=15)
    key = zoom_sector_legend(out, [s for s in S3_SECTORS if s in set(d['sector'])], key_w)
    items += [(legend, S3_LEFT, y, lw), (key, S3_LEFT + lw + 4, y + 4.5, key_w)]
    y += legend_height(legend, lw) + 2.5
    locator, province = zoom_locator(out, layers, extent)
    loc_h = S3_LOCATOR_W * layers.aspect
    loc_y = y - loc_h - 10
    items.append((locator, 0.5, loc_y, S3_LOCATOR_W))
    map_km = (extent[1] - extent[0]) / 1000
    texts.append((f'{province}\nmaps {map_km:.0f} × {map_km:.0f} km\n{n_assets} assets', 0.5,
                  loc_y + loc_h + 0.8, {'fontsize': fs, 'color': SOFT, 'linespacing': 1.1}))
    assemble(out, 'FigS3', y, items, texts, lines)


# =====================================================================================================================
# 6 Run
# =====================================================================================================================

FIGURES = ['fig1', 'fig2', 'fig3', 'figS1', 'figS2_1', 'figS2_2', 'figS3']


def run(run_dir, figures=None):
    """Write the article figures of a run folder.

    Args:
        run_dir: Run folder with the results of step 05 (and step 06 for Fig. S2.1 and S2.2).
        figures: Names of the figures to write (default all, ``FIGURES``).
    """
    print('=' * 70)
    print('Step 07 figures of the article')
    print('=' * 70)
    out = Out(Path(run_dir))
    set_style()
    layers = Layers()
    calls = {'fig1': lambda: fig1(out), 'fig2': lambda: fig2(out, layers), 'fig3': lambda: fig3(out, layers),
             'figS1': lambda: figS1(out, layers), 'figS2_1': lambda: figS2_1(out, layers),
             'figS2_2': lambda: figS2_2(out, layers), 'figS3': lambda: figS3(out, layers)}
    for name in figures or FIGURES:
        print(f'  {name}')
        calls[name]()
    print(f'Done. Figures in: {out.root}')


if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2:] or None)
