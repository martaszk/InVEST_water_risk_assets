"""Step 04: map of the raw raster of a service.

The raster is downsampled to about 4000 pixels wide (average of the valid pixels, so nodata never enters) and
reprojected to ``consts.PLOT_CRS`` for plotting. The map of each service (title, colour scale, legend text) is
defined in ``consts.MAPS``.

Outputs (``<service>/maps/``, PNG):
    <stem>_<raw suffix>      raw raster
"""
import matplotlib
import numpy as np
import rasterio
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, PowerNorm, TwoSlopeNorm
from rasterio.warp import Resampling, calculate_default_transform, reproject

import consts
import utils

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

TARGET_WIDTH = 4000
RASTER_ALPHA = 0.9


def load_raster_for_plot(path, target_width=TARGET_WIDTH):
    """Read a raster downsampled and reprojected for plotting.

    Args:
        path: Raster file.
        target_width: Approximate width in pixels.

    Returns:
        Tuple (array with NaN for nodata, bounds (xmin, ymin, xmax, ymax) in ``consts.PLOT_CRS``).
    """
    with rasterio.open(path) as src:
        factor = max(1, int(np.ceil(src.width / target_width)))
        out_width, out_height = max(1, src.width // factor), max(1, src.height // factor)
        print(f'    {src.width:,} x {src.height:,} -> 1/{factor} -> {out_width:,} x {out_height:,}')
        array = src.read(1, out_shape=(1, out_height, out_width), resampling=Resampling.average,
                         masked=True).astype(np.float32).filled(np.nan)     # masked read: nodata stays out of averages
        transform = src.transform * src.transform.scale(src.width / out_width, src.height / out_height)
        crs = src.crs
    array[~np.isfinite(array)] = np.nan
    bounds = rasterio.transform.array_bounds(out_height, out_width, transform)
    dst_transform, dst_width, dst_height = calculate_default_transform(crs, consts.PLOT_CRS, out_width, out_height,
                                                                       *bounds)
    dst = np.full((dst_height, dst_width), np.nan, dtype=np.float32)
    reproject(array, dst, src_transform=transform, src_crs=crs, dst_transform=dst_transform,
              dst_crs=consts.PLOT_CRS, resampling=Resampling.nearest, src_nodata=np.nan, dst_nodata=np.nan)
    return dst, rasterio.transform.array_bounds(dst_height, dst_width, dst_transform)


def save(svc, fig, stem):
    """Save a figure as PNG."""
    path = svc.map_dir / f'{stem}.png'
    fig.savefig(path, dpi=consts.DPI, bbox_inches='tight', facecolor='white')
    print(f'    Saved: {path.name}')
    plt.close(fig)


def make_map(svc, array, bounds, title, cmap_name, norm, cbar_label, note, extend, stem, layers):
    """Draw a map with a colour bar and a note.

    Args:
        svc: ``utils.Service``.
        array: Raster from ``load_raster_for_plot``.
        bounds: Its bounds.
        title: Map title.
        cmap_name: Matplotlib colormap name.
        norm: Colour scale.
        cbar_label: Label of the colour bar.
        note: Text under the colour bar.
        extend: 'both', 'max' or 'neither'.
        stem: File name without extension.
        layers: Result of ``utils.map_layers``.
    """
    spain, neighbours, view_box = layers
    fig, (ax, ax_leg) = plt.subplots(1, 2, figsize=(16, 10), gridspec_kw={'width_ratios': [3, 1]})
    cmap = plt.get_cmap(cmap_name).copy()
    cmap.set_bad('none')
    xmin, ymin, xmax, ymax = bounds
    ax.imshow(np.ma.masked_invalid(array), extent=(xmin, xmax, ymin, ymax), origin='upper', cmap=cmap, norm=norm,
              alpha=RASTER_ALPHA, interpolation='nearest', zorder=3)
    utils.decorate_map(ax, neighbours, spain, view_box)
    ax.set_title(title, fontsize=13, fontweight='bold', pad=12, loc='left')
    ax_leg.set_axis_off()
    box = ax_leg.get_position()
    cax = fig.add_axes([box.x0 + 0.02, box.y0 + box.height * 0.225, 0.035, box.height * 0.55])
    mappable = ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array([])
    colorbar = fig.colorbar(mappable, cax=cax, orientation='vertical', extend=extend)
    colorbar.set_label(cbar_label, fontsize=10, fontweight='bold', labelpad=10)
    colorbar.ax.tick_params(labelsize=9)
    fig.text(box.x0 + 0.07, box.y0 + 0.16, note, fontsize=8, color='#555555', ha='left', va='center')
    save(svc, fig, stem)


def raw_scale(svc, array):
    """Colour scale and the numbers for the note of the raw map.

    Args:
        svc: ``utils.Service``.
        array: Raster from ``load_raster_for_plot``.

    Returns:
        Tuple (norm, dict of tokens {lim}, {hi}, {p98} for the note).
    """
    kind = consts.MAPS[svc.name]['raw']['norm']
    values = array[np.isfinite(array)]
    if kind == 'symmetric':
        limit = float(max(abs(np.percentile(values, 2)), abs(np.percentile(values, 98)))) or 1.0
        return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit), {'{lim}': f'{limit:.0f}'}
    if kind == 'zero_p98':
        upper = float(np.percentile(values, 98)) or 1.0
        return Normalize(0, upper), {'{hi}': f'{upper:.0f}'}
    if kind == 'zero_one':
        return Normalize(0, 1), {}
    p98 = float(svc.summary_values()['p98'])
    return PowerNorm(0.5, vmin=0, vmax=p98 if p98 > 0 else 1.0), {'{p98}': svc.fmt(p98)}


def fill_tokens(text, tokens, unit):
    """Replace the {unit} and scale tokens in a text."""
    text = text.replace('{unit}', unit)
    for token, value in tokens.items():
        text = text.replace(token, value)
    return text


def run(svc):
    """Draw the map of one service.

    Args:
        svc: ``utils.Service``.
    """
    maps = consts.MAPS[svc.name]
    print('=' * 70)
    print(f'Step 04 maps - {svc.name} - {consts.EPOCH_LABEL}')
    print('=' * 70)
    svc.make_dirs('map_dir')
    layers = utils.map_layers()
    unit = svc.cfg['unit']

    print('\n  Raw raster')
    array, bounds = load_raster_for_plot(svc.raster)
    raw = maps['raw']
    norm, tokens = raw_scale(svc, array)
    make_map(svc, array, bounds, f'{raw["title"]} — {consts.EPOCH_LABEL}', raw['cmap'], norm,
             raw['cbar'].replace('{unit}', unit), fill_tokens(raw['note'], tokens, unit), raw['extend'],
             f'{maps["stem"]}_{maps["raw_suffix"]}', layers)
    print(f'\nDone. Maps in: {svc.map_dir}')
