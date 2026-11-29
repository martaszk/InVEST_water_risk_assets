"""Step 01: summary of the national pixel distribution of the raw raster of a service.

One pass over the raster gives the count, minimum, maximum, mean, standard deviation, the negative and zero pixels
and the percentiles ``PERCENTILES`` (estimated from a 5-million-pixel reservoir sample). The summary is reported,
checked by validate.py and gives the national p98 of the avoided erosion map (step 04).

The services are not normalised: the risk classes (step 05) are percentiles of the raw landscape means, and a linear
rescaling of the pixel values does not change the order of the means, so it would not change the classes.

Outputs (``<service>/distribution/``):
    <key>_distribution_summary.csv        statistics and percentiles
"""
import csv

import numpy as np
import rasterio
from rasterio.windows import Window

import consts

ROWS_PER_CHUNK = 256      # rows per block; 256 rows x ~100k columns x 8 bytes is about 200 MB, lower if RAM is tight
SAMPLE_N = 5_000_000      # size of the reservoir sample used for the percentiles
PERCENTILES = (0.1, 1, 2, 5, 10, 25, 50, 75, 90, 95, 98, 99, 99.9)


def windows_for(src, rows=ROWS_PER_CHUNK):
    """Yield horizontal blocks of a raster.

    Args:
        src: Open rasterio dataset.
        rows: Rows per block.

    Returns:
        Generator of ``rasterio.windows.Window``.
    """
    for offset in range(0, src.height, rows):
        yield Window(0, offset, src.width, min(rows, src.height - offset))


def valid_mask(block, nodata):
    """Mark the valid pixels of a block.

    Args:
        block: Array of pixel values.
        nodata: Nodata value of the raster, or None.

    Returns:
        Boolean array, True where the pixel is finite and not nodata.
    """
    mask = np.isfinite(block)
    if nodata is not None and np.isfinite(nodata):
        mask &= ~np.isclose(block, nodata, rtol=0, atol=1e-6)
    return mask


def scan(path):
    """Pass 1: statistics of the valid pixels and a reservoir sample for the percentiles.

    Args:
        path: Raster file.

    Returns:
        Dict with n, min, max, mean, std, n_neg, mean of the negative pixels, n_zero and pcts (percentile -> value).
    """
    with rasterio.open(path) as src:
        nodata = src.nodata
        n = n_neg = n_zero = 0
        vmin, vmax = np.inf, -np.inf
        total = total_sq = neg_sum = 0.0
        rng = np.random.default_rng(0)
        sample = np.empty(SAMPLE_N, dtype='float64')
        seen = 0
        for window in windows_for(src):
            block = src.read(1, window=window).astype('float64')
            values = block[valid_mask(block, nodata)]
            if values.size == 0:
                continue
            n += values.size
            vmin = min(vmin, float(values.min()))
            vmax = max(vmax, float(values.max()))
            total += float(values.sum())
            total_sq += float((values ** 2).sum())
            negative = values < 0
            n_neg += int(negative.sum())
            neg_sum += float(values[negative].sum())
            n_zero += int((values == 0).sum())
            if seen < SAMPLE_N:
                take = min(SAMPLE_N - seen, values.size)
                sample[seen:seen + take] = values[:take]
                seen += take
                values = values[take:]
            if values.size:
                index = rng.integers(0, seen + values.size, size=values.size)
                keep = index < SAMPLE_N
                sample[index[keep]] = values[keep]
                seen += values.size
    if n == 0:
        raise SystemExit('ERROR: raster is entirely nodata (check its nodata value).')
    mean = total / n
    sample = sample[:min(seen, SAMPLE_N)]
    return {'n': n, 'min': vmin, 'max': vmax, 'mean': mean, 'std': max(0.0, total_sq / n - mean ** 2) ** 0.5,
            'n_neg': n_neg, 'mean_neg': neg_sum / n_neg if n_neg else 0.0, 'n_zero': n_zero,
            'pcts': {p: float(np.percentile(sample, p)) for p in PERCENTILES}}


def warnings_for(svc, stats):
    """Print the checks of the raster that are specific to a service.

    Args:
        svc: ``utils.Service``.
        stats: Result of ``scan``.
    """
    if svc.name == 'water_provision' and stats['min'] >= 0:
        print('  !! Global min is NOT negative: no deficit pixels survived. Check the input.')
    if svc.name == 'quickflow':
        if stats['n_neg']:
            print(f"  !! {stats['n_neg']:,} negative pixels: QF should be >= 0. Is this QF.tif?")
        if stats['max'] > 5 * stats['pcts'][99]:
            print(f"  NOTE: max is {stats['max'] / stats['pcts'][99]:.1f}x p99 (long tail).")
    if svc.name == 'runoff_retention' and (stats['n_neg'] or stats['max'] > 1.0 + 1e-6):
        print(f"  !! values outside 0-1 ({stats['n_neg']:,} negative, max {stats['max']:.3f}): the retention INDEX "
              'is 0-1. Is this Runoff_retention_m3.tif or Q_mm.tif?')
    if svc.name == 'avoided_erosion':
        if stats['n_neg']:
            print(f"  !! {stats['n_neg']:,} negative pixels: avoided erosion = RKLS - USLE should be >= 0. Check "
                  'usle_c / usle_p > 1 in the biophysical table.')
        if stats['pcts'][50] < 0.05 and stats['max'] > 0:
            print('  !! median below 0.05: if this raster is in t/PIXEL (InVEST < 3.15), convert to t/ha first '
                  '(x 10,000 / pixel area).')


def run(svc):
    """Summarise the pixel distribution of the raster of one service.

    Args:
        svc: ``utils.Service``.

    Returns:
        Dict with the summary table (metric -> value).
    """
    cfg = svc.cfg
    print('=' * 78)
    print(f'Step 01 pixel distribution - {svc.name} - {consts.EPOCH_LABEL} snapshot')
    print('=' * 78)
    src_path = svc.raster
    if not src_path.exists():
        raise SystemExit(f'ERROR: missing input {src_path}')
    svc.make_dirs('dist_dir')

    with rasterio.open(src_path) as src:
        print(f'Input : {src_path}')
        print(f'  {src.height:,} x {src.width:,}  {src.crs}  pixel {src.res[0]:.2f} m  nodata {src.nodata}')
        if str(src.crs).upper() != consts.WORK_CRS:
            print(f'  !! CRS is not {consts.WORK_CRS}; zonal stats expect it.')
        if src.nodata is None:
            print('  !! no nodata value set: every pixel is treated as valid.')

    print('\nScanning the raw raster...')
    stats = scan(src_path)
    print(f"  n={stats['n']:,}  min={stats['min']:.3f}  max={stats['max']:.3f}  mean={stats['mean']:.3f}  "
          f"std={stats['std']:.3f} ({cfg['unit']})")
    print(f"  negative pixels: {stats['n_neg']:,} ({100.0 * stats['n_neg'] / stats['n']:.2f}%);  "
          f"zeros: {stats['n_zero']:,} ({100.0 * stats['n_zero'] / stats['n']:.2f}%)")
    print('  percentiles: ' + '  '.join(f'p{k}={v:.3f}' for k, v in stats['pcts'].items()))
    warnings_for(svc, stats)

    rows =[('n', stats['n']), ('min', stats['min']), ('max', stats['max']), ('mean', stats['mean']),
            ('std', stats['std']), ('n_neg', stats['n_neg'])]
    if svc.name == 'water_provision':
        rows += [('pct_deficit', 100.0 * stats['n_neg'] / stats['n']), ('mean_deficit_mm', stats['mean_neg']),
                 ('n_zero', stats['n_zero'])]
    else:
        rows += [('n_zero', stats['n_zero']), ('pct_zero', 100.0 * stats['n_zero'] / stats['n'])]
    rows += [(f'p{k}', v) for k, v in stats['pcts'].items()]
    with open(svc.summary_file, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['metric', 'value'])
        writer.writerows(rows)
    print(f'  Summary CSV: {svc.summary_file.name}')
    return dict(rows)
