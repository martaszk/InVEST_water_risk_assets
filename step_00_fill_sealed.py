"""Step 00 (avoided erosion only): land-cover correction of the SDR ``avoided_erosion.tif`` before normalisation.

Why:
    - The ESDAC K-factor map has no data on sealed surfaces, so RKLS and avoided erosion are nodata there. Assets in
      cities then have no valid pixels and drop out of the analysis (620 uniform / 1,305 IBAT in the first run,
      mostly Manufacturing).
    - Where K does exist, the biophysical table's usle_c = 0.001 for sealed land gives avoided erosion = RKLS x 0.999:
      sealed land counted as near-fully protected.

What (classes in ``consts``):
    - land cover in ``SEALED_CLASSES``   -> 0       (C x P = 1: no erosion control; holds whatever K is, so SDR does
                                                    not have to be run again)
    - land cover in ``NOT_LAND_CLASSES`` -> nodata  (water, snow, sea buffer, outside area)
    - every other pixel                  -> unchanged
The land cover is read on the avoided-erosion grid (nearest neighbour).

Check printed at the end, per remaining land class: the share of pixels that are nodata ON STREAMS (expected: InVEST
>= 3.14 masks streams in RKLS / USLE / avoided erosion) and the share that are nodata ELSEWHERE (should be about 0;
if not, an input, usually the ESDAC K map, has gaps there: fill it and re-run SDR). The split needs
``consts.STREAM_SDR``.

Input:  ``consts.AE_SDR``, ``consts.LULC_2023``.   Output: the raster of the service (read by steps 01-07).
"""
from pathlib import Path

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from rasterio.windows import Window

import consts

ROWS = 256


def run(svc, out_path=None):
    """Correct the avoided erosion raster for sealed surfaces and non-land.

    Args:
        svc: ``utils.Service``; only 'avoided_erosion' has this step, the others return immediately.
        out_path: Raster to write (default: the raster of the service, in ``consts.RASTER_DIR``).
    """
    if svc.name != 'avoided_erosion':
        return
    out_path = Path(out_path) if out_path else svc.raster
    print('=' * 74)
    print(f'Step 00 land-cover correction of avoided erosion - {consts.EPOCH_LABEL}')
    print('=' * 74)
    for path in (consts.AE_SDR, consts.LULC_2023):
        if not Path(path).exists():
            raise SystemExit(f'ERROR: missing input {path}')
    if out_path.resolve() == Path(consts.AE_SDR).resolve():
        raise SystemExit('ERROR: the output would overwrite the SDR input.')

    sealed, not_land = np.array(consts.SEALED_CLASSES), np.array(consts.NOT_LAND_CLASSES)
    total, hole, hole_stream = {}, {}, {}
    use_stream = consts.STREAM_SDR is not None and Path(consts.STREAM_SDR).exists()
    stream_src = rasterio.open(consts.STREAM_SDR) if use_stream else None
    if use_stream:
        with rasterio.open(consts.AE_SDR) as reference:
            if (stream_src.width, stream_src.height) != (reference.width, reference.height) or \
                    not stream_src.transform.almost_equals(reference.transform):
                raise SystemExit('ERROR: the stream raster is not on the avoided-erosion grid; use the stream.tif '
                                 'from the same SDR workspace.')
    n_stream = n_land = n_seal_fill = n_seal_over = n_not_land = 0

    with rasterio.open(consts.AE_SDR) as src, rasterio.open(consts.LULC_2023) as lulc:
        nodata = src.nodata
        print(f'Avoided erosion: {Path(consts.AE_SDR).name}  {src.width:,} x {src.height:,}  {src.res[0]:.2f} m  '
              f'nodata {nodata}')
        print(f'Land cover     : {Path(consts.LULC_2023).name}  {lulc.res[0]:.2f} m  nodata {lulc.nodata}')
        lulc_nodata = lulc.nodata
        profile = src.profile.copy()
        profile.update(dtype='float32', nodata=consts.NODATA_OUT, count=1, compress='lzw', tiled=True,
                       blockxsize=256, blockysize=256, BIGTIFF='IF_SAFER')
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with WarpedVRT(lulc, crs=src.crs, transform=src.transform, width=src.width, height=src.height,
                       resampling=Resampling.nearest) as vrt, rasterio.open(out_path, 'w', **profile) as dst:
            for offset in range(0, src.height, ROWS):
                window = Window(0, offset, src.width, min(ROWS, src.height - offset))
                values = src.read(1, window=window).astype('float64')
                cover = vrt.read(1, window=window)
                if use_stream:
                    on_stream = stream_src.read(1, window=window, masked=True).filled(0) == 1
                else:
                    on_stream = np.zeros(cover.shape, bool)
                missing = ~np.isfinite(values)
                if nodata is not None and np.isfinite(nodata):
                    missing |= np.isclose(values, nodata, rtol=0, atol=1e-6)
                is_sealed = np.isin(cover, sealed)
                is_not_land = np.isin(cover, not_land)
                if lulc_nodata is not None:
                    is_not_land |= (cover == lulc_nodata)
                n_seal_fill += int((is_sealed & missing).sum())
                n_seal_over += int((is_sealed & ~missing).sum())
                n_not_land += int((is_not_land & ~missing).sum())
                out = np.where(missing, consts.NODATA_OUT, values)
                out[is_sealed] = 0.0
                out[is_not_land] = consts.NODATA_OUT
                dst.write(out.astype('float32'), 1, window=window)
                # check: remaining holes per land class
                land = ~is_sealed & ~is_not_land
                n_land += int((land | is_sealed).sum())
                n_stream += int(((land | is_sealed) & on_stream).sum())
                for k in np.unique(cover[land]):
                    mask = land & (cover == k)
                    total[k] = total.get(k, 0) + int(mask.sum())
                    hole[k] = hole.get(k, 0) + int((mask & missing & ~on_stream).sum())
                    hole_stream[k] = hole_stream.get(k, 0) + int((mask & missing & on_stream).sum())

    print(f'\n  sealed pixels filled (were nodata)      : {n_seal_fill:,}')
    print(f'  sealed pixels overwritten (had a value) : {n_seal_over:,}')
    print(f'  water / non-land pixels set to nodata   : {n_not_land:,}')
    if use_stream:
        stream_src.close()
        print(f'  land pixels on streams                  : {n_stream:,} ({100 * n_stream / max(n_land, 1):.2f}% of land)')
        if n_stream / max(n_land, 1) > 0.03:
            print('  !! streams cover > 3 % of land: the threshold flow accumulation is low; consider a higher TFA '
                  'in SDR')
    else:
        print('  (no stream raster: stream holes are counted with the other holes)')
    print('\n  CHECK - nodata per land class:')
    print(f"  {'class':>6}{'pixels':>15}{'on streams':>12}{'elsewhere':>11}")
    for k in sorted(total):
        share_stream = 100 * hole_stream[k] / total[k] if total[k] else 0
        share_other = 100 * hole[k] / total[k] if total[k] else 0
        flag = '   !! input gap (K?)' if share_other > 1 else ''
        print(f'  {int(k):>6}{total[k]:>15,}{share_stream:>11.2f}%{share_other:>10.2f}%{flag}')
    print("  'on streams' is expected (InVEST >= 3.14); 'elsewhere' should be ~0 %.")
    print(f'\nWrote {out_path}')
