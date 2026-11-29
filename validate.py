"""Checks of the pipeline results, run by ``run.py`` after the last step (or ``python validate.py FOLDER``).

Hard checks must pass: a failure makes ``run.py`` end with exit code 1. Flags point at results worth a look; they
do not fail the run. The checks read the tables of the run folder; checks whose tables are not there (a run of some
steps only) are skipped.

    Inputs         rasters exist and are in ``consts.WORK_CRS``
    Step 01        pixel values within ``consts.CHECK_VALUE_RANGE``; mean score in [0, 1]
    Steps 02-03    every register asset kept; assets without valid pixels counted; GVA totals add up; every asset
                   has a register row; GVA, employment and capital stock with valid pixels against the register
    Steps 05-06    class edges in order; scores in range; score 5 only in the special class (water deficit); every
                   asset scored with its step 03 value; high-risk GVA <= totals; national = sum of provinces, apart
                   from assets outside every province
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import consts
import utils


class CheckLog:
    """Collect and print the results of hard checks and flags."""

    def __init__(self):
        """Start with no failures and no flags."""
        self.failures = []
        self.flags = []

    def hard(self, passed, message):
        """Record a hard check.

        Args:
            passed: Whether the check passed.
            message: What was checked.
        """
        print(('  PASS  ' if passed else '  FAIL  ') + message)
        if not passed:
            self.failures.append(message)

    def flag(self, condition, message, detail=None):
        """Record a flag when its condition holds.

        Args:
            condition: Whether there is something to look at.
            message: What it is.
            detail: Optional object printed below the message.
        """
        if condition:
            self.flags.append(message)
            print('  FLAG  ' + message)
            if detail is not None:
                print('        ' + str(detail).replace('\n', '\n        '))


def read_if(path):
    """Read a CSV, or return None when it does not exist."""
    return pd.read_csv(path) if Path(path).exists() else None


def as_bool(series):
    """Read a True / False column written by pandas (bool, text or empty)."""
    return series.map({True: True, False: False, 'True': True, 'False': False}).fillna(False).astype(bool)


# =====================================================================================================================
# Inputs and step 01
# =====================================================================================================================

def check_rasters(log, names):
    """Check that the rasters of the services exist and are in the working CRS.

    Args:
        log: ``CheckLog``.
        names: Services to check.
    """
    import rasterio
    print('\n== Input rasters')
    paths = {consts.SERVICES[name]['raster'] for name in names}
    paths |= {cfg['raster'] for cfg in consts.RISK_SERVICES.values() if cfg['enabled']}
    for file in sorted(paths):
        path = Path(consts.RASTER_DIR) / file
        if not path.exists():
            log.flag(True, f'{file} not found (the avoided erosion raster is written by step 00)')
            continue
        with rasterio.open(path) as src:
            log.hard(src.crs is not None and src.crs.to_string() == consts.WORK_CRS,
                     f'{file} is {consts.WORK_CRS} ({src.crs})')
    for name, cfg in consts.RISK_SERVICES.items():
        if cfg['enabled'] and name in names:
            log.flag(cfg['raster'] != consts.SERVICES[name]['raster'],
                     f"{name}: risk classes read {cfg['raster']}, the assets {consts.SERVICES[name]['raster']}")


def check_summary(log, svc):
    """Check the pixel summary of step 01: value range.

    Args:
        log: ``CheckLog``.
        svc: ``utils.Service``.
    """
    if not svc.summary_file.exists():
        return
    summary = svc.summary_values()
    low, high = consts.CHECK_VALUE_RANGE[svc.name]
    vmin, vmax = float(summary['min']), float(summary['max'])
    range_text = f"[{'-inf' if low is None else low}, {'inf' if high is None else high}]"
    log.hard((low is None or vmin >= low) and (high is None or vmax <= high),
             f'step 01: pixel values {vmin:.4g} to {vmax:.4g} within {range_text}')


# =====================================================================================================================
# Steps 02-03
# =====================================================================================================================

def check_assets(log, svc, scheme):
    """Check the asset tables of steps 02 and 03 of one hexagon scheme.

    Args:
        log: ``CheckLog``.
        svc: ``utils.Service``.
        scheme: 'uniform' or 'ibat'.
    """
    year = consts.SNAPSHOT_YEAR
    zonal = read_if(svc.zonal_file(scheme))
    assets = read_if(svc.gva_dir / f'asset_gva_employment_{year}_{scheme}.csv')
    sectors = read_if(svc.gva_dir / f'gva_employment_by_sector_{year}_{scheme}.csv')
    col = svc.value_col

    if zonal is not None:
        n_assets, no_data = len(zonal), int(zonal[col].isna().sum())
        log.hard(not zonal['asset_id'].duplicated().any(), f'[{scheme}] step 02: one row per asset ({n_assets:,})')
        register = utils.load_register()
        log.hard(set(zonal['asset_id']) == set(register['asset_id']),
                 f'[{scheme}] step 02: every asset of the register, and only those ({len(register):,})')
        print(f'        assets without a valid pixel in the hexagon: {no_data:,} '
              f'({100 * no_data / n_assets:.1f}%; kept with an empty mean)')
        log.flag(no_data > consts.CHECK_MAX_NO_DATA_SHARE * n_assets,
                 f'[{scheme}] more than {consts.CHECK_MAX_NO_DATA_SHARE:.0%} of the assets have no valid pixel',
                 zonal.loc[zonal[col].isna(), 'sector'].value_counts().to_dict())
        if assets is not None:
            gva_zonal = zonal[zonal['sector'].isin(consts.SECTORS_GVA)]
            log.hard(len(assets) == len(gva_zonal) and set(assets['asset_id']) == set(gva_zonal['asset_id']),
                     f'[{scheme}] step 03: asset table has every asset of step 02 ({len(assets):,})')

    if assets is not None and sectors is not None:
        total = sectors.set_index('sector').loc['ALL']
        matched = assets['asset_gva'].notna()
        valid = matched & assets[col].notna()
        log.hard(int(total['n_no_pixels']) == int((matched & assets[col].isna()).sum())
                 and int(total['n_valid']) == int(valid.sum()),
                 f'[{scheme}] step 03: assets with GVA but no valid pixel counted ({int(total["n_no_pixels"]):,})')
        log.hard(np.isclose(total['gva'], assets.loc[valid, 'asset_gva'].sum(), rtol=consts.CHECK_RTOL)
                 and np.isclose(total['gva'], sectors.loc[sectors['sector'] != 'ALL', 'gva'].sum(),
                                rtol=consts.CHECK_RTOL),
                 f'[{scheme}] step 03: GVA total = sum of assets = sum of sectors (EUR {total["gva"] / 1e9:.1f} bn)')
        unmatched = assets[~matched]
        log.hard(len(unmatched) == 0, f'[{scheme}] step 03: every asset has a register row (GVA, employment, capital)'
                 + (f" (missing: {unmatched['sector'].value_counts().to_dict()})" if len(unmatched) else ''))
        # Share of the register's GVA, employment and capital stock held by the assets with valid pixels
        low = consts.CHECK_MIN_REGISTER_SHARE
        shares = {measure: total[measure] / total[f'register_{measure}'] for measure in ('gva', 'emp', 'cap')
                  if f'register_{measure}' in total and total[f'register_{measure}']}
        print("        share of the register with valid pixels: "
              + ', '.join(f'{measure} {100 * v:.2f}%' for measure, v in shares.items()))
        log.flag(any(v < low for v in shares.values()),
                 f"[{scheme}] step 03: less than {100 * low:.0f}% of the register's GVA, employment or capital stock "
                 'has valid pixels', {k: round(float(100 * v), 2) for k, v in shares.items()})


# =====================================================================================================================
# Steps 05 and 06
# =====================================================================================================================

def check_risk_classes(log, run_dir, sub=None):
    """Check the risk classes of step 05 (or, with ``sub='sensitivity'``, of step 06).

    Args:
        log: ``CheckLog``.
        run_dir: Run folder.
        sub: None for step 05, 'sensitivity' for step 06.
    """
    root = Path(run_dir) / 'risk_classes' / (sub or '')
    year = consts.SNAPSHOT_YEAR
    edges = read_if(root / 'landscape_hexagons' / 'class_edges.csv')
    scores = read_if(root / 'asset_scores' / f'asset_scores_{year}.csv')
    sectors = read_if(root / 'rollups' / f'sector_summary_{year}.csv')
    provinces = read_if(root / 'rollups' / f'province_summary_{year}.csv')
    if edges is None and scores is None:
        return
    unit_in, unit_out, grid = ('unit', 'unit', 'unit') if sub else ('scheme', 'hex_scheme', 'grid_km')
    step = 'step 06' if sub else 'step 05'
    print(f"\n== Risk classes ({step}{', sensitivity to the unit' if sub else ''})")
    if edges is not None:
        order = edges.sort_values(['service', grid, 'scheme', 'k'])
        rising = order.groupby(['service', grid, 'scheme'])['edge_badness'].apply(
            lambda values: bool((values.diff().dropna() >= 0).all()))
        log.hard(rising.all(), f'{step}: class edges rise from best to worst within service x unit x scheme')
        log.flag(not rising.all(), f'{step}: class edges out of order', list(rising[~rising].index))
    if scores is None:
        return
    special = as_bool(scores['special'])
    special_services = {name for name, cfg in consts.RISK_SERVICES.items() if cfg['enabled'] and cfg['special']}
    log.hard(not special[~scores['service'].isin(special_services)].any(),
             f'{step}: special class only in {sorted(special_services)}')
    for key, scheme in consts.CLASS_SCHEMES.items():
        column = f'score_{key}'
        if column not in scores.columns:
            continue
        scored = scores[column].notna()
        allowed = set(range(scheme['first_score'], scheme['first_score'] + utils.n_classes(key)))
        log.hard(set(scores.loc[scored & ~special, column].astype(int)) <= allowed,
                 f'{step} scheme {key}: scores {min(allowed)}-{max(allowed)} outside the special class')
        is_top = scores[column] == consts.SPECIAL_SCORE
        log.hard(consts.SPECIAL_SCORE not in allowed and (is_top[scored] == special[scored]).all(),
                 f'{step} scheme {key}: score {consts.SPECIAL_SCORE} exactly where the special class is '
                 f'({int(special.sum()):,} asset rows)')
        expected = scores[f'expected_high_{key}']
        log.hard(expected.dropna().between(0, 1).all(), f'{step} scheme {key}: expected high-risk share in [0, 1]')

    hex_schemes = ([u for u, cfg in consts.SENSITIVITY_UNITS.items() if cfg['kind'] == 'hex'] if sub
                   else consts.HEX_SCHEMES)
    for name in scores['service'].unique():
        svc = utils.Service(name, run_dir)
        col = consts.RISK_SERVICES[name]['col']
        for scheme in hex_schemes:
            path = svc.gva_dir / f'asset_gva_employment_{year}_{scheme}.csv'
            rows = scores[(scores['service'] == name) & (scores[unit_in] == scheme)]
            if not path.exists() or rows.empty:
                continue
            assets = pd.read_csv(path, usecols=['asset_id', 'asset_gva', col]).set_index('asset_id')
            values = rows.set_index('asset_id')['value']
            joined = pd.concat([values, assets[col].reindex(values.index)], axis=1, keys=['score', 'step03']).dropna()
            log.hard(len(joined) == values.notna().sum()
                     and np.allclose(joined['score'], joined['step03'], rtol=consts.CHECK_RTOL),
                     f'{name} [{scheme}]: asset values equal the hexagon means of step 03')
            valid = assets['asset_gva'].notna() & assets[col].notna()
            log.hard(len(rows) == int(valid.sum()), f'{name} [{scheme}]: every asset with GVA and valid pixels is '
                                                    f'scored ({len(rows):,})')
        if sub:
            for unit, cfg in consts.SENSITIVITY_UNITS.items():
                rows = scores[(scores['service'] == name) & (scores['unit'] == unit)]
                land = read_if(root / 'landscape_hexagons' / f'{name}_{unit}.csv')
                if cfg['kind'] != 'basin' or rows.empty or land is None:
                    continue
                means = rows['unit_id'].astype(land['basin_id'].dtype).map(land.set_index('basin_id')['mean'])
                log.hard(bool(np.allclose(rows['value'], means, rtol=consts.CHECK_RTOL)),
                         f'{name} [{unit}]: asset values equal the mean of their basin ({len(rows):,} assets)')

    if sectors is not None:
        log.hard((sectors['high_gva'] <= sectors['total_gva'] * (1 + consts.CHECK_RTOL)).all()
                 and sectors['high_gva_pct'].dropna().between(0, 100).all()
                 and sectors['high_emp_pct'].dropna().between(0, 100).all()
                 and ('high_cap_pct' not in sectors or sectors['high_cap_pct'].dropna().between(0, 100).all()),
                 f'{step} roll-ups: GVA, employment and capital stock at high risk <= totals')
        if provinces is not None:
            keys = ['service', unit_out, 'class_scheme']
            national = sectors[sectors['sector'] == 'ALL'].set_index(keys)
            by_province = provinces.groupby(keys)[['total_gva', 'high_gva']].sum().reindex(national.index)
            gap = (national['total_gva'] - by_province['total_gva']) / national['total_gva']
            high_gap = national['high_gva'] - by_province['high_gva']
            log.hard(bool(((gap >= -consts.CHECK_RTOL) & (gap <= consts.CHECK_MAX_OUTSIDE_PROVINCE_SHARE)).all()
                          and (high_gap >= -consts.CHECK_RTOL * national['total_gva']).all()),
                     f'{step} roll-ups: national GVA = sum of provinces, less at most {gap.max():.3%} of assets '
                     f'outside every province (limit {consts.CHECK_MAX_OUTSIDE_PROVINCE_SHARE:.1%})')


# =====================================================================================================================
# Main
# =====================================================================================================================

def run_checks(run_dir, names=None):
    """Run the checks whose tables are in the run folder.

    Args:
        run_dir: Run folder.
        names: Services to check (default: every service with a folder in ``run_dir``).

    Returns:
        Tuple (number of hard failures, number of flags).
    """
    run_dir = Path(run_dir)
    log = CheckLog()
    names = [n for n in (names or consts.SERVICES) if (run_dir / n).exists()]
    check_rasters(log, names or list(consts.SERVICES))
    for name in names:
        svc = utils.Service(name, run_dir)
        print(f'\n== {name}')
        check_summary(log, svc)
        for scheme in utils.asset_schemes():
            check_assets(log, svc, scheme)
    check_risk_classes(log, run_dir)
    check_risk_classes(log, run_dir, 'sensitivity')
    print(f'\n{len(log.failures)} hard failures, {len(log.flags)} flags.')
    return len(log.failures), len(log.flags)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python validate.py RUN_FOLDER')
    failures, _ = run_checks(sys.argv[1])
    sys.exit(1 if failures else 0)
