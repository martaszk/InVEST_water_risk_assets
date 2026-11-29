"""Step 03: GVA, employment and net capital stock of every asset, joined from the asset register to the zonal table
of step 02.

Economic source: the asset register ``consts.ASSET_REGISTER`` (the Assets sheet of the Spain water-risk asset
database, built from Sectoral_economic_exposure_Spain_Oct26.xlsx): one row per asset with GVA and employment 2023 and
net capital stock 2022, allocated to the asset (Power, Mining, Intensive animal production) or to the industrial zone
(Manufacturing). Step 02 reads its assets from the same register, so the join is one to one on ``asset_id``.

No exposure is assessed here: the risk classes (step 05) score the assets from their hexagon means. Assets whose
hexagon has no valid pixels stay in the asset table with an empty mean and are counted in ``n_no_pixels``.

Outputs (``<service>/gva_employment_<key>/``):
    asset_gva_employment_2023_<scheme>.csv        per asset: GVA, employment, capital stock, hexagon mean, deficit /
                                                  zero share
    unmatched_assets_2023_<scheme>.csv            assets of step 02 without a register row (only if there are any)
    gva_employment_by_sector_2023_<scheme>.csv    per sector (and ALL): assets, assets without pixels, GVA, employment
                                                  and capital stock with valid pixels, the register's totals
"""
import pandas as pd

import consts
import utils

VALUES = list(consts.REGISTER_COLUMNS.values())     # asset_gva, asset_emp, asset_cap


def sector_table(assets, svc, register, scheme):
    """Assets and totals per sector (and for all sectors).

    Args:
        assets: Joined asset table of one scheme.
        svc: ``utils.Service``.
        register: The asset register (``utils.load_register``).
        scheme: Hexagon scheme, for the table.

    Returns:
        DataFrame with one row per sector plus ALL.
    """
    rows = []
    for sector in consts.SECTORS_GVA + ['ALL']:
        group = assets if sector == 'ALL' else assets[assets['sector'] == sector]
        book = register if sector == 'ALL' else register[register['sector'] == sector]
        matched = group['asset_gva'].notna()
        valid = matched & group[svc.value_col].notna()
        rows.append({'scheme': scheme, 'sector': sector, 'n_assets': len(group), 'n_matched': int(matched.sum()),
                     'n_no_pixels': int((matched & group[svc.value_col].isna()).sum()), 'n_valid': int(valid.sum()),
                     'gva': group.loc[valid, 'asset_gva'].sum(), 'emp': group.loc[valid, 'asset_emp'].sum(),
                     'cap': group.loc[valid, 'asset_cap'].sum(), 'register_gva': book['asset_gva'].sum(),
                     'register_emp': book['asset_emp'].sum(), 'register_cap': book['asset_cap'].sum()})
    table = pd.DataFrame(rows)
    table['gva_pct_of_register'] = 100 * table['gva'] / table['register_gva']
    return table


def run_scheme(svc, scheme, register):
    """Join the assets of one hexagon scheme to the register and write the tables.

    Args:
        svc: ``utils.Service``.
        scheme: Hexagon scheme.
        register: The asset register.
    """
    zonal_file = svc.zonal_file(scheme)
    if not zonal_file.exists():
        print(f'  !! {zonal_file.name} not found; run step 02 first. Skipping {scheme}.')
        return
    zonal = pd.read_csv(zonal_file)
    zonal = zonal[zonal['sector'].isin(consts.SECTORS_GVA)].copy()
    print(f'\n[{scheme}] {len(zonal):,} assets in the {len(consts.SECTORS_GVA)} sectors')
    assets = zonal.merge(register[['asset_id'] + VALUES], on='asset_id', how='left', validate='one_to_one')
    matched = assets['asset_gva'].notna()
    year = consts.SNAPSHOT_YEAR
    columns = (['asset_id', 'sector', 'point_x', 'point_y'] + VALUES
               + [svc.value_col, svc.cfg['frac']])
    assets[columns].to_csv(svc.gva_dir / f'asset_gva_employment_{year}_{scheme}.csv', index=False)
    if (~matched).any():
        assets.loc[~matched, ['asset_id', 'sector', 'point_x', 'point_y']].to_csv(
            svc.gva_dir / f'unmatched_assets_{year}_{scheme}.csv', index=False)
        print(f'  !! {int((~matched).sum()):,} assets without a register row -> unmatched_assets_{year}_{scheme}.csv')

    sectors = sector_table(assets, svc, register, scheme)
    sectors.to_csv(svc.gva_dir / f'gva_employment_by_sector_{year}_{scheme}.csv', index=False)
    print(f"\n  {'sector':<28}{'assets':>8}{'no pixels':>11}{'GVA EUR bn':>12}{'capital EUR bn':>16}"
          f"{'% register GVA':>16}")
    for _, row in sectors.iterrows():
        print(f"  {row['sector']:<28}{row['n_valid']:>8,}{row['n_no_pixels']:>11,}{row['gva'] / 1e9:>12.2f}"
              f"{row['cap'] / 1e9:>16.2f}{row['gva_pct_of_register']:>15.1f}%")


def run(svc):
    """Join GVA, employment and capital stock of the register to the assets of one service, for every scheme.

    Args:
        svc: ``utils.Service``.
    """
    print('=' * 70)
    print(f'Step 03 GVA, employment and capital stock of the assets - {svc.name} - {consts.EPOCH_LABEL}')
    print('=' * 70)
    svc.make_dirs('gva_dir')
    register = utils.load_register()
    print(f'\nRegister: {consts.ASSET_REGISTER.name}: {len(register):,} assets, GVA EUR '
          f"{register['asset_gva'].sum() / 1e9:.2f} bn, employment {register['asset_emp'].sum():,.0f}, "
          f"net capital stock EUR {register['asset_cap'].sum() / 1e9:.2f} bn")
    for scheme in utils.asset_schemes():
        run_scheme(svc, scheme, register)
    print(f'\nDone. Outputs in: {svc.gva_dir}')
