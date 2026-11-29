"""Step 05: risk classes. Gives every asset a graded risk score (0-5) per service, in the style of the WWF Water
Risk Filter and WRI Aqueduct. It runs after steps 00-03 of the services (their raw raster and their
``asset_gva_employment_2023_<scheme>.csv``) and is the only step that assesses risk.

Class edges come from landscape hexagons, not pixels. 05a tiles peninsular Spain with regular, flat-topped hexagons
of 1, 2 and 5 km apothem (inradius; the asset hexagon sizes) and computes the mean of each raster per hexagon. Class
edges are percentiles of those landscape means. Each asset is compared with landscapes of the same size, so a mean
is always ranked among means of the same area: scheme 'uniform' -> 5 km grid; scheme 'ibat' -> its sector's apothem.
Landscape hexagons count only if >= ``MIN_COVER`` of their area has data and their centre is in a peninsular province.
Pixels are assigned to the hexagon that contains their centre (the hexagon tiling is the Voronoi diagram of its
centres), the same rule as the asset hexagons of step 02 (``ALL_TOUCHED = False``), which fills all grids in one pass
per raster.

Scores (5 = worst). Percentiles are of badness: the value itself where high is bad (quickflow), minus the value where
high is good.

    A  quartiles           best 25% | 25-50% | 50-75% | worst 25%               scores 1-4
    B  quintiles           five 20% classes                                    scores 0-4
    C  Aqueduct-style      best 10% | 10-20% | 20-40% | 40-80% | worst 20%     scores 0-4
    D  WRF-style           heavy-tailed: best 50% | 50-75% | 75-90% | 90-95% | worst 5%; symmetric: as B
                                                                               scores 0-4
    special class          water provision only: deficit, >= ``SPECIAL_MIN_FRAC`` of the hexagon's valid pixels with
                           negative L_avail                                    score 5

Deficit landscapes are left out of the percentiles. Over-representation = share of a sector's assets (or GVA) at high
risk (score >= ``HIGH_RISK_MIN``) divided by the share of Spain's same-size landscapes at high risk: 1 = random
placement, 2 = twice as likely.

Stages (all run by default; ``--steps 5`` runs them in this order):
    05a landscape hexagons and class edges (the slow part: one pass over each raster)
    05b score per asset x service x hexagon scheme x class scheme
    05c roll-ups by score, sector and province
    05d figures

Outputs (``risk_classes/`` of the run folder):
    landscape_hexagons/<service>_landscape_<km>km.csv, class_edges.csv
    asset_scores/asset_scores_2023.csv, landscape_high_share.csv
    rollups/sector_by_score_2023.csv, sector_summary_2023.csv, province_summary_2023.csv
    figures/fig_*.png
"""
import math
from pathlib import Path

import geopandas as gpd
import matplotlib
import numpy as np
import pandas as pd
import rasterio
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from rasterio.windows import Window

import consts
import utils

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ROWS_PER_CHUNK = 256
PNAS_DOUBLE = 178 / 25.4
FIG_DPI = 600
INK, INK_SOFT, GRID = '#0b0b0b', '#52514e', '#e1e0d9'
SCHEME_COLORS = {'A': '#2a78d6', 'B': '#eb6834', 'C': '#1baf7a', 'D': '#8a5cc2'}
SCHEME_MARKERS = {'A': 'D', 'B': 'o', 'C': 's', 'D': 'v'}
SERVICE_CODES = {'water_provision': 'WP', 'quickflow': 'QF', 'runoff_retention': 'RR', 'avoided_erosion': 'AE'}
SPECIAL_COLOR = '#3d0a0a'
NO_DATA = '#dddddd'
PCT_BINS = [0, 10, 25, 50, 75, 100.0001]


# =====================================================================================================================
# Settings of the services
# =====================================================================================================================

class Folders:
    """Output folders of step 05 (or of step 06 with ``sub='sensitivity'``) in a run folder."""

    def __init__(self, run_dir, sub=None):
        self.root = Path(run_dir) / 'risk_classes' / (sub or '')
        self.land = self.root / 'landscape_hexagons'
        self.score = self.root / 'asset_scores'
        self.roll = self.root / 'rollups'
        self.fig = self.root / 'figures'


def risk_services(run_dir):
    """Settings of the enabled services, with the paths of the run.

    Args:
        run_dir: Run folder holding the outputs of step 03 of every service.

    Returns:
        Dict service -> dict with label, short, raster, gva_dir, col, unit, higher_is_better, special, special_col
        (if any) and pixel_step.
    """
    out = {}
    for name, cfg in consts.RISK_SERVICES.items():
        if not cfg['enabled']:
            continue
        svc = utils.Service(name, run_dir)
        out[name] = {**cfg, 'label': consts.SERVICES[name]['title'], 'short': consts.SERVICES[name]['title'],
                     'raster': Path(consts.RASTER_DIR) / cfg['raster'], 'gva_dir': svc.gva_dir}
    return out


def badness(values, svc):
    """Higher = worse, for any service."""
    return -values if svc['higher_is_better'] else values


def is_special(frac, svc):
    """Deficit flag from a deficit fraction (share of pixels < 0)."""
    frac = np.asarray(frac, dtype=float)
    if svc.get('special') == 'deficit':
        return np.nan_to_num(frac, nan=0.0) >= consts.SPECIAL_MIN_FRAC
    return np.zeros(len(frac), dtype=bool)


def class_labels(scheme_key, special=None, service=None):
    """Labels of the score classes; percentile classes are named by rank from the worst end.

    Args:
        scheme_key: Key of ``consts.CLASS_SCHEMES``.
        special: Label of the special class, or None.
        service: Service, for schemes whose percentiles differ by service (D); None = the first service.

    Returns:
        Dict score -> label.
    """
    scheme = consts.CLASS_SCHEMES[scheme_key]
    pcts = scheme['pcts']
    p = [0] + utils.scheme_pcts(scheme_key, service or (next(iter(pcts)) if isinstance(pcts, dict) else None)) + [100]
    out = {}
    for i in range(len(p) - 1):
        worst_lo, worst_hi = 100 - p[i + 1], 100 - p[i]
        if worst_lo == 0:
            text = f'worst {worst_hi}%'
        elif worst_hi == 100:
            text = f'best {100 - worst_lo}%'
        else:
            text = f'worst {worst_lo}–{worst_hi}%'
        out[scheme['first_score'] + i] = text
    if special:
        out[consts.SPECIAL_SCORE] = special
    return out


def special_label(svc):
    """Label of the special class of a service, or None."""
    if svc.get('special') == 'deficit':
        return f'deficit: ≥ {consts.SPECIAL_MIN_FRAC:.0%} of pixels with negative recharge'
    return None


# =====================================================================================================================
# 05a Landscape hexagons and class edges
# =====================================================================================================================

class HexGrid:
    """Flat-topped hexagon lattice (vertices at 0, 60, ... degrees, like the asset hexagons).

    Column spacing 1.5 R, row spacing 2 a, odd columns shifted up by a.
    """

    def __init__(self, apothem, bounds):
        self.a = float(apothem)
        self.R = 2 * self.a / math.sqrt(3)
        self.dx, self.dy = 1.5 * self.R, 2 * self.a
        xmin, ymin, xmax, ymax = bounds
        self.x0, self.y0 = xmin - 2 * self.R, ymin - 2 * self.a
        self.ncols = int(math.ceil((xmax - self.x0) / self.dx)) + 3
        self.nrows = int(math.ceil((ymax - self.y0) / self.dy)) + 3
        self.n = self.ncols * self.nrows
        self.area = 2 * math.sqrt(3) * self.a ** 2

    def ids(self, x, y):
        """Hexagon id for points (x, y): the nearer of the two candidate centres."""
        c0 = np.floor((x - self.x0) / self.dx).astype(np.int64)
        best_id = best_d = None
        for c in (c0, c0 + 1):
            y_offset = self.y0 + (c % 2) * self.a
            r = np.rint((y - y_offset) / self.dy).astype(np.int64)
            d = (x - (self.x0 + c * self.dx)) ** 2 + (y - (y_offset + r * self.dy)) ** 2
            i = c * self.nrows + r
            if best_id is None:
                best_id, best_d = i, d
            else:
                take = d < best_d
                best_id = np.where(take, i, best_id)
                best_d = np.where(take, d, best_d)
        return best_id

    def centres(self, ids):
        """Centre coordinates of hexagon ids."""
        c, r = np.divmod(ids, self.nrows)
        return self.x0 + c * self.dx, self.y0 + (c % 2) * self.a + r * self.dy


def zone_ids(zones, out_shape, transform):
    """Index (1-based, 0 = none) of the zone that contains each pixel centre of a block.

    Args:
        zones: GeoDataFrame of polygons in ``consts.WORK_CRS`` (row i -> id i + 1), with a spatial index.
        out_shape: (rows, columns) of the block.
        transform: Affine transform of the block (pixel centres where the values were sampled).

    Returns:
        int32 array of out_shape.
    """
    from rasterio.features import rasterize
    from rasterio.transform import array_bounds
    from shapely.geometry import box
    west, south, east, north = array_bounds(out_shape[0], out_shape[1], transform)
    hits = zones.sindex.query(box(west, south, east, north), predicate='intersects')
    if not len(hits):
        return np.zeros(out_shape, dtype=np.int32)
    shapes = ((zones.geometry.iloc[i], int(i) + 1) for i in hits)
    return rasterize(shapes, out_shape=out_shape, transform=transform, fill=0, dtype='int32', all_touched=False)


def landscape_means(svc, apothems=None, zones=None):
    """One pass over the raster of a service: means per landscape hexagon and, optionally, per zone (basin).

    Args:
        svc: Settings of the service (``risk_services``).
        apothems: Apothems (m) of the hexagon grids (default ``consts.GRID_APOTHEMS_M``).
        zones: Dict name -> GeoDataFrame of polygons in ``consts.WORK_CRS`` (step 06: basins), or None.

    Returns:
        Dict apothem -> DataFrame of the kept hexagons (hex_id, cx, cy, mean, n_valid, cover, deficit_frac), and
        name -> DataFrame of the zones with valid pixels (zone, mean, n_valid, deficit_frac; no cover rule).
    """
    from rasterio.transform import Affine
    apothems = consts.GRID_APOTHEMS_M if apothems is None else apothems
    zones = zones or {}
    step = int(svc.get('pixel_step', 1))
    with rasterio.open(svc['raster']) as src:
        if str(src.crs).upper() != consts.WORK_CRS:
            raise SystemExit(f"ERROR: {svc['raster'].name} is {src.crs}, not {consts.WORK_CRS}")
        t = src.transform
        if t.b != 0 or t.d != 0:
            raise SystemExit('ERROR: rotated raster transform not supported')
        nodata = src.nodata
        res = abs(t.a) * step
        grids = {a: HexGrid(a, src.bounds) for a in apothems}
        sizes = {**{a: g.n for a, g in grids.items()}, **{name: len(z) + 1 for name, z in zones.items()}}
        sums = {k: np.zeros(n) for k, n in sizes.items()}
        counts = {k: np.zeros(n) for k, n in sizes.items()}
        negatives = {k: np.zeros(n) for k, n in sizes.items()}
        count_negative = svc.get('special') == 'deficit'
        print(f"  {src.width:,} x {src.height:,} px, {abs(t.a):.1f} m, step {step} -> {res:.0f} m sampling, "
              f'nodata {nodata}')
        xs_all = t.c + (np.arange(0, src.width, step) + 0.5) * t.a
        rows_chunk = ROWS_PER_CHUNK * step
        n_chunks = math.ceil(src.height / rows_chunk)
        for k, offset in enumerate(range(0, src.height, rows_chunk)):
            height = min(rows_chunk, src.height - offset)
            block = src.read(1, window=Window(0, offset, src.width, height))[::step, ::step].astype('float64')
            mask = np.isfinite(block)
            if nodata is not None and np.isfinite(nodata):
                mask &= ~np.isclose(block, nodata, rtol=0, atol=1e-6)
            if mask.any():
                rr, cc = np.nonzero(mask)
                values = block[rr, cc]
                x = xs_all[cc]
                y = t.f + (offset + rr * step + 0.5) * t.e
                keyed = [(a, grid.ids(x, y)) for a, grid in grids.items()]
                if zones:
                    # cells of the sampled block: centres at the sampled pixel centres
                    sampled = Affine(t.a * step, 0, t.c + (0.5 - 0.5 * step) * t.a,
                                     0, t.e * step, t.f + (offset + 0.5 - 0.5 * step) * t.e)
                    for name, z in zones.items():
                        keyed.append((name, zone_ids(z, block.shape, sampled)[rr, cc]))
                for key, ids in keyed:
                    sums[key] += np.bincount(ids, weights=values, minlength=sizes[key])
                    counts[key] += np.bincount(ids, minlength=sizes[key])
                    if count_negative:
                        negatives[key] += np.bincount(ids, weights=(values < 0), minlength=sizes[key])
            if (k + 1) % 25 == 0 or k + 1 == n_chunks:
                print(f'      rows {offset + height:,}/{src.height:,}', flush=True)

    out = {}
    for a, grid in grids.items():
        full = grid.area / res ** 2
        ids = np.nonzero(counts[a])[0]
        cover = counts[a][ids] / full
        keep = cover >= consts.MIN_COVER
        ids = ids[keep]
        cx, cy = grid.centres(ids)
        out[a] = pd.DataFrame({'hex_id': ids, 'cx': cx, 'cy': cy, 'mean': sums[a][ids] / counts[a][ids],
                               'n_valid': counts[a][ids].astype(np.int64), 'cover': np.minimum(cover[keep], 1.0),
                               'deficit_frac': negatives[a][ids] / counts[a][ids]})
    for name in zones:
        ids = np.nonzero(counts[name][1:])[0] + 1
        out[name] = pd.DataFrame({'zone': ids - 1, 'mean': sums[name][ids] / counts[name][ids],
                                  'n_valid': counts[name][ids].astype(np.int64),
                                  'deficit_frac': negatives[name][ids] / counts[name][ids]})
    return out


def peninsular_only(table, province_union):
    """Keep the landscape hexagons whose centre is in a peninsular province."""
    points = gpd.GeoDataFrame(table, geometry=gpd.points_from_xy(table['cx'], table['cy']), crs=consts.WORK_CRS)
    inside = gpd.sjoin(points, province_union, how='inner', predicate='within').index
    return table.loc[table.index.isin(inside)].reset_index(drop=True)


def edges_for(values, special, svc, key, apothem, schemes=None, excluded=None):
    """Class edges of one service and grid, for every class scheme.

    Args:
        values: Landscape means.
        special: Boolean array of the special (deficit) landscapes, left out of the percentiles.
        svc: Settings of the service.
        key: Service name.
        apothem: Apothem of the grid (m); step 06 passes the unit name instead.
        schemes: Class schemes (default ``consts.MAIN_CLASS_SCHEMES``).
        excluded: Boolean array of further landscapes left out of the percentiles (no hazard, step 06), or None.

    Returns:
        List of dict rows (service, grid_km, scheme, k, pct, edge_badness, edge_value, n_hex, n_special, pct_special).
    """
    keep = ~special if excluded is None else ~special & ~excluded
    bad = badness(values[keep], svc)
    rows = []
    for scheme_key in schemes or consts.MAIN_CLASS_SCHEMES:
        for k, p in enumerate(utils.scheme_pcts(scheme_key, key)):
            edge = float(np.percentile(bad, p))
            rows.append({'service': key, 'grid_km': apothem / 1000 if not isinstance(apothem, str) else apothem,
                         'scheme': scheme_key, 'k': k, 'pct': p,
                         'edge_badness': edge, 'edge_value': -edge if svc['higher_is_better'] else edge,
                         'n_hex': int(len(values)), 'n_special': int(special.sum()),
                         'pct_special': 100 * special.mean()})
    return rows


def stage_landscapes(services, folders):
    """05a: landscape hexagon means and class edges."""
    print('=' * 70)
    print('Step 05a landscape hexagons and class edges')
    print('=' * 70)
    folders.land.mkdir(parents=True, exist_ok=True)
    province_union = utils.load_provinces().dissolve()[['geometry']]
    all_edges = []
    for key, svc in services.items():
        print(f"\n[{key}] {svc['raster']}")
        if not svc['raster'].exists():
            print('  !! raster not found; skipping')
            continue
        for a, table in landscape_means(svc).items():
            table = peninsular_only(table, province_union)
            table['special'] = is_special(table['deficit_frac'].values, svc)
            table.to_csv(folders.land / f'{key}_landscape_{a // 1000}km.csv', index=False)
            rows = edges_for(table['mean'].values, table['special'].values, svc, key, a)
            all_edges += rows
            special_text = (f", deficit landscapes (>= {consts.SPECIAL_MIN_FRAC:.0%} pixels < 0) "
                            f"{rows[0]['pct_special']:.1f}%, any deficit pixel "
                            f"{100 * (table['deficit_frac'] > 0).mean():.0f}%") if svc['special'] else ''
            edges_a = [r['edge_value'] for r in rows if r['scheme'] == 'A']
            print(f"  {a // 1000} km: {len(table):,} landscapes{special_text}; mean {table['mean'].mean():.3f}; "
                  'scheme A edges ' + ' / '.join(f'{v:.3f}' for v in edges_a) + f" {svc['unit']}")
    if not all_edges:
        raise SystemExit('No service processed.')
    pd.DataFrame(all_edges).to_csv(folders.land / 'class_edges.csv', index=False)
    print(f"\nWrote {folders.land / 'class_edges.csv'}")


# =====================================================================================================================
# 05b Scores per asset
# =====================================================================================================================

def load_edges(folders):
    """Read the class edges written by 05a."""
    path = folders.land / 'class_edges.csv'
    if not path.exists():
        raise SystemExit(f'ERROR: {path} not found; run 05a first.')
    return pd.read_csv(path)


def score(bad, special, sorted_edges, first, no_hazard=None):
    """Score of each badness value: the class counted from the best end, 5 for special, the lowest for no hazard."""
    scores = first + np.searchsorted(sorted_edges, bad, side='left')
    if no_hazard is not None:
        scores = np.where(no_hazard, first, scores)
    return np.where(special, consts.SPECIAL_SCORE, scores)


def edges_of(edges, key, scheme_key, km):
    """Edges (badness) of one service, class scheme and grid, best to worst."""
    e = edges[(edges['service'] == key) & (edges['scheme'] == scheme_key) & np.isclose(edges['grid_km'], km)]
    if e.empty:
        raise SystemExit(f'ERROR: no {km} km edges for {key}; add {int(km * 1000)} to GRID_APOTHEMS_M and re-run 05a.')
    return e.sort_values('k')['edge_badness'].values


def landscape_shares(edges, key, svc, folders):
    """Share of Spain's landscapes at high risk, from the landscapes of 05a.

    Returns:
        Tuple (dict (km, scheme) -> share, list of table rows).
    """
    out, rows = {}, []
    for km in sorted(edges.loc[edges['service'] == key, 'grid_km'].unique()):
        landscapes = pd.read_csv(folders.land / f'{key}_landscape_{int(km)}km.csv')
        special = (is_special(landscapes['deficit_frac'].values, svc) if 'deficit_frac' in landscapes
                   else np.zeros(len(landscapes), dtype=bool))
        bad = badness(landscapes['mean'].values, svc)
        for scheme_key in consts.MAIN_CLASS_SCHEMES:
            scores = score(bad, special, edges_of(edges, key, scheme_key, km),
                           consts.CLASS_SCHEMES[scheme_key]['first_score'])
            share = float((scores >= consts.HIGH_RISK_MIN).mean())
            out[(km, scheme_key)] = share
            rows.append({'service': key, 'grid_km': km, 'scheme': scheme_key, 'pct_landscapes_high': 100 * share,
                         'pct_landscapes_deficit': 100 * special.mean(), 'n_landscapes': len(landscapes)})
    return out, rows


def stage_scores(services, folders):
    """05b: score per asset, service, hexagon scheme and class scheme."""
    print('=' * 70)
    print('Step 05b asset risk scores')
    print('=' * 70)
    folders.score.mkdir(parents=True, exist_ok=True)
    edges = load_edges(folders)
    provinces = utils.load_provinces()
    frames, landscape_rows = [], []
    for key, svc in services.items():
        if edges[edges['service'] == key].empty:
            print(f'\n[{key}] no edges in class_edges.csv (raster missing in 05a?); skipping')
            continue
        expected, rows = landscape_shares(edges, key, svc, folders)
        landscape_rows += rows
        for scheme in consts.HEX_SCHEMES:
            path = svc['gva_dir'] / f'asset_gva_employment_{consts.SNAPSHOT_YEAR}_{scheme}.csv'
            if not path.exists():
                print(f'\n[{key}/{scheme}] {path} not found; skipping')
                continue
            assets = pd.read_csv(path)
            needed = [svc['col']] + ([svc['special_col']] if svc.get('special') else [])
            missing = [c for c in needed if c not in assets.columns]
            if missing:
                raise SystemExit(f'ERROR: column(s) {missing} not in {path.name}. Columns: {list(assets.columns)}')
            assets = assets[assets['asset_gva'].notna() & assets[svc['col']].notna()].copy().reset_index(drop=True)
            assets['value'] = assets[svc['col']].astype(float)
            assets['apothem_km'] = [utils.asset_apothem(s, scheme) / 1000 for s in assets['sector']]
            assets['special'] = is_special(assets[svc['special_col']].values, svc) if svc.get('special') else False
            bad = badness(assets['value'].values, svc)
            for scheme_key in consts.MAIN_CLASS_SCHEMES:
                scheme_cfg = consts.CLASS_SCHEMES[scheme_key]
                assets[f'score_{scheme_key}'] = -1
                assets[f'expected_high_{scheme_key}'] = np.nan
                for km, idx in assets.groupby('apothem_km').groups.items():
                    pos = np.asarray(idx)
                    assets.loc[idx, f'score_{scheme_key}'] = score(bad[pos], assets.loc[idx, 'special'].values,
                                                                   edges_of(edges, key, scheme_key, km),
                                                                   scheme_cfg['first_score'])
                    assets.loc[idx, f'expected_high_{scheme_key}'] = expected[(km, scheme_key)]
            assets.insert(0, 'scheme', scheme)
            assets.insert(0, 'service', key)
            frames.append(assets)

            main = consts.MAIN_SCHEME
            high = assets[f'score_{main}'] >= consts.HIGH_RISK_MIN
            expected_mean = assets[f'expected_high_{main}'].mean()
            print(f"\n[{key}/{scheme}] {len(assets):,} assets; high risk (scheme {main}, score >= "
                  f"{consts.HIGH_RISK_MIN}): {100 * high.mean():.1f}% of assets (landscapes: "
                  f"{100 * expected_mean:.1f}% -> {high.mean() / expected_mean:.2f}x), "
                  f"{100 * assets.loc[high, 'asset_gva'].sum() / assets['asset_gva'].sum():.1f}% of GVA, "
                  f"{100 * assets.loc[high, 'asset_cap'].sum() / assets['asset_cap'].sum():.1f}% of capital stock")
            if svc.get('special'):
                print(f"      deficit assets (score 5): {100 * assets['special'].mean():.1f}%")

    if not frames:
        raise SystemExit('Nothing scored.')
    table = pd.concat(frames, ignore_index=True)
    points = gpd.GeoDataFrame(table, geometry=gpd.points_from_xy(table['point_x'], table['point_y']),
                              crs=consts.WORK_CRS)
    joined = gpd.sjoin(points, provinces[['province', 'ccaa', 'geometry']], how='left', predicate='within').drop(
        columns=['index_right', 'geometry'], errors='ignore')
    columns = (['service', 'scheme', 'asset_id', 'sector', 'province', 'ccaa', 'apothem_km', 'value', 'special']
               + [f'score_{k}' for k in consts.MAIN_CLASS_SCHEMES]
               + [f'expected_high_{k}' for k in consts.MAIN_CLASS_SCHEMES]
               + ['asset_gva', 'asset_emp', 'asset_cap', 'point_x', 'point_y'])
    out = pd.DataFrame(joined)[columns]
    out.to_csv(folders.score / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv', index=False)
    pd.DataFrame(landscape_rows).to_csv(folders.score / 'landscape_high_share.csv', index=False)
    print(f"\n{int(out['province'].isna().sum()):,} asset rows outside the province layer (kept in national totals, "
          'left out of provincial tables)')
    print(f"Wrote asset_scores_{consts.SNAPSHOT_YEAR}.csv ({len(out):,} rows) and landscape_high_share.csv")


# =====================================================================================================================
# 05c Roll-ups
# =====================================================================================================================

def summary(group, scheme_key):
    """Summarise the assets of a group for one class scheme.

    Returns:
        Series with the GVA, employment, capital stock and asset shares at high risk, over-representation, mean scores and the
        share of GVA in the special class.
    """
    scores = group[f'score_{scheme_key}']
    high = scores >= consts.HIGH_RISK_MIN
    total_gva, total_emp, total_cap = group['asset_gva'].sum(), group['asset_emp'].sum(), group['asset_cap'].sum()
    expected = group[f'expected_high_{scheme_key}']
    return pd.Series({
        'n_assets': len(group), 'total_gva': total_gva, 'total_emp': total_emp, 'total_cap': total_cap,
        'high_gva': group.loc[high, 'asset_gva'].sum(),
        'high_gva_pct': 100 * group.loc[high, 'asset_gva'].sum() / total_gva if total_gva else np.nan,
        'high_emp_pct': 100 * group.loc[high, 'asset_emp'].sum() / total_emp if total_emp else np.nan,
        'high_cap_pct': 100 * group.loc[high, 'asset_cap'].sum() / total_cap if total_cap else np.nan,
        'high_assets_pct': 100 * high.mean() if len(group) else np.nan,
        'expected_high_pct': 100 * expected.mean(),
        'overrep_assets': high.mean() / expected.mean(),
        'overrep_gva': ((group.loc[high, 'asset_gva'].sum() / total_gva)
                        / np.average(expected, weights=group['asset_gva']) if total_gva else np.nan),
        'mean_score_gva_weighted': np.average(scores, weights=group['asset_gva']) if total_gva else np.nan,
        'mean_score_assets': scores.mean(),
        'special_gva_pct': (100 * group.loc[group['special'], 'asset_gva'].sum() / total_gva
                            if total_gva else np.nan),
    })


def rollup_tables(table, schemes, unit_col='hex_scheme'):
    """GVA, employment, capital stock and assets by score, and sector and province summaries.

    Args:
        table: Asset scores (one row per asset x service x unit, column 'scheme' = hexagon scheme or unit).
        schemes: Class schemes.
        unit_col: Name of the hexagon-scheme (or unit) column in the output.

    Returns:
        Tuple of DataFrames (by score, sector summary, province summary).
    """
    by_score, summaries, provinces = [], [], []
    for (service, scheme), group in table.groupby(['service', 'scheme'], sort=False):
        for scheme_key in schemes:
            for sector in consts.SECTORS_GVA + ['ALL']:
                g = group if sector == 'ALL' else group[group['sector'] == sector]
                if g.empty:
                    continue
                total_gva, total_emp, total_cap = g['asset_gva'].sum(), g['asset_emp'].sum(), g['asset_cap'].sum()
                t = g.groupby(f'score_{scheme_key}').agg(n=('asset_id', 'size'), gva=('asset_gva', 'sum'),
                                                         emp=('asset_emp', 'sum'),
                                                         cap=('asset_cap', 'sum')).reset_index()
                t = t.rename(columns={f'score_{scheme_key}': 'score'})
                t['gva_pct'], t['emp_pct'] = 100 * t['gva'] / total_gva, 100 * t['emp'] / total_emp
                t['cap_pct'] = 100 * t['cap'] / total_cap
                t['n_pct'] = 100 * t['n'] / len(g)
                t.insert(0, 'sector', sector)
                t.insert(0, 'class_scheme', scheme_key)
                t.insert(0, unit_col, scheme)
                t.insert(0, 'service', service)
                by_score.append(t)
                summaries.append(pd.concat([pd.Series({'service': service, unit_col: scheme,
                                                       'class_scheme': scheme_key, 'sector': sector}),
                                            summary(g, scheme_key)]))
            for province, g in group[group['province'].notna()].groupby('province'):
                provinces.append(pd.concat([pd.Series({'service': service, unit_col: scheme,
                                                       'class_scheme': scheme_key, 'province': province,
                                                       'ccaa': g['ccaa'].iloc[0]}), summary(g, scheme_key)]))
    return pd.concat(by_score, ignore_index=True), pd.DataFrame(summaries), pd.DataFrame(provinces)


def stage_rollups(folders):
    """05c: GVA, employment, capital stock and assets by score; sector and province summaries."""
    print('=' * 70)
    print('Step 05c roll-ups by risk score')
    print('=' * 70)
    path = folders.score / f'asset_scores_{consts.SNAPSHOT_YEAR}.csv'
    if not path.exists():
        raise SystemExit(f'ERROR: {path} not found; run 05b first.')
    table = pd.read_csv(path)
    table['special'] = table['special'].astype(str).str.lower().eq('true')
    folders.roll.mkdir(parents=True, exist_ok=True)
    by_score, sectors, provinces = rollup_tables(table, consts.MAIN_CLASS_SCHEMES)

    year = consts.SNAPSHOT_YEAR
    by_score.to_csv(folders.roll / f'sector_by_score_{year}.csv', index=False)
    sectors.to_csv(folders.roll / f'sector_summary_{year}.csv', index=False)
    provinces.to_csv(folders.roll / f'province_summary_{year}.csv', index=False)

    print(f'\n% of sector GVA at high risk (score >= {consts.HIGH_RISK_MIN}), all four sectors')
    t = sectors[sectors['sector'] == 'ALL'].pivot_table(index=['service', 'hex_scheme'], columns='class_scheme',
                                                        values='high_gva_pct')
    print(t.round(1).to_string())
    print(f'\nOver-representation, all four sectors (scheme {consts.MAIN_SCHEME}; 1.0 = random placement)')
    main = sectors[sectors['class_scheme'] == consts.MAIN_SCHEME]
    over = main.pivot_table(index=['service', 'hex_scheme'], columns='sector', values='overrep_assets')
    over = over[[c for c in consts.SECTORS_GVA + ['ALL'] if c in over.columns]]
    over.columns = [consts.SECTOR_SHORT.get(c, 'All') for c in over.columns]
    print(over.round(2).to_string())
    print(f'\nWrote sector_by_score_{year}.csv, sector_summary_{year}.csv, province_summary_{year}.csv')


# =====================================================================================================================
# 05d Figures
# =====================================================================================================================

def set_font():
    """Use Arial or a close sans-serif font."""
    preferred = ['Arial', 'Helvetica', 'Helvetica Neue', 'Nimbus Sans', 'Liberation Sans', 'DejaVu Sans']
    available = {f.name for f in font_manager.fontManager.ttflist}
    chosen = next((f for f in preferred if f in available), 'DejaVu Sans')
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': [chosen] + preferred,
                         'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'font.size': 7})
    print(f'  Font: {chosen}')


def save_figure(folders, fig, stem, dpi=FIG_DPI):
    """Save a figure as PNG."""
    folders.fig.mkdir(parents=True, exist_ok=True)
    fig.savefig(folders.fig / f'{stem}.png', dpi=dpi, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f'  Saved: {stem}')


def score_colors(scheme_key):
    """Ordinal ramp for the percentile classes (lightest step still >= 2:1 on white), plus the special colour."""
    scheme = consts.CLASS_SCHEMES[scheme_key]
    n = utils.n_classes(scheme_key)
    cmap = plt.get_cmap('Reds')
    out = {scheme['first_score'] + i: matplotlib.colors.to_hex(cmap(v)) for i, v in enumerate(np.linspace(0.33, 0.85, n))}
    out[consts.SPECIAL_SCORE] = SPECIAL_COLOR
    return out


def services_present(table):
    """Services of the table, in the order of ``consts.SERVICES``."""
    return [k for k in consts.SERVICES if k in set(table['service'])]


def legend_labels(scheme_key, present, services):
    """Class labels for a legend shared by several services (joined by service where the percentiles differ)."""
    specials = [special_label(services[s]) for s in present if services[s]['special']]
    special = specials[0] if specials else None
    per_service = {s: class_labels(scheme_key, special, s) for s in present}
    out = {}
    for score_value in per_service[present[0]]:
        texts = {}
        for s in present:
            texts.setdefault(per_service[s].get(score_value, ''), []).append(SERVICE_CODES.get(s, s))
        out[score_value] = (next(iter(texts)) if len(texts) == 1
                            else '; '.join(f"{', '.join(codes)}: {text}" for text, codes in texts.items()))
    return out


def fig_by_score(folders, services, by_score, hex_scheme, scheme_key, unit_col='hex_scheme'):
    """Stacked bars of the sector GVA by risk score, one panel per service."""
    data = by_score[(by_score[unit_col] == hex_scheme) & (by_score['class_scheme'] == scheme_key)]
    present = services_present(data)
    if not present:
        return
    colors = score_colors(scheme_key)
    rows = consts.SECTORS_GVA + ['ALL']
    labels_rows = [consts.SECTOR_SHORT[s] for s in consts.SECTORS_GVA] + ['All sectors']
    fig, axes = plt.subplots(1, len(present), figsize=(PNAS_DOUBLE, 0.9 + 0.22 * len(rows)), sharey=True,
                             squeeze=False)
    used = set()
    for j, (ax, service) in enumerate(zip(axes[0], present)):
        d = data[data['service'] == service]
        y = np.arange(len(rows))
        for i, sector in enumerate(rows):
            g = d[d['sector'] == sector].set_index('score')['gva_pct']
            left = 0.0
            for s in sorted(colors):
                width = float(g.get(s, 0.0))
                if width <= 0:
                    continue
                ax.barh(i, width, left=left, height=0.62, color=colors[s], edgecolor='white', linewidth=0.6,
                        hatch='////' if s == consts.SPECIAL_SCORE else None, zorder=3)
                used.add(s)
                left += width
            high = g[g.index >= consts.HIGH_RISK_MIN].sum()
            ax.text(101.5, i, f'{high:.0f}%', va='center', ha='left', fontsize=6, color=INK_SOFT)
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_yticks(y)
        ax.set_yticklabels(labels_rows)
        ax.invert_yaxis()
        ax.tick_params(axis='y', length=0)
        ax.grid(axis='x', color=GRID, linewidth=0.5, zorder=0)
        for spine in ('top', 'right', 'left'):
            ax.spines[spine].set_visible(False)
        ax.spines['bottom'].set_color('#c3c2b7')
        ax.set_title(f"{chr(97 + j)}  {services[service]['short']}", loc='left', fontsize=7.5, color=INK,
                     fontweight='bold')
        ax.set_xlabel('% of sector GVA', color=INK_SOFT)
    labels = legend_labels(scheme_key, present, services)
    handles = [Patch(facecolor=colors[s], edgecolor='white', hatch='////' if s == consts.SPECIAL_SCORE else None,
                     label=f'{s} {consts.RISK_NAMES[s]} · {labels[s]}') for s in sorted(colors) if s in used]
    fig.tight_layout(w_pad=2.5, rect=(0, 0.2, 1, 1))
    fig.legend(handles=handles, loc='lower center', ncol=len(handles) if len(handles) <= 4 else 3, frameon=False,
               fontsize=6, bbox_to_anchor=(0.5, -0.02),
               title=f"Risk score, scheme {consts.CLASS_SCHEMES[scheme_key]['label'].split(' (')[0]}  ·  "
                     f'number right of each bar = % GVA at score ≥ {consts.HIGH_RISK_MIN}', title_fontsize=6.5)
    if unit_col != 'hex_scheme':
        fig.suptitle(utils.scheme_label(hex_scheme), x=0.01, ha='left', fontsize=8, fontweight='bold', y=1.02)
    save_figure(folders, fig, f'fig_gva_by_score_{hex_scheme}_{scheme_key}')


def fig_sensitivity(folders, services, sectors):
    """Dot plot of the % of GVA at high risk under the class schemes of ``consts.MAIN_CLASS_SCHEMES``."""
    d = sectors[sectors['sector'] == 'ALL']
    present = services_present(d)
    if not present:
        return
    fig, axes = plt.subplots(1, len(consts.HEX_SCHEMES), figsize=(PNAS_DOUBLE, 0.8 + 0.32 * len(present)),
                             sharey=True, squeeze=False)
    y = np.arange(len(present))
    schemes = consts.MAIN_CLASS_SCHEMES
    offset = dict(zip(schemes, np.linspace(-0.24, 0.24, len(schemes))))
    for j, (ax, hex_scheme) in enumerate(zip(axes[0], consts.HEX_SCHEMES)):
        dd = d[d['hex_scheme'] == hex_scheme]
        for i, service in enumerate(present):
            r = dd[dd['service'] == service].set_index('class_scheme')
            values = [r.loc[k, 'high_gva_pct'] for k in schemes if k in r.index]
            if values:
                ax.plot([min(values), max(values)], [i, i], color=GRID, linewidth=3, solid_capstyle='round', zorder=1)
            for k in schemes:
                if k in r.index:
                    ax.scatter(r.loc[k, 'high_gva_pct'], i + offset[k], s=22, marker=SCHEME_MARKERS[k],
                               color=SCHEME_COLORS[k], edgecolor='white', linewidth=0.6, zorder=3)
        ax.set_yticks(y)
        ax.set_yticklabels([services[s]['short'] for s in present])
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.grid(axis='x', color=GRID, linewidth=0.5, zorder=0)
        ax.tick_params(axis='y', length=0)
        for spine in ('top', 'right', 'left'):
            ax.spines[spine].set_visible(False)
        ax.set_xlabel(f'% of GVA at high risk (score ≥ {consts.HIGH_RISK_MIN}), all sectors', color=INK_SOFT)
        ax.set_title(f'{chr(97 + j)}  {utils.scheme_label(hex_scheme)}', loc='left', fontsize=7.5,
                     fontweight='bold', color=INK)
    handles = [Line2D([], [], marker=SCHEME_MARKERS[k], linestyle='', color=SCHEME_COLORS[k], markersize=5,
                      label=consts.CLASS_SCHEMES[k]['label'].split(' (')[0]) for k in schemes]
    fig.tight_layout(w_pad=2.5, rect=(0, 0.14, 1, 1))
    fig.legend(handles=handles, loc='lower center', ncol=len(handles), frameon=False, fontsize=6.5,
               bbox_to_anchor=(0.5, 0.0))
    fig.text(0.5, -0.04, 'B and C share the same top class (worst 20% of landscapes), so their high-risk shares are '
             'identical by construction; D flags the worst 5% of the heavy-tailed indicators and equals B for the '
             'symmetric one.', ha='center', fontsize=5.5, color=INK_SOFT)
    save_figure(folders, fig, 'fig_sensitivity_high_risk')


PROV_METRICS = {
    'mean_score': ('mean_score_gva_weighted', 'Risk class of the GVA-weighted mean score'),
    'high_risk_pct': ('high_gva_pct', f'% of provincial GVA at high risk (score ≥ {consts.HIGH_RISK_MIN})'),
    'high_assets_pct': ('high_assets_pct', f'% of provincial assets at high risk (score ≥ {consts.HIGH_RISK_MIN})'),
}


def province_classes(values, metric, scheme_key, has_special):
    """Values -> (class index per province, [(label, colour), ...])."""
    values = np.asarray(values, dtype=float)
    if metric == 'mean_score':
        scheme = consts.CLASS_SCHEMES[scheme_key]
        low = scheme['first_score']
        high = consts.SPECIAL_SCORE if has_special else low + utils.n_classes(scheme_key) - 1
        colors = score_colors(scheme_key)
        levels = list(range(low, high + 1))
        k = np.clip(np.rint(values), low, high)
        index = np.where(np.isfinite(values), k - low, -1).astype(int)
        legend = [(f"{consts.RISK_NAMES[s]} ({s}{', deficit' if s == consts.SPECIAL_SCORE else ''})", colors[s])
                  for s in levels]
    else:
        n = len(PCT_BINS) - 1
        ramp = [matplotlib.colors.to_hex(plt.get_cmap('Reds')(x)) for x in np.linspace(0.15, 0.9, n)]
        index = np.where(np.isfinite(values), np.digitize(values, PCT_BINS[1:-1]), -1)
        legend = [(f'{PCT_BINS[i]:.0f}–{min(PCT_BINS[i + 1], 100):.0f}%', ramp[i]) for i in range(n)]
    return index, legend


def fig_province(folders, services, province_table, sectors, hex_scheme, scheme_key, metric, unit_col='hex_scheme'):
    """Provincial maps of a risk metric, one panel per service."""
    d = province_table[(province_table[unit_col] == hex_scheme) & (province_table['class_scheme'] == scheme_key)]
    present = services_present(d)
    if not present:
        return
    column, label = PROV_METRICS[metric]
    provinces = utils.load_provinces()
    spain, neighbours, view_box = utils.map_layers()
    special = sectors[(sectors[unit_col] == hex_scheme) & (sectors['class_scheme'] == scheme_key)
                      & sectors['service'].isin(present)]['special_gva_pct']
    has_special = bool((special.fillna(0) > 0).any())
    n = len(present)
    fig, axes = plt.subplots(1, n, figsize=(PNAS_DOUBLE, PNAS_DOUBLE / n * 0.85 + 0.5), squeeze=False)
    legend = None
    for j, (ax, service) in enumerate(zip(axes[0], present)):
        merged = provinces.merge(d[d['service'] == service][['province', column, 'n_assets']], on='province',
                                 how='left').to_crs(consts.PLOT_CRS)
        values = merged[column].where(merged['n_assets'].fillna(0) >= consts.MIN_PROV_ASSETS)
        index, legend = province_classes(values, metric, scheme_key, has_special)
        merged['_c'] = [legend[i][1] if i >= 0 else NO_DATA for i in index]
        merged.plot(ax=ax, color=merged['_c'], edgecolor='white', linewidth=0.3, zorder=4)
        utils.decorate_map(ax, neighbours, spain, view_box, labels=False, compass=False, scalebar=(j == n - 1),
                           compact=True)
        title = services[service]['short']
        ax.set_title(f'{chr(97 + j)}  {title}', loc='left', fontsize=7 if len(title) > 26 else 7.5,
                     fontweight='bold', color=INK)
    handles = [Patch(facecolor=c, edgecolor='white', label=t) for t, c in legend]
    handles.append(Patch(facecolor=NO_DATA, edgecolor='white', label=f'< {consts.MIN_PROV_ASSETS} assets'))
    fig.subplots_adjust(wspace=0.05)
    fig.canvas.draw()
    y0 = min(ax.get_position().y0 for ax in axes[0])
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, y0 - 0.01), ncol=len(handles), frameon=False,
               fontsize=6, handlelength=1.4, columnspacing=1.0,
               title=f'{label} — scheme {scheme_key}, {utils.scheme_label(hex_scheme)}', title_fontsize=6.5)
    save_figure(folders, fig, f'fig_province_{metric}_{hex_scheme}_{scheme_key}', dpi=consts.DPI)


def stage_figures(services, folders):
    """05d: figures of the risk classes."""
    print('=' * 70)
    print('Step 05d risk-class figures')
    print('=' * 70)
    set_font()
    year = consts.SNAPSHOT_YEAR
    by_score = pd.read_csv(folders.roll / f'sector_by_score_{year}.csv')
    sectors = pd.read_csv(folders.roll / f'sector_summary_{year}.csv')
    provinces = pd.read_csv(folders.roll / f'province_summary_{year}.csv')
    for hex_scheme in consts.HEX_SCHEMES:
        for scheme_key in consts.MAIN_CLASS_SCHEMES:
            fig_by_score(folders, services, by_score, hex_scheme, scheme_key)
    fig_sensitivity(folders, services, sectors)
    for metric in PROV_METRICS:
        fig_province(folders, services, provinces, sectors, 'uniform', consts.MAIN_SCHEME, metric)
    print(f'\nMain text: fig_gva_by_score_uniform_{consts.MAIN_SCHEME} and '
          f'fig_province_high_risk_pct_uniform_{consts.MAIN_SCHEME} (suggested)')
    print('Appendix : the other fig_gva_by_score_* and fig_sensitivity_high_risk')
    print(f'Done. Figures in: {folders.fig}')


# =====================================================================================================================
# Run
# =====================================================================================================================

def run(run_dir, stages='abcd'):
    """Run the risk-class step on the results of a run folder.

    Args:
        run_dir: Run folder that holds, for every enabled service, the outputs of step 03 (asset tables).
        stages: Which stages to run, in order: 'a' landscapes and edges (slow), 'b' scores, 'c' roll-ups,
            'd' figures. Changing the class schemes or ``HIGH_RISK_MIN`` needs 'bcd' only.
    """
    services = risk_services(run_dir)
    folders = Folders(run_dir)
    if 'a' in stages:
        stage_landscapes(services, folders)
    if 'b' in stages:
        stage_scores(services, folders)
    if 'c' in stages:
        stage_rollups(folders)
    if 'd' in stages:
        stage_figures(services, folders)
