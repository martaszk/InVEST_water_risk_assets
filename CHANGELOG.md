# Changelog

## 1.0.0 (first public release)

The pipeline of the article, in one code base (`run.py`, steps 00–07). Method and use: [README.md](README.md) and
the docstring at the top of each step.

### Differences from the original analysis

The pipeline replaces an earlier set of per-service scripts (one copy per service, not included). It was first
checked to reproduce their tables exactly (all CSV tables of the four services and of the risk
classes byte-identical; step 02 recomputed for a sample of assets agreed to a relative difference below 1e-12). The
following changes were then made on
purpose, so the results differ from that original analysis:

- **Pixels in a hexagon** (step 02): a pixel belongs to an asset hexagon when its centre lies inside it
  (`ALL_TOUCHED = False`), the same rule as the landscape hexagons of step 05. The original used every pixel the
  hexagon touches (about 5% more pixels for a 1 km hexagon at 26 m, 1% for 5 km).
- **Avoided erosion** (steps 00 and 05): sealed surfaces are set to 0 avoided erosion and water bodies to nodata, and
  the landscape hexagons are read from this corrected raster, the same raster as the asset values. The original
  ranked the corrected asset values against landscapes of the raw raster.
- **Risk classes are the only risk result.** The original yes/no exposure (hexagon mean beyond a national pixel
  percentile) is removed: a pixel percentile does not split landscapes of the hexagon size at that percentile
  (e.g. 3–6% of the runoff retention landscapes, not 25%, fall below the pixel p25), so the exposed shares had no
  meaningful reference.
- **No 0–1 score.** The normalised score is removed; the classes are percentiles of the raw landscape means, which a
  linear rescaling would not reorder.
- **Class schemes.** The Aqueduct-style thresholds (10th, 20th, 40th, 80th percentile; scheme C) are the main scheme,
  with high risk = score ≥ 3 (high and extremely high, the worst 60% of the landscapes). Quartiles, quintiles and
  the WWF Water Risk Filter style (scheme D) are sensitivity checks.
- **Spatial unit** (step 06, new): the risk classes are repeated with asset hexagons of 0.5, 1 and 2 km and with
  HydroBASINS basins of level 7 and 6, each ranked against units of the same kind.
- **Assets and exposure.** One asset register (`input/assets/asset_register_18Nov26.csv`, 18,747 assets) replaces
  four location files and a separate GVA workbook; assets are joined on `asset_id`. Net capital stock (2022) is
  reported next to GVA and employment (2023).
- **Article figures** (step 07, new) and the per-asset export for data users (step 06c).
- **Checks** (`validate.py`, new) run at the end of every run; every run records its settings, command, git commit
  and package versions in `run_settings.yaml`.
