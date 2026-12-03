# Blue-zones bootstrap

Efficient bootstrap of e70 and S(70→100) for the blue zones (Sardinia,
Okinawa, Nicoya) versus their countries and a France + Japan + Hong Kong
composite, using exactly the data and life-table construction of the
original code, with slope confidence intervals from the bootstrap
percentile distribution.

## Layout

- `R/build_faithful_inputs.R` — rebuilds (deaths, exposure) at ages 70–100
  and the observed life-table values from the raw files in `data/`,
  following the original bootstrap files exactly (Italy restricted to
  1990:2019, so its 1987–1991 window sums only 1990–1991; HMD 110+ and
  Sardinia age 102 summed into age 100). Writes `output/inputs.rds` and
  `output/obs.rds`.
- `R/bootstrap_blue_zones_updated.R` — the bootstrap. Run after the step
  above. Writes the summary tables and `Table_1.xlsx` / `Table_2.xlsx`
  into `output/`.
- `R/bootstrap_blue_zones_Claude.R` — the original efficient bootstrap
  this is based on, kept for reference. It reads
  `Data/blue_zones_dataset.rds` (the November dataset, not included here);
  the reproducible pipeline is the other two scripts.
- `data/` — the raw files: HMD/JMD 1x1 Deaths/Exposures and life tables
  (France, Hong Kong, Japan, Italy, Okinawa), the Nicoya and Costa Rica
  life-table csvs, and the Sardinia life-table workbook.

## Run

From the repository root:

```sh
Rscript R/build_faithful_inputs.R
Rscript R/bootstrap_blue_zones_updated.R
```

Default slope CIs are bootstrap percentiles. To reproduce the original
code's lm-based slope CIs instead:

```sh
BOOTSTRAP_CI_SLOPE=lm BOOTSTRAP_OUT_DIR=output_lm Rscript R/bootstrap_blue_zones_updated.R
```

## Verification

With `CI_SLOPE=lm` the updated script reproduces the original code's
summary tables to ~1e-14 (points, level CIs, slope CIs, p-values) for
every block except Okinawa/Japan-country, where the Japan files here are
a newer vintage than the ones behind the original outputs (deaths differ
by up to 48 per cell, ~0.1%; levels differ by at most 0.018pp / 0.009y,
slopes by at most 0.0018). Percentile slope CIs are on average 22x wider
than the lm CIs (range 6–34x); with percentiles, slope CIs excluding zero
are S: blue zone 3/18, country 15/18, composite 18/18; e70: blue zone
10/18, country 18/18, composite 18/18. Two findings about the original
code: the empirically estimated ax is dead code (the combining function
overwrites ax = 0.5 and the life table never uses it), and the qx = 1
wherever mx = 0 branch is real (Sardinia Women 1987–1991 has zero deaths
at ages 98–99, so its observed S is 0 while its bootstrap mean is 7.86%).
