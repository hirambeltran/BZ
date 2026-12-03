# Blue-zones bootstrap

Efficient bootstrap of e70 and S(70→100) for the blue zones (Sardinia,
Okinawa, Nicoya) versus their countries and a composite (France + Japan + Hong Kong) with slope confidence intervals using a linear regression approach on the bootstrap distribution, as well as confidence intervals from the bootstrap percentile distribution.

## Layout

- `R/build_data_inputs.R` — rebuilds (deaths, exposure) at ages 70–100
  and the observed life-table values from the raw files in `data/`,
  following the original bootstrap files exactly (Italy restricted to
  1990:2019, so its 1987–1991 window sums only 1990–1991; HMD 110+ and
  Sardinia age 102 summed into age 100). Writes `output/inputs.rds` and
  `output/obs.rds`.
- `R/bootstrap_blue_zones_updated.R` — the bootstrap. Run after the step
  above. Writes the summary tables and `Table_1.xlsx` / `Table_2.xlsx`
  into `output/`.
  `Data/blue_zones_dataset.rds` (the November dataset, not included here);
  the reproducible pipeline is the other two scripts.
- `data/` — the raw files: HMD/JMD 1x1 Deaths/Exposures and life tables
  (France, Hong Kong, Japan, Italy, Okinawa), the Nicoya and Costa Rica
  life-table csvs, and the Sardinia life-table workbook.

## Run

From the repository root:

```sh
Rscript R/build_data_inputs.R
Rscript R/bootstrap_blue_zones_updated.R
```

Default slope CIs are bootstrap percentiles. 
Additionally, to create bootstrap CIs using a regression-based approach, do the following:

```sh
BOOTSTRAP_CI_SLOPE=lm BOOTSTRAP_OUT_DIR=output_lm Rscript R/bootstrap_blue_zones_updated.R
```
