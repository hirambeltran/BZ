library(data.table)
library(future)
library(furrr)



## ---------------------------------------------------------------------------
## Bootstrap confidence intervals for e(70), S(70->100), their annual changes,
## changes in annual change (acceleration/deceleration), and blue zone vs
## comparator differences.
##
## Corrects the earlier method: CIs for annual changes are now percentiles of
## the per-replicate quantity, not a regression on pooled bootstrap draws
## (which gave the SE of the mean across replicates, ~sqrt(1000) too narrow).
## ---------------------------------------------------------------------------

## ---- Settings ---------------------------------------------------------------
#INPUT     <- "deaths_exposures.csv"   # long file, one row per population x sex x period x age (see below)
OUT_DIR   <- "bootstrap_output"
N_BOOT    <- 1000L
SEED      <- 20261130L
FIRST_AGE <- 70L
S_AGE     <- 100L                     # S(70 -> S_AGE)
OPEN_AGE  <- 100L                     # ages >= OPEN_AGE pooled into the open interval; must be >= S_AGE
A_X       <- 0.5                      # fraction of the year lived by those dying (closed ages)
CHUNK     <- 50L                      # replicates per parallel task
KEYS      <- c("site", "role", "sex", "period")

## Input columns (names must match):
##   site      analysis unit the row belongs to: "Sardinia", "Okinawa", "Nicoya"
##   role      "bz" (blue zone), "country", or "composite"
##   country   optional; for composite rows, one row per contributing country
##             (France, Hong Kong, Japan) - they are pooled below
##   sex       "Men" / "Women"
##   period    period label, e.g. "1997-2001" or "2001"
##   t_mid     central calendar year of the period (numeric), e.g. 1999
##   age       single year of age, FIRST_AGE and above
##   deaths    deaths D_x in the period (summed over the window's years)
##   exposure  person-years E_x in the period (summed over the window's years)

dir.create(OUT_DIR, showWarnings = FALSE)

## ---- Data -------------------------------------------------------------------
#dt <- fread(INPUT)
dt <- readRDS("Data/blue_zones_dataset.rds")
dt[, age := as.integer(age)]

# Pool the open interval and, for the composite, the three countries:
# composite m_x = sum of deaths / sum of exposures (reconstructed life table)
dt <- dt[age >= FIRST_AGE][
  , age := pmin(age, OPEN_AGE)][
  , .(deaths = sum(deaths), exposure = sum(exposure)), by = c(KEYS, "t_mid", "age")]

dt[, m_obs := fifelse(exposure > 0, deaths / exposure, 0)]
setkeyv(dt, c(KEYS, "age"))

stopifnot(dt[, .(ok = min(age) == FIRST_AGE & max(age) == OPEN_AGE & .N == OPEN_AGE - FIRST_AGE + 1L),
             by = KEYS][, all(ok)])

## ---- Life table (vectorised by group) -------------------------------------
# lt must have KEYS, rep, age, mx; returns one row per group with e70 and S(70->S_AGE)
life_table <- function(lt) {
  by <- c(KEYS, "t_mid", "rep")
  setorderv(lt, c(by, "age"))
  lt[, open := age == OPEN_AGE][
    , qx := fifelse(open, 1, pmin(1, mx / (1 + (1 - A_X) * mx)))][
    , lx := shift(cumprod(1 - qx), fill = 1), by = by][          # l70 = 1
    , Lx := fifelse(open, lx / mx, lx - (1 - A_X) * lx * qx)][   # L_x = l_x - (1 - a_x) d_x; open: l_x / m_x
    , Tx := rev(cumsum(rev(Lx))), by = by]
  lt[, .(e70 = Tx[age == FIRST_AGE] / lx[age == FIRST_AGE],
         S70_100 = 100 * lx[age == S_AGE] / lx[age == FIRST_AGE]),   # percent
     by = by]
}


life_table(dt[])

## ---- Observed (point) estimates -------------------------------------------
obs <- life_table(copy(dt)[, `:=`(rep = 0L, mx = m_obs)])

## ---- Bootstrap: Poisson resampling of deaths, exposure held fixed -----------
boot_chunk <- function(reps, base) {
  b <- base[rep(seq_len(.N), times = length(reps))][
    , rep := rep(reps, each = nrow(base))][
    , deaths_b := rpois(.N, deaths)][
    , mx := fifelse(exposure > 0, deaths_b / exposure, 0)][
    # a resampled open interval with zero deaths would give L_open = Inf:
    # fall back to the observed open-interval rate for that population
    age == OPEN_AGE & mx == 0, mx := m_obs]
  life_table(b)
}

plan(multisession, workers = max(1L, availableCores() - 1L))
chunks <- split(seq_len(N_BOOT), ceiling(seq_len(N_BOOT) / CHUNK))
# future_map + rbindlist rather than future_map_dfr, which needs dplyr
boot <- rbindlist(future_map(chunks, boot_chunk, base = dt,
                             .options = furrr_options(seed = SEED)))   # reproducible parallel RNG streams
plan(sequential)

## ---- Long format: one row per indicator value ---------------------------------
ind <- melt(rbind(obs, boot), id.vars = c(KEYS, "t_mid", "rep"),
            variable.name = "indicator", value.name = "value")
ind <- ind[is.finite(value)]
setorderv(ind, c("site", "role", "sex", "indicator", "rep", "t_mid"))

## ---- Annual change and change in annual change -----------------------------
# delta = (I_k - I_{k-1}) / (t_k - t_{k-1}); units: percentage points/yr (S), years/yr (e70)
TR <- c("site", "role", "sex", "indicator", "rep")
ind[, `:=`(delta = (value - shift(value)) / (t_mid - shift(t_mid)),
           interval = paste0(shift(period), " to ", period)), by = TR][
  , accel := delta - shift(delta), by = TR]          # >0 acceleration, <0 deceleration

## ---- Summaries: point estimate (rep 0) + bootstrap percentile CI ------------
summarise_ci <- function(x, cols, by) {
  pt <- x[rep == 0L, c(by, cols), with = FALSE]
  ci <- x[rep > 0L, unlist(lapply(.SD, function(v)
          list(lo = quantile(v, 0.025, na.rm = TRUE, names = FALSE),
               hi = quantile(v, 0.975, na.rm = TRUE, names = FALSE))), recursive = FALSE),
          by = by, .SDcols = cols]
  setkeyv(pt, by); setkeyv(ci, by)
  out <- ci[pt]
  # flag whether the 95% CI excludes zero (only meaningful for changes and differences)
  for (cc in cols) out[, paste0(cc, ".sig") := get(paste0(cc, ".lo")) > 0 | get(paste0(cc, ".hi")) < 0]
  out[]
}

levels_tab <- summarise_ci(ind, "value", c("site", "role", "sex", "indicator", "period", "t_mid"))
levels_tab[, value.sig := NULL]

change_tab <- summarise_ci(ind[!is.na(delta)], "delta",
                           c("site", "role", "sex", "indicator", "interval"))
accel_tab  <- summarise_ci(ind[!is.na(accel)], "accel",
                           c("site", "role", "sex", "indicator", "interval"))

## ---- Blue zone vs comparator, within replicate ------------------------------
# Replicates are independent across populations, so pairing by replicate index
# gives the bootstrap distribution of the difference.
w <- dcast(ind, site + sex + indicator + period + t_mid + rep ~ role, value.var = "value")
w[, `:=`(diff_country   = bz - country,
         diff_composite = bz - composite,
         ratio_country  = bz / country,
         ratio_composite = bz / composite)]
diff_tab <- summarise_ci(w, c("diff_country", "diff_composite"),
                         c("site", "sex", "indicator", "period", "t_mid"))
ratio_tab <- summarise_ci(w, c("ratio_country", "ratio_composite"),
                          c("site", "sex", "indicator", "period", "t_mid"))
ratio_tab[, c("ratio_country.sig", "ratio_composite.sig") := NULL]   # zero test not meaningful for ratios

# Retained advantage (criterion proposed in Methods): distinguishably above BOTH comparators
diff_tab[, retains_advantage := diff_country.lo > 0 & diff_composite.lo > 0]

## ---- Write --------------------------------------------------------------------
fwrite(levels_tab, file.path(OUT_DIR, "levels_with_CI.csv"))
fwrite(change_tab, file.path(OUT_DIR, "annual_change_with_CI.csv"))
fwrite(accel_tab,  file.path(OUT_DIR, "change_in_annual_change_with_CI.csv"))
fwrite(diff_tab,   file.path(OUT_DIR, "bz_minus_comparator_with_CI.csv"))
fwrite(ratio_tab,  file.path(OUT_DIR, "bz_over_comparator_with_CI.csv"))
