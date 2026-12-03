## build_faithful_inputs.R — rebuild the bootstrap inputs exactly as the
## original code does (Boortstrap_CI_ex_computation_*.R + function_analysis_all.r
## / function_analysis_all2.r + function_combining_lifetables.R, in
## original_code/), from the raw files in data/.
##
## The point of this script is the DATA: the original files build their
## (deaths, exposure) inputs from the raw sources with their own year
## restrictions and top-coding, and those inputs differ from
## blue_zones_dataset.csv in three places (see the comparison at the end):
##   1. Italy is restricted to years 1990:2019, so its 1987-1991 window sums
##      only 1990-1991 (the dataset sums 1987-1991).
##   2. The HMD 110+ open interval is summed into age 100 (the dataset
##      drops it).
##   3. Sardinia age 102 is summed into age 100 (the dataset drops it).
## The bootstrap itself (bootstrap_faithful.R) uses only the (deaths,
## exposure) table built here, plus the observed per-period life-table values
## (ex70_obs, S_obs) built here by the same construction the original uses
## for its per.lts object.
##
## Run from this folder. Writes output/inputs.rds, output/obs.rds and
## output/comparison_vs_dataset.csv.

if (dir.exists("~/workspace/R-library")) {
  .libPaths(c("~/workspace/R-library", .libPaths()))
}
suppressMessages({ library(data.table); library(readxl) })

DATA <- "data"
OUT  <- "output"
dir.create(OUT, showWarnings = FALSE)

FIRST_AGE <- 70L
TOP_AGE   <- 100L

## Periods: label, calendar years in the window, t_mid (window midpoint).
PERIODS <- list(
  Sardinia = list(
    list(label = "1987-1991", years = 1987:1991, t_mid = 1989),
    list(label = "1997-2001", years = 1997:2001, t_mid = 1999),
    list(label = "2008-2012", years = 2008:2012, t_mid = 2010),
    list(label = "2015-2019", years = 2015:2019, t_mid = 2017)),
  Okinawa = list(
    list(label = "1991", years = 1991, t_mid = 1991),
    list(label = "2001", years = 2001, t_mid = 2001),
    list(label = "2010", years = 2010, t_mid = 2010),
    list(label = "2019", years = 2019, t_mid = 2019)),
  Nicoya = list(
    list(label = "1995-1999", years = 1995:1999, t_mid = 1997),
    list(label = "2005-2009", years = 2005:2009, t_mid = 2007),
    list(label = "2008-2012", years = 2008:2012, t_mid = 2010),
    list(label = "2015-2019", years = 2015:2019, t_mid = 2017)))
GAPS <- list(Sardinia = c(10, 11, 7), Okinawa = c(10, 9, 9), Nicoya = c(10, 3, 7))
COUNTRY_OF <- c(Sardinia = "Italy", Okinawa = "Japan", Nicoya = "Costa Rica")

## ---- combinining.fnc, as written (function_combining_lifetables.R) --------
## Only deaths/popjul are used. ax is set to 0.5; qx = 1 at 100 and qx = 1
## wherever mx == 0 (that branch is the original's, kept verbatim); Lx at
## 100 is lx/mx (0.5 if mx == 0); closed ages use Lx = lx_next + 0.5*dx.
combinining_lt <- function(d) {
  d <- copy(d[age >= FIRST_AGE])
  tmp <- d[age < TOP_AGE, .(deaths = sum(deaths), pop = sum(popjul)), by = c("male", "age")]
  tmp2 <- d[age >= TOP_AGE, .(age = TOP_AGE, deaths = sum(deaths), pop = sum(popjul)), by = "male"]
  d <- rbind(tmp, tmp2)
  setorder(d, male, age)
  d[, mx := fifelse(deaths == 0, 0, deaths / pop)]
  d[, nx := c(diff(age), 0.5), by = "male"]
  d[, ax := 0.5]
  d[, qx := fifelse(age == TOP_AGE, 1, fifelse(mx == 0, 1, nx * mx / (1 + (1 - ax) * mx))), by = "male"]
  d[, px := 1 - qx]
  d[, Sx := c(1, cumprod(px)[-length(nx)]), by = "male"]
  d[, lx := Sx * 100000, by = "male"]
  d[, dx := lx * qx, by = "male"]
  d[, Lx := fifelse(age == TOP_AGE, fifelse(mx == 0, ax, lx / mx),
                    shift(lx, type = "lead") + ax * dx), by = "male"]
  d[, Tx := rev(cumsum(rev(Lx))), by = "male"]
  d[, ex := Tx / lx]
  d[]
}

## ---- readers ---------------------------------------------------------------
## HMD 1x1 Deaths / Exposures: Year, Age, Female, Male, Total.
## The file's Age column ends in "110+" (the open interval); as in the
## original code, age is assigned by row order (0:110 within each Year) after
## checking the file's own Age labels run 0..109, "110+".
read_hmd_de <- function(path, years) {
  x <- fread(file.path(DATA, path), skip = 2)
  stopifnot(all(c("Year", "Age", "Female", "Male") %in% names(x)))
  x <- x[Year %in% years]
  x[, Age := as.character(Age)]
  x[, ok := identical(Age, c(as.character(0:109), "110+")), by = "Year"]
  stopifnot(all(x$ok))
  x[, age := rep(0:110, times = .N / 111L), by = "Year"]
  x[, Age := NULL]
  melt(x, id.vars = c("Year", "age"), measure.vars = c("Female", "Male"),
       variable.name = "sex", value.name = "v")[
    , .(year = Year, age = as.integer(age), male = fifelse(sex == "Male", 1L, 0L), v)]
}
## HMD 1x1 life tables (fltper/mltper): Year, Age, mx, qx, ax, lx, dx, Lx, Tx, ex.
read_hmd_lt <- function(path, years) {
  x <- fread(file.path(DATA, path), skip = 2)
  stopifnot(all(c("Year", "Age", "mx", "qx", "ex") %in% names(x)))
  x <- x[Year %in% years]
  x[, Age := as.character(Age)]
  x[, ok := identical(Age, c(as.character(0:109), "110+")), by = "Year"]
  stopifnot(all(x$ok))
  x[, age := rep(0:110, times = .N / 111L), by = "Year"]
  x[, .(year = Year, age = as.integer(age), mx, qx, ex)]
}

## Sum single-year rows into (male, age 70..100) period totals, top-coding
## ages >= 100 into 100 (including the HMD 110+ open interval and Sardinia
## age 102, as the original code does). Input: year, age, male, deaths, pop.
period_totals <- function(d, periods) {
  d <- copy(d[age >= FIRST_AGE])[, age := pmin(age, TOP_AGE)]
  rbindlist(lapply(periods, function(p) {
    d[year %in% p$years,
      .(deaths = sum(deaths), exposure = sum(pop)),
      by = c("male", "age")][
      , `:=`(period = p$label, t_mid = p$t_mid)]
  }))
}

## Observed per-period life-table values, combinining.fnc construction.
per_lts_obs <- function(d, periods) {
  rbindlist(lapply(periods, function(p) {
    lt <- combinining_lt(d[year %in% p$years, .(male, age, deaths, popjul = pop)])
    lt[age %in% c(FIRST_AGE, TOP_AGE),
       .(male, age, ex, Sx)][, `:=`(period = p$label, t_mid = p$t_mid)]
  }))
}

## ---- Nicoya / Costa Rica (life-table csvs) ----------------------------------
read_lfetab <- function(path) {
  x <- fread(file.path(DATA, path))
  stopifnot(all(c("male", "year", "age", "deaths", "popjul") %in% names(x)))
  x[, .(year, age = as.integer(age), male, deaths, pop = popjul)]
}
nic <- read_lfetab("nicoya-lfetabs-1970-2019.csv")
cr  <- read_lfetab("CostaRica-lfetabs-1970-2019.csv")

## ---- Sardinia (workbook, sheets 1989-2019, ages 70-102) --------------------
sar <- rbindlist(lapply(1989:2019, function(yr) {
  rbind(
    data.table(readxl::read_xlsx(file.path(DATA, "Sardinia_BZ_life_tables.xlsx"),
                      sheet = paste0("Males ", yr), range = "A1:I34")[, c("deaths", "exposure")])[
                      , `:=`(age = 70:102, year = yr, male = 1L)],
    data.table(readxl::read_xlsx(file.path(DATA, "Sardinia_BZ_life_tables.xlsx"),
                      sheet = paste0("Females ", yr), range = "A1:I34")[, c("deaths", "exposure")])[
                      , `:=`(age = 70:102, year = yr, male = 0L)])
}))
sar[, age := as.integer(age)]   # the sheet's own age column is character ("102+" is the open interval)
stopifnot(sar[, min(age) == 70L & max(age) == 102L])
setnames(sar, "exposure", "pop")

## ---- Italy (HMD, years 1990:2019) -------------------------------------------
ita_d <- read_hmd_de("Italy_Deaths_1x1.txt", 1990:2019)
ita_e <- read_hmd_de("Italy_Exposures_1x1.txt", 1990:2019)
ita <- merge(ita_d[, .(year, age, male, deaths = v)],
             ita_e[, .(year, age, male, pop = v)], by = c("year", "age", "male"))

## ---- Okinawa / Japan (HMD, years 1990:2019) ---------------------------------
oki_d <- read_hmd_de("Okinawa_Deaths_1x1.txt", 1990:2019)
oki_e <- read_hmd_de("Okinawa_Exposures_1x1.txt", 1990:2019)
oki <- merge(oki_d[, .(year, age, male, deaths = v)],
             oki_e[, .(year, age, male, pop = v)], by = c("year", "age", "male"))
jpn_d <- read_hmd_de("JPN_Deaths_1x1.txt", 1990:2019)
jpn_e <- read_hmd_de("JPN_Exposures_1x1.txt", 1990:2019)
jpn <- merge(jpn_d[, .(year, age, male, deaths = v)],
             jpn_e[, .(year, age, male, pop = v)], by = c("year", "age", "male"))
## Observed values for Okinawa/Japan come from the HMD life tables directly
## (no combinining.fnc): ex at 70, and Sx at 100 recomputed from px = 1 - qx.
oki_lt <- rbind(read_hmd_lt("Okinawa_fltper_1x1.txt", 1990:2019)[, male := 0L],
                read_hmd_lt("Okinawa_mltper_1x1.txt", 1990:2019)[, male := 1L])
jpn_lt <- rbind(read_hmd_lt("JPN_fltper_1x1.txt", 1990:2019)[, male := 0L],
                read_hmd_lt("JPN_mltper_1x1.txt", 1990:2019)[, male := 1L])
hmd_obs <- function(lt, periods) {
  rbindlist(lapply(periods, function(p) {
    x <- lt[year %in% p$years & age >= FIRST_AGE & age <= TOP_AGE]
    x[, px := 1 - qx]
    x[, Sx := c(1, cumprod(px)[-length(px)]), by = "male"]
    x[age %in% c(FIRST_AGE, TOP_AGE), .(male, age, ex, Sx)][
      , `:=`(period = p$label, t_mid = p$t_mid)]
  }))
}

## ---- Composite (France + Japan + Hong Kong, years 1987:2019, pooled) --------
comp_d <- rbindlist(lapply(c("FRA", "JPN", "HKN"), function(c)
  read_hmd_de(paste0(c, "_Deaths_1x1.txt"), 1987:2019)[, ctry := c]))
comp_e <- rbindlist(lapply(c("FRA", "JPN", "HKN"), function(c)
  read_hmd_de(paste0(c, "_Exposures_1x1.txt"), 1987:2019)[, ctry := c]))
comp <- merge(comp_d[, .(ctry, year, age, male, deaths = v)],
              comp_e[, .(ctry, year, age, male, pop = v)],
              by = c("ctry", "year", "age", "male"))[
  , .(deaths = sum(deaths), pop = sum(pop)), by = c("year", "age", "male")]

## ---- Assemble inputs ---------------------------------------------------------
mk <- function(d, site, role) {
  period_totals(d, PERIODS[[site]])[, `:=`(site = site, role = role)]
}
inputs <- rbindlist(list(
  mk(nic, "Nicoya", "bz"), mk(cr, "Nicoya", "country"),
  mk(sar, "Sardinia", "bz"), mk(ita, "Sardinia", "country"),
  mk(oki, "Okinawa", "bz"), mk(jpn, "Okinawa", "country"),
  mk(comp, "Sardinia", "composite"), mk(comp, "Okinawa", "composite"),
  mk(comp, "Nicoya", "composite")))
inputs[, sex := fifelse(male == 1L, "Men", "Women")]
setcolorder(inputs, c("site", "role", "sex", "period", "t_mid", "male", "age", "deaths", "exposure"))
setkeyv(inputs, c("site", "role", "sex", "period", "age"))
stopifnot(inputs[, .N, by = c("site", "role", "sex", "period")][, all(N == 31L)])  # 31 ages, 70-100

## Zero-death cells at closed ages (the combinining qx = 1 branch, and the
## lifetab mx = 0 branch, only matter if these exist).
zero_cells <- inputs[age < TOP_AGE & deaths == 0]
message("zero-death cells at ages 70-99: ", nrow(zero_cells))
if (nrow(zero_cells) > 0) print(zero_cells)

## ---- Observed per-period life-table values ------------------------------------
mk_obs <- function(d, site, role) {
  per_lts_obs(d, PERIODS[[site]])[, `:=`(site = site, role = role)]
}
obs <- rbindlist(list(
  mk_obs(nic, "Nicoya", "bz"), mk_obs(cr, "Nicoya", "country"),
  mk_obs(sar, "Sardinia", "bz"), mk_obs(ita, "Sardinia", "country"),
  mk_obs(comp, "Sardinia", "composite"), mk_obs(comp, "Okinawa", "composite"),
  mk_obs(comp, "Nicoya", "composite")))
oki_obs <- hmd_obs(oki_lt, PERIODS[["Okinawa"]])[, `:=`(site = "Okinawa", role = "bz")]
jpn_obs <- hmd_obs(jpn_lt, PERIODS[["Okinawa"]])[, `:=`(site = "Okinawa", role = "country")]
obs <- rbindlist(list(obs, oki_obs, jpn_obs))
obs[, sex := fifelse(male == 1L, "Men", "Women")]
obs <- dcast(obs, site + role + sex + period + t_mid ~ age,
             value.var = c("ex", "Sx"))
setnames(obs, c("ex_70", "ex_100", "Sx_70", "Sx_100"), c("ex70_obs", "ex100_obs", "Sx70_obs", "S_obs"))
obs[, c("ex100_obs", "Sx70_obs") := NULL]
setkeyv(obs, c("site", "role", "sex", "period"))
stopifnot(nrow(obs) == 72L)   # 3 sites x 3 roles x 2 sexes x 4 periods

saveRDS(inputs, file.path(OUT, "inputs.rds"))
saveRDS(obs, file.path(OUT, "obs.rds"))

## ---- Comparison vs blue_zones_dataset.csv -------------------------------------
ds <- fread("../blue_zones_dataset.csv")
ds <- ds[age >= FIRST_AGE, age := pmin(age, TOP_AGE)][
  , .(deaths_ds = sum(deaths), exposure_ds = sum(exposure)),
  by = c("site", "role", "sex", "period", "age")]
cmp <- merge(inputs[, .(site, role, sex, period, age, deaths, exposure)],
             ds, by = c("site", "role", "sex", "period", "age"), all = TRUE)
cmp[, `:=`(d_deaths = deaths - deaths_ds, d_exposure = exposure - exposure_ds)]
## Float summation-order noise is ~1e-10; only real differences count.
diff_rows <- cmp[abs(d_deaths) > 1e-6 | abs(d_exposure) > 1e-6]
fwrite(diff_rows, file.path(OUT, "comparison_vs_dataset.csv"))
message("input rows: ", nrow(inputs), "; obs rows: ", nrow(obs),
        "; cells differing from blue_zones_dataset.csv: ", nrow(diff_rows),
        " (all at age 100: ", diff_rows[, all(age == TOP_AGE)], ")")
print(diff_rows[, .(site, role, sex, period, deaths, deaths_ds, d_deaths,
                   exposure, exposure_ds, d_exposure)])
message("saved inputs.rds, obs.rds, comparison_vs_dataset.csv in ", OUT)
