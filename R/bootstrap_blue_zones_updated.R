## bootstrap_blue_zones_updated.R — efficient bootstrap of e70 and S(70 -> 100)
## for the blue zones, using EXACTLY the data and life-table construction of
## the original code (function_analysis_all.r / function_analysis_all2.r,
## function_combining_lifetables.R, Boortstrap_CI_ex_computation_*.R — copies
## in original_code/), and re-estimating the slope confidence intervals from
## the bootstrap percentile distribution.
##
## This is the updated version of the efficient bootstrap delivered 2026-11-30
## (bootstrap_tables.R, in ../bootstrap/). The file
## bootstrap_blue_zones_Claude.r was not in the linked folder when this was
## written, so that delivered script was the base; the file itself was
## received 2026-12-02 (copy in this folder) and diffed against
## bootstrap_tables.R Part 1: the two are identical line for line except for
## the stray `life_table(dt[])` line (removed in the delivered script — it
## errors, dt has no rep/mx columns there), a diagnostic message, and the
## output format (the Claude file writes 5 CSVs; the delivered script saves
## .rds files, which Part 2 turns into the Excel tables). Nothing in the
## results or the verification changes: this script is the Claude file with
## the original code's data and life-table construction substituted, as below.
##
## Data (see build_faithful_inputs.R, run first — it reads the raw files in
## data/ and writes output/inputs.rds and output/obs.rds):
##   - (deaths, exposure) at ages 70-100 by site/role/sex/period, top-coded
##     at 100 (ages >= 100 summed, INCLUDING the HMD 110+ open interval and
##     Sardinia age 102), with the original files' own year restrictions
##     (Italy 1990:2019, so its 1987-1991 window sums only 1990-1991;
##     France/Japan/Hong Kong 1987:2019; Sardinia workbook 1989:2019).
##   - The composite pools France + Japan + Hong Kong (deaths and exposure
##     summed) for each site's periods.
##   - Observed per-period life-table values (ex70_obs, S_obs) are the
##     original per.lts values: combinining.fnc's construction for Nicoya,
##     Sardinia/Italy and the composite, the HMD life tables directly for
##     Okinawa/Japan.
##
## Life table (the original lifetab(), function_analysis_all.r):
##   - mx = deaths / exposure (0 where exposure is 0), qx = 1 - exp(-mx) for
##     ages 70-99 (constant force of mortality within the interval), qx = 1
##     at age 100, Lx at 100 = 0.5 * lx(100) (half a year lived at 100),
##     Lx at other ages = dx / mx (lx where mx == 0), radix 100.
##   - This replaces the November code's qx = mx / (1 + 0.5*mx) and
##     Lx(100) = lx / mx. It is the ONLY life table used for the bootstrap;
##     combinining.fnc's qx = mx / (1 + 0.5*mx) construction is used only for
##     the observed per.lts values (see build_faithful_inputs.R).
##   - Two pieces of the original files' pre-processing do NOT affect any
##     result and are therefore not carried over (verified: the points below
##     match the original outputs without them):
##       * ax empirically estimated from the original life tables
##         (ax = (Lx - nx*lx_next)/dx): combinining.fnc overwrites ax = 0.5
##         and lifetab() never uses ax, so the estimated values are dead
##         code in the original pipeline.
##       * mx = dx/Lx at age 100 in the pre-processing: combinining.fnc
##         recomputes mx = deaths/pop, and lifetab() recomputes mx from the
##         resampled deaths, so that value is never used either.
##   - The Sardinia Women 1987-1991 zero-death cells (ages 98, 99) ARE
##     reproduced: combinining.fnc sets qx = 1 wherever mx == 0, so its
##     observed S is 0 for that group (see obs.rds); the bootstrap lifetab
##     is unaffected (qx = 1 - exp(0) = 0 there).
##
## Bootstrap (the original b.func, vectorised):
##   - B = 1000 Poisson replicates per (site, role, sex, period) group,
##     exposure fixed, Dsim = rpois(lambda = Px * (deaths / Px)) with
##     Dsim[100] set to the exposure at 100, and set.seed(123) reset at the
##     start of EVERY group — so every group draws the same uniform stream
##     (the replicates are coupled across groups by replicate index, as in
##     the original; differences and deltas pair replicates by index).
##   - The vectorised draw rpois(1000*31, lambda = rep(lam, times = 1000))
##     reproduces the original's 1000 sequential rpois(31) calls exactly.
##
## Point estimates and CIs:
##   - Levels (e70, S): point = bootstrap MEAN (the original's ex.mean /
##     prob.70.100.mean), CI = 2.5%/97.5% percentiles of the bootstrap
##     distribution (as in the original — its level CIs already were
##     percentile intervals).
##   - Slopes (annual change): point = mean of the per-replicate deltas
##     (identical to the original lm() coefficient, the difference in means).
##     CI_SLOPE = "percentile" (default, task 2): 2.5%/97.5% percentiles of
##     the per-replicate deltas. CI_SLOPE = "lm" (task 1 verification):
##     the original's lm() + broom::tidy(conf.int = TRUE) interval,
##     estimate +/- qt(0.975, 1998) * sqrt((s1^2 + s2^2) / 1000), computed
##     in closed form (the OLS coefficient is the difference in means and
##     the SE is the pooled two-sample SE); with CI_SLOPE = "lm" the script
##     reproduces the original Table 1 / Table 2 values.
##   - Differences, ratios, acceleration: point = mean over replicates,
##     CI = percentiles (paired by replicate index).
##
## One data caveat, quantified in README.md: the Japan (JPN_*) files in the
## linked folder are a newer vintage than the ones the Okinawa-Japan .RData
## was built from (deaths differ by up to 48 per cell, ~0.1%), so the
## Okinawa/Japan blocks cannot match the attached tables exactly from this
## folder's data. Every other block matches the original outputs exactly
## (see verify_bootstrap.R).
##
## Run from this folder (after build_faithful_inputs.R):
##   R_LIBS_USER=~/workspace/R-library Rscript bootstrap_blue_zones_updated.R
## Override the CI method or output folder without editing:
##   BOOTSTRAP_CI_SLOPE=lm BOOTSTRAP_OUT_DIR=output_lm R_LIBS_USER=... Rscript ...
## Writes the six .rds tables and Table_1.xlsx / Table_2.xlsx into OUT_DIR.
##
## Style: data.table throughout, := by reference, fread()/fwrite() I/O,
## future/furrr with plan(multisession) before parallel code, future_map()
## + rbindlist() (not future_map_dfr()), vectorised code with no for-loops
## on rows, chaining with [][], .SD/.SDcols, setkey(), fifelse().

if (dir.exists("~/workspace/R-library")) {
  .libPaths(c("~/workspace/R-library", .libPaths()))
}
suppressMessages({
  library(data.table)
  library(future)
  library(furrr)
  library(openxlsx)
})

OUT_DIR  <- Sys.getenv("BOOTSTRAP_OUT_DIR", "output")
CI_SLOPE <- Sys.getenv("BOOTSTRAP_CI_SLOPE", "percentile")
stopifnot(CI_SLOPE %in% c("percentile", "lm"))
N_BOOT    <- 1000L
SEED      <- 123L
FIRST_AGE <- 70L
S_AGE     <- 100L
OPEN_AGE  <- 100L
AGES      <- FIRST_AGE:OPEN_AGE          # 31 ages, 70..100
N_AGE     <- length(AGES)
KEYS      <- c("site", "role", "sex", "period")
dir.create(OUT_DIR, showWarnings = FALSE)

## ---- Inputs ------------------------------------------------------------------
## Built by build_faithful_inputs.R from data/ (see its header). inputs has
## one row per (site, role, sex, period, age 70..100) with deaths/exposure;
## obs has the observed per.lts values (ex70_obs, S_obs as a proportion).
inputs <- readRDS("output/inputs.rds")
obs <- readRDS("output/obs.rds")
stopifnot(inputs[, .N, by = KEYS][, all(N == N_AGE)])
stopifnot(all(inputs[age < OPEN_AGE, exposure > 0]))   # else lam is NaN (see below)
setkeyv(inputs, c(KEYS, "age"))

## ---- Life-table indicators, vectorised over replicates ------------------------
## lt_indicators(D, Px): D is a reps x 31 matrix of death counts (columns
## ages 70..100), Px the length-31 exposure vector. Returns ex70 (years) and
## S100 (proportion surviving 70 -> 100) per row, by the original lifetab():
## qx = 1 - exp(-mx), qx = 1 at 100, Lx(100) = 0.5*lx(100), Lx = dx/mx
## (lx where mx == 0) at other ages. Radix cancels; it is not used.
lt_indicators <- function(D, Px) {
  mx <- sweep(D, 2L, Px, `/`)
  qx <- 1 - exp(-mx)
  qx[, N_AGE] <- 1
  px <- 1 - qx
  ## Sx(x) for x = 70..100: Sx(70) = 1, Sx(x+1) = Sx(x) * px(x).
  Sx <- matrix(1, nrow = nrow(D), ncol = N_AGE)
  for (j in 2:N_AGE) Sx[, j] <- Sx[, j - 1L] * px[, j - 1L]
  ## ex(70) = sum over ages 70..99 of Sx*qx/mx (Sx where mx == 0) + 0.5*Sx(100).
  ## (drop = FALSE: with a single replicate the subsets would collapse to vectors.)
  mx30 <- mx[, 1:(N_AGE - 1L), drop = FALSE]
  term <- Sx[, 1:(N_AGE - 1L), drop = FALSE] * qx[, 1:(N_AGE - 1L), drop = FALSE] / mx30
  term[mx30 == 0] <- Sx[, 1:(N_AGE - 1L), drop = FALSE][mx30 == 0]
  list(ex70 = rowSums(term) + 0.5 * Sx[, N_AGE], S100 = Sx[, N_AGE])
}

## ---- Bootstrap, one group ------------------------------------------------------
## Faithful to b.func: set.seed(123) per group, B = 1000 Poisson draws with
## lambda = Px * (deaths / Px) in replicate-major order, Dsim[100] = Px[100].
boot_group <- function(g) {
  deaths <- g$deaths
  Px <- g$exposure
  set.seed(SEED)
  lam <- Px * (deaths / Px)
  D <- matrix(rpois(N_BOOT * N_AGE, lambda = rep(lam, times = N_BOOT)),
              nrow = N_BOOT, ncol = N_AGE, byrow = TRUE)
  D[, N_AGE] <- Px[N_AGE]
  ind <- lt_indicators(D, Px)
  obs_ind <- lt_indicators(matrix(deaths, nrow = 1L), Px)
  rbindlist(list(
    data.table(rep = 0L, e70 = obs_ind$ex70, S70_100 = 100 * obs_ind$S100),
    data.table(rep = 1:N_BOOT, e70 = ind$ex70, S70_100 = 100 * ind$S100)))
}

groups <- unique(inputs[, .(site, role, sex, period, t_mid)])
plan(multisession, workers = max(1L, availableCores() - 1L))
boot_list <- future_map(seq_len(nrow(groups)), function(i) {
  g <- inputs[groups[i], on = KEYS]
  cbind(groups[i], boot_group(g))
}, .options = furrr_options(seed = NULL))   # no furrr seeding: boot_group sets
## set.seed(123) itself at the start of every group, so the draws are
## deterministic and identical in every worker; the future RNG check is off.
plan(sequential)
boot <- rbindlist(boot_list)
message("boot rows: ", nrow(boot), " (72 groups x 1001 reps)")

## ---- Long format ----------------------------------------------------------------
ind <- melt(boot, id.vars = c(KEYS, "t_mid", "rep"),
            measure.vars = c("e70", "S70_100"),
            variable.name = "indicator", value.name = "value")
setorderv(ind, c("site", "role", "sex", "indicator", "rep", "t_mid"))
## Annual change and acceleration, per replicate (paired by rep index).
TR <- c("site", "role", "sex", "indicator", "rep")
ind[, `:=`(delta = (value - shift(value)) / (t_mid - shift(t_mid)),
           interval = paste0(shift(period), " to ", period)), by = TR][
  , accel := delta - shift(delta), by = TR]

## ---- Summaries -------------------------------------------------------------------
## Point = bootstrap mean (reps 1..1000); level CIs = percentiles. Slope CIs
## per CI_SLOPE (see header). summarise_ci() is the percentile version; the
## lm slope CI is computed separately below.
summarise_ci <- function(x, cols, by) {
  pt <- x[rep > 0L, lapply(.SD, mean, na.rm = TRUE), by = by, .SDcols = cols]
  ci <- x[rep > 0L, unlist(lapply(.SD, function(v)
          list(lo = quantile(v, 0.025, na.rm = TRUE, names = FALSE),
               hi = quantile(v, 0.975, na.rm = TRUE, names = FALSE))), recursive = FALSE),
          by = by, .SDcols = cols]
  setkeyv(pt, by); setkeyv(ci, by)
  out <- ci[pt]
  for (cc in cols) {
    setnames(out, cc, paste0(cc, ".mean"))
    out[, paste0(cc, ".sig") := get(paste0(cc, ".lo")) > 0 | get(paste0(cc, ".hi")) < 0]
  }
  out[]
}

levels_tab <- summarise_ci(ind, "value", c("site", "role", "sex", "indicator", "period", "t_mid"))
setnames(levels_tab, "value.mean", "value")
levels_tab[, value.sig := NULL]
## Attach the observed per.lts values for reference (not plotted in the tables).
levels_tab <- merge(levels_tab,
                    obs[, .(site, role, sex, period, ex70_obs, S_obs)],
                    by = c("site", "role", "sex", "period"), all.x = TRUE)
levels_tab[, obs_value := fifelse(indicator == "e70", ex70_obs, 100 * S_obs)]
levels_tab[, c("ex70_obs", "S_obs") := NULL]

## Change (slope) table: point = mean of per-replicate deltas in both modes.
chg <- ind[!is.na(delta)]
if (CI_SLOPE == "percentile") {
  change_tab <- summarise_ci(chg, "delta", c("site", "role", "sex", "indicator", "interval"))
  setnames(change_tab, "delta.mean", "delta")
} else {
  ## Original lm() + broom::tidy(conf.int = TRUE), in closed form: the OLS
  ## coefficient on a binary period factor is the difference in group means;
  ## its SE is the pooled two-sample SE with df = 2*1000 - 2 = 1998.
  by_cols <- c("site", "role", "sex", "indicator", "interval")
  ## Means and SDs of the indicator at the start and end period, per interval.
  lev <- ind[rep > 0L, .(mean_I = mean(value), sd_I = sd(value)),
             by = c("site", "role", "sex", "indicator", "period", "t_mid")]
  setorderv(lev, c("site", "role", "sex", "indicator", "t_mid"))
  lev[, prev := shift(period), by = c("site", "role", "sex", "indicator")]
  lev[, prev_t := shift(t_mid), by = c("site", "role", "sex", "indicator")]
  lev <- lev[!is.na(prev)]
  lev[, `:=`(interval = paste0(prev, " to ", period),
             gap = t_mid - prev_t)]
  setnames(lev, c("mean_I", "sd_I"), c("mean_end", "sd_end"))
  lev_start <- ind[rep > 0L, .(mean_I = mean(value), sd_I = sd(value)),
                   by = c("site", "role", "sex", "indicator", "period")]
  setnames(lev_start, c("mean_I", "sd_I", "period"), c("mean_start", "sd_start", "prev"))
  lev <- merge(lev, lev_start, by = c("site", "role", "sex", "indicator", "prev"))
  lev[, `:=`(delta = (mean_end - mean_start) / gap,
             se = sqrt((sd_start^2 + sd_end^2) / N_BOOT) / gap,
             tcrit = qt(0.975, 2 * N_BOOT - 2))]
  lev[, `:=`(delta.lo = delta - tcrit * se, delta.hi = delta + tcrit * se,
             p_value = 2 * pt(-abs(delta / se), 2 * N_BOOT - 2),
             delta.sig = (delta - tcrit * se) > 0 | (delta + tcrit * se) < 0)]
  change_tab <- lev[, .(site, role, sex, indicator, interval, delta, delta.lo,
                        delta.hi, delta.sig, mean_start, mean_end, p_value)]
  setkeyv(change_tab, by_cols)
}
accel_tab <- summarise_ci(ind[!is.na(accel)], "accel",
                          c("site", "role", "sex", "indicator", "interval"))
setnames(accel_tab, "accel.mean", "accel")

## ---- Blue zone vs comparator, within replicate -----------------------------------
w <- dcast(ind, site + sex + indicator + period + t_mid + rep ~ role, value.var = "value")
w[, `:=`(diff_country = bz - country, diff_composite = bz - composite,
         ratio_country = bz / country, ratio_composite = bz / composite)]
diff_tab <- summarise_ci(w, c("diff_country", "diff_composite"),
                         c("site", "sex", "indicator", "period", "t_mid"))
setnames(diff_tab, c("diff_country.mean", "diff_composite.mean"),
         c("diff_country", "diff_composite"))
ratio_tab <- summarise_ci(w, c("ratio_country", "ratio_composite"),
                          c("site", "sex", "indicator", "period", "t_mid"))
setnames(ratio_tab, c("ratio_country.mean", "ratio_composite.mean"),
         c("ratio_country", "ratio_composite"))
ratio_tab[, c("ratio_country.sig", "ratio_composite.sig") := NULL]
diff_tab[, retains_advantage := diff_country.lo > 0 & diff_composite.lo > 0]

## ---- Save ------------------------------------------------------------------------
saveRDS(levels_tab, file.path(OUT_DIR, "levels_tab.rds"))
saveRDS(change_tab, file.path(OUT_DIR, "change_tab.rds"))
saveRDS(accel_tab,  file.path(OUT_DIR, "accel_tab.rds"))
saveRDS(diff_tab,   file.path(OUT_DIR, "diff_tab.rds"))
saveRDS(ratio_tab,  file.path(OUT_DIR, "ratio_tab.rds"))
saveRDS(ind,        file.path(OUT_DIR, "ind_long.rds"))
message("CI_SLOPE = ", CI_SLOPE, "; saved: levels ", nrow(levels_tab),
        "; change ", nrow(change_tab), "; accel ", nrow(accel_tab),
        "; diff ", nrow(diff_tab), "; ratio ", nrow(ratio_tab))

## ================= Part 2: Table 1 / Table 2 Excel files =================
## The table writer from bootstrap_tables.R (2026-11-30), unchanged: it reads
## levels_tab / change_tab from OUT_DIR and builds Table_1.xlsx and
## Table_2.xlsx in the layout of the attached template files. The only
## difference from November is the input: the point is now the bootstrap
## mean (not rep 0) and the slope CIs are percentile (or lm, per CI_SLOPE).
levels_tab <- readRDS(file.path(OUT_DIR, "levels_tab.rds"))
change_tab <- readRDS(file.path(OUT_DIR, "change_tab.rds"))

## ---- Layout keys ------------------------------------------------------------
site_order <- c("Sardinia", "Okinawa", "Nicoya")
periods_of <- list(
  Sardinia = c("1987-1991", "1997-2001", "2008-2012", "2015-2019"),
  Okinawa  = c("1991", "2001", "2010", "2019"),
  Nicoya   = c("1995-1999", "2005-2009", "2008-2012", "2015-2019"))
country_of <- c(Sardinia = "Italy", Okinawa = "Japan", Nicoya = "Costa Rica")

# Level blocks 1/3 (bz, country): site-major, Women then Men within site.
lev_key <- rbindlist(lapply(site_order, function(s)
  rbindlist(lapply(c("Women", "Men"), function(x)
    data.table(site = s, sex = x, period = periods_of[[s]])))))
# Level block 5 (composite): sex-major, site-minor.
comp_lev_key <- rbindlist(lapply(c("Women", "Men"), function(x)
  rbindlist(lapply(site_order, function(s)
    data.table(site = s, sex = x, period = periods_of[[s]])))))
# Change blocks 2/4 (bz, country): site-major, Women then Men within site.
chg_key <- rbindlist(lapply(site_order, function(s)
  rbindlist(lapply(c("Women", "Men"), function(x) {
    p <- periods_of[[s]]
    data.table(site = s, sex = x,
               interval = paste0(p[-length(p)], " to ", p[-1]))
  }))))
# Change block 6 (composite): sex-major, site-minor.
comp_chg_key <- rbindlist(lapply(c("Women", "Men"), function(x)
  rbindlist(lapply(site_order, function(s) {
    p <- periods_of[[s]]
    data.table(site = s, sex = x,
               interval = paste0(p[-length(p)], " to ", p[-1]))
  }))))
# Display rows: Men first, then Women; rows 8-11, 14-17, 20-23, 26-29, 32-35, 38-41.
disp_key <- rbindlist(lapply(c("Men", "Women"), function(x)
  rbindlist(lapply(site_order, function(s)
    data.table(site = s, sex = x, period = periods_of[[s]])))))
disp_key[, excel_row := c(8L:11L, 14L:17L, 20L:23L, 26L:29L, 32L:35L, 38L:41L)]
disp_key[, prev_period := shift(period), by = .(site, sex)]
disp_key[, interval := fifelse(is.na(prev_period), NA_character_,
                               paste0(prev_period, " to ", period))]

## ---- Block tables (one per indicator) ----------------------------------------
# Returns a list with the six blocks, each a data.table whose rows are in
# Excel order and which carries its first Excel data row and column letters.
build_blocks <- function(ind) {
  lev <- function(key, rl) {
    key <- copy(key)
    key[, pos := seq_len(.N)]
    x <- merge(key, levels_tab[indicator == ind & role == rl,
                               .(site, sex, period, value, value.lo, value.hi)],
               by = c("site", "sex", "period"), sort = FALSE)
    setorderv(x, "pos")
    x[]
  }
  chg <- function(key, rl) {
    key <- copy(key)
    key[, pos := seq_len(.N)]
    x <- merge(key, change_tab[indicator == ind & role == rl,
                               .(site, sex, interval, delta, delta.lo, delta.hi)],
               by = c("site", "sex", "interval"), sort = FALSE)
    setorderv(x, "pos")
    x[]
  }
  list(
    lev_bz      = lev(lev_key, "bz"),
    chg_bz      = chg(chg_key, "bz"),
    lev_country = lev(lev_key, "country"),
    chg_country = chg(chg_key, "country"),
    lev_comp    = lev(comp_lev_key, "composite"),
    chg_comp    = chg(comp_chg_key, "composite"))
}

# Display lookups: for each display row, the Excel row of its level and
# change values in each block. Blocks start at Excel row 8 (levels) / 8
# (changes); block order above gives rows 8:31 (levels) and 8:25 (changes).
block_rows <- function(block, key_cols) {
  b <- copy(block)
  b[, brow := 7L + seq_len(.N)]
  b[, c(key_cols, "brow"), with = FALSE][]
}
attach_block_rows <- function(disp, blocks) {
  d <- copy(disp)
  d <- merge(d, block_rows(blocks$lev_bz, c("site", "sex", "period")),
             by = c("site", "sex", "period"), sort = FALSE)
  setnames(d, "brow", "lev_bz_row")
  d <- merge(d, block_rows(blocks$lev_country, c("site", "sex", "period")),
             by = c("site", "sex", "period"), sort = FALSE)
  setnames(d, "brow", "lev_country_row")
  d <- merge(d, block_rows(blocks$lev_comp, c("site", "sex", "period")),
             by = c("site", "sex", "period"), sort = FALSE)
  setnames(d, "brow", "lev_comp_row")
  d <- merge(d, block_rows(blocks$chg_bz, c("site", "sex", "interval")),
             by = c("site", "sex", "interval"), sort = FALSE, all.x = TRUE)
  setnames(d, "brow", "chg_bz_row")
  d <- merge(d, block_rows(blocks$chg_country, c("site", "sex", "interval")),
             by = c("site", "sex", "interval"), sort = FALSE, all.x = TRUE)
  setnames(d, "brow", "chg_country_row")
  d <- merge(d, block_rows(blocks$chg_comp, c("site", "sex", "interval")),
             by = c("site", "sex", "interval"), sort = FALSE, all.x = TRUE)
  setnames(d, "brow", "chg_comp_row")
  setorderv(d, "excel_row")
  d[]
}

## ---- Workbook construction --------------------------------------------------
# Column letters of the three value columns in each block:
#   levels: mean/lo/hi = AA/AB/AC (bz), AP/AQ/AR (country), BF/BG/BH (composite)
#   changes: mean/lo/hi = AH/AI/AJ (bz), AX/AY/AZ (country), BM/BN/BO (composite)
LEV_COLS <- list(bz = c("AA", "AB", "AC"), country = c("AP", "AQ", "AR"),
                 composite = c("BF", "BG", "BH"))
CHG_COLS <- list(bz = c("AH", "AI", "AJ"), country = c("AX", "AY", "AZ"),
                 composite = c("BM", "BN", "BO"))

st_title    <- createStyle(fontName = "Calibri", fontSize = 18, textDecoration = "bold")
st_subtitle <- createStyle(fontName = "Calibri", fontSize = 14, textDecoration = "bold")
st_hdr      <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           valign = "center", wrapText = TRUE)
st_hdr_top  <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           valign = "center", wrapText = TRUE,
                           border = "Top", borderStyle = "thin")
st_hdr_bot  <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           wrapText = TRUE, border = "Bottom", borderStyle = "thin")
st_ctr      <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center")
st_section  <- createStyle(fontName = "Calibri", fontSize = 14, textDecoration = "bold")
st_site     <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center")
st_country  <- createStyle(fontName = "Calibri", fontSize = 14, textDecoration = "bold",
                           halign = "center")
st_period   <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center")
st_num2     <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           numFmt = "0.00")
st_num3     <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           numFmt = "0.000")
st_block    <- createStyle(fontName = "Calibri", fontSize = 12)
st_bot      <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           border = "Bottom", borderStyle = "thin")
st_bot2     <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           numFmt = "0.00", border = "Bottom", borderStyle = "thin")
st_bot3     <- createStyle(fontName = "Calibri", fontSize = 12, halign = "center",
                           numFmt = "0.000", border = "Bottom", borderStyle = "thin")

# Headers, per table. Row 4 group labels sit in the left cell of each merged
# pair (C4, F4, I4, L4, O4, R4, U4); row 5 sub-labels sit in the CI columns.
headers <- function(ind) {
  if (ind == "S70_100") {
    list(title = "Table 1",
         subtitle = "Percent survival from ages 70-100, by sex, and slope changes (Sardinia, Okinawa, Nicoya and composite -- 1987-2019)",
         lev = "% survival 70-100", lev_chg = "% survival 70-100 slope change",
         lev_c = "% survival (M) Country of Origin (Italy, Japan, or Costa Rica)",
         lev_c_chg = "% survival Country of Origin slope change",
         lev_p = "% survival (M) Composite (France, Japan, Hong Kong)",
         lev_p_chg = "% survival Composite slope change",
         ci_lo = "low CI", ci_hi = "up CI",
         mean_hdr = "prob.70.100.mean", lo_hdr = "prob.70.100.lowCI",
         hi_hdr = "prob.70.100.upCI", scale = "100*")
  } else {
    list(title = "Table 2",
         subtitle = "Life expectancy at age 70 [e(70)], by sex, confidence intervals, and slope change (Sardinia, Okinawa, Nicoya and composite countries (1987-2019)",
         lev = "e(70)", lev_chg = "e(70) slope change",
         lev_c = "e(70) Country of Origin (Italy, Japan, or Costa Rica)",
         lev_c_chg = "e(70) Country of Origin slope change",
         lev_p = "e(70) Composite (France, Japan, Hong Kong)",
         lev_p_chg = "e(70) Composite slope change",
         ci_lo = "low", ci_hi = "high",
         mean_hdr = "ex.mean", lo_hdr = "ex.lowCI", hi_hdr = "ex.upCI",
         scale = "")
  }
}

# Attached widths, read from the template files' <cols> (paired CI columns
# share one range, e.g. F:G = 8.08, so both columns of each pair are listed).
widths <- list(
  S70_100 = list(cols = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16,
                          17, 18, 19, 20, 21, 33, 64),
                 w = c(15.58, 9.0, 6.75, 6.0, 16.08, 8.08, 8.08, 20.58, 8.08, 8.08,
                       16.75, 8.08, 8.08, 23.58, 8.08, 8.08, 15.33, 8.08, 8.08,
                       2.83, 10.5, 21.83, 21.58)),
  e70 = list(cols = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16,
                      17, 18, 19, 20, 33, 64),
             w = c(15.58, 9.08, 6.08, 6.08, 11.83, 6.08, 6.08, 20.0, 6.08, 6.08,
                   16.83, 6.08, 6.08, 22.75, 6.08, 6.08, 14.75, 6.08, 6.08,
                   2.83, 21.83, 21.58)))

write_summary_sheet <- function(wb, ind, sheet_name, bottom_rule) {
  h <- headers(ind)
  blocks <- build_blocks(ind)
  disp <- attach_block_rows(disp_key, blocks)
  scale <- h$scale   # "100*" prefix for Table 1, "" for Table 2

  addWorksheet(wb, sheet_name)
  # Title
  writeData(wb, sheet_name, h$title, startCol = 1, startRow = 3, colNames = FALSE)
  writeData(wb, sheet_name, h$subtitle, startCol = 2, startRow = 3, colNames = FALSE)
  addStyle(wb, sheet_name, st_title, rows = 3, cols = 1)
  addStyle(wb, sheet_name, st_subtitle, rows = 3, cols = 2)
  # Header rows 4-5
  hdr4 <- list("2" = h$lev, "3" = "95% CI", "5" = h$lev_chg, "6" = "95% CI",
               "8" = h$lev_c, "9" = "95% CI", "11" = h$lev_c_chg, "12" = "95% CI",
               "14" = h$lev_p, "15" = "95% CI", "17" = h$lev_p_chg, "18" = "95% CI",
               "21" = "site relative to")
  hdr5 <- list("3" = h$ci_lo, "4" = h$ci_hi, "6" = h$ci_lo, "7" = h$ci_hi,
               "9" = h$ci_lo, "10" = h$ci_hi, "12" = h$ci_lo, "13" = h$ci_hi,
               "15" = h$ci_lo, "16" = h$ci_hi, "18" = h$ci_lo, "19" = h$ci_hi,
               "21" = "country", "22" = "composite")
  for (cc in names(hdr4)) writeData(wb, sheet_name, hdr4[[cc]], startCol = as.integer(cc), startRow = 4, colNames = FALSE)
  for (cc in names(hdr5)) writeData(wb, sheet_name, hdr5[[cc]], startCol = as.integer(cc), startRow = 5, colNames = FALSE)
  mergeCells(wb, sheet_name, cols = 3:4, rows = 4)
  mergeCells(wb, sheet_name, cols = 6:7, rows = 4)
  mergeCells(wb, sheet_name, cols = 9:10, rows = 4)
  mergeCells(wb, sheet_name, cols = 12:13, rows = 4)
  mergeCells(wb, sheet_name, cols = 15:16, rows = 4)
  mergeCells(wb, sheet_name, cols = 18:19, rows = 4)
  mergeCells(wb, sheet_name, cols = 21:22, rows = 4)
  # Header styles: row 4 top border, row 5 bottom border, cols A:S; U/V plain.
  addStyle(wb, sheet_name, st_hdr_top, rows = 4, cols = 1:19, gridExpand = TRUE)
  addStyle(wb, sheet_name, st_hdr, rows = 4, cols = 21:22, gridExpand = TRUE)
  addStyle(wb, sheet_name, st_hdr_bot, rows = 5, cols = 1:19, gridExpand = TRUE)
  addStyle(wb, sheet_name, st_ctr, rows = 5, cols = 21:22, gridExpand = TRUE)

  # Section / site labels
  writeData(wb, sheet_name, "Men", startCol = 1, startRow = 6, colNames = FALSE)
  writeData(wb, sheet_name, "Women", startCol = 1, startRow = 24, colNames = FALSE)
  addStyle(wb, sheet_name, st_section, rows = 6, cols = 1)
  addStyle(wb, sheet_name, st_section, rows = 24, cols = 1)
  site_rows <- c(7L, 13L, 19L, 25L, 31L, 37L)
  # (site labels are not contiguous, so write them one by one)
  for (i in seq_along(site_rows)) {
    writeData(wb, sheet_name, site_order[(i - 1L) %% 3L + 1L],
              startCol = 1, startRow = site_rows[i], colNames = FALSE)
    writeData(wb, sheet_name, unname(country_of[site_order[(i - 1L) %% 3L + 1L]]),
              startCol = 8, startRow = site_rows[i], colNames = FALSE)
    addStyle(wb, sheet_name, st_site, rows = site_rows[i], cols = 1)
    addStyle(wb, sheet_name, st_country, rows = site_rows[i], cols = 8)
  }

  # Display formulas, computed vectorised above; placed cell by cell.
  # Level columns: B/C/D (bz), H/I/J (country), N/O/P (composite).
  # Change columns: E/F/G (bz), K/L/M (country), Q/R/S (composite).
  # U/V: bz/country and bz/composite ratios (rows with a previous period only).
  # NOTE: writeFormula() prepends "=" itself, so formula strings here carry
  # no leading "=" (with one, the stored <f> reads "==...").
  # Table 1 multiplies by 100 as "100*AA12", as in the attached file.
  f_lev <- function(cols, rows) paste0(scale, cols, rows)
  disp[, `:=`(
    fB = f_lev(LEV_COLS$bz[1], lev_bz_row), fC = f_lev(LEV_COLS$bz[2], lev_bz_row),
    fD = f_lev(LEV_COLS$bz[3], lev_bz_row),
    fH = f_lev(LEV_COLS$country[1], lev_country_row),
    fI = f_lev(LEV_COLS$country[2], lev_country_row),
    fJ = f_lev(LEV_COLS$country[3], lev_country_row),
    fN = f_lev(LEV_COLS$composite[1], lev_comp_row),
    fO = f_lev(LEV_COLS$composite[2], lev_comp_row),
    fP = f_lev(LEV_COLS$composite[3], lev_comp_row),
    fE = fifelse(is.na(chg_bz_row), NA_character_, paste0(CHG_COLS$bz[1], chg_bz_row)),
    fF = fifelse(is.na(chg_bz_row), NA_character_, paste0(CHG_COLS$bz[2], chg_bz_row)),
    fG = fifelse(is.na(chg_bz_row), NA_character_, paste0(CHG_COLS$bz[3], chg_bz_row)),
    fK = fifelse(is.na(chg_country_row), NA_character_, paste0(CHG_COLS$country[1], chg_country_row)),
    fL = fifelse(is.na(chg_country_row), NA_character_, paste0(CHG_COLS$country[2], chg_country_row)),
    fM = fifelse(is.na(chg_country_row), NA_character_, paste0(CHG_COLS$country[3], chg_country_row)),
    fQ = fifelse(is.na(chg_comp_row), NA_character_, paste0(CHG_COLS$composite[1], chg_comp_row)),
    fR = fifelse(is.na(chg_comp_row), NA_character_, paste0(CHG_COLS$composite[2], chg_comp_row)),
    fS = fifelse(is.na(chg_comp_row), NA_character_, paste0(CHG_COLS$composite[3], chg_comp_row)),
    fU = fifelse(is.na(chg_bz_row), NA_character_, paste0("B", excel_row, "/H", excel_row)),
    fV = fifelse(is.na(chg_bz_row), NA_character_, paste0("B", excel_row, "/N", excel_row)))]
  fcols <- list("2" = "fB", "3" = "fC", "4" = "fD", "5" = "fE", "6" = "fF",
                "7" = "fG", "8" = "fH", "9" = "fI", "10" = "fJ", "11" = "fK",
                "12" = "fL", "13" = "fM", "14" = "fN", "15" = "fO", "16" = "fP",
                "17" = "fQ", "18" = "fR", "19" = "fS", "21" = "fU", "22" = "fV")
  num3_cols <- c(5L, 6L, 7L, 11L, 12L, 13L, 17L, 18L, 19L)
  for (i in seq_len(nrow(disp))) {
    r <- disp$excel_row[i]
    # period label: numeric for single-year periods, text for windows
    if (grepl("^[0-9]{4}$", disp$period[i])) {
      writeData(wb, sheet_name, as.integer(disp$period[i]), startCol = 1, startRow = r, colNames = FALSE)
    } else {
      writeData(wb, sheet_name, disp$period[i], startCol = 1, startRow = r, colNames = FALSE)
    }
    addStyle(wb, sheet_name, if (bottom_rule && r == 41L) st_bot else st_period, rows = r, cols = 1)
    for (cc in names(fcols)) {
      f <- disp[[fcols[[cc]]]][i]
      if (!is.na(f)) {
        writeFormula(wb, sheet_name, f, startCol = as.integer(cc), startRow = r)
        st <- if (as.integer(cc) %in% num3_cols) st_num3 else st_num2
        if (bottom_rule && r == 41L) st <- if (as.integer(cc) %in% num3_cols) st_bot3 else st_bot2
        addStyle(wb, sheet_name, st, rows = r, cols = as.integer(cc))
      } else if (bottom_rule && r == 41L) {
        addStyle(wb, sheet_name, st_bot, rows = r, cols = as.integer(cc))
      }
    }
  }

  # Data blocks X:BO. Values: Table 1 levels are proportions (value/100);
  # Table 2 levels are e70 as-is; changes are delta as-is in both.
  sc <- if (ind == "S70_100") 0.01 else 1
  write_block <- function(blk, start_col, value_cols, first_row = 8L) {
    d <- copy(blk)
    d[, excel_row := 7L + seq_len(.N)]
    writeData(wb, sheet_name, d[, ..value_cols], startCol = start_col,
              startRow = first_row, colNames = FALSE)
    d[]
  }
  # Block 1 (X:AC): idx W, case, male, year, mean, lo, hi
  b1 <- copy(blocks$lev_bz)
  b1[, `:=`(idx = seq_len(.N), case = site, male = fifelse(sex == "Men", 1L, 0L),
            year = period, mean = value * sc, lo = value.lo * sc, hi = value.hi * sc)]
  writeData(wb, sheet_name, b1[, .(idx)], startCol = 23, startRow = 8, colNames = FALSE)
  write_block(b1[, .(case, male, year, mean, lo, hi)], 24, c("case", "male", "year", "mean", "lo", "hi"))
  # Block 2 (AE:AJ): idx AD, dataset, sex, period, total_change, conf_low, conf_high
  b2 <- copy(blocks$chg_bz)
  b2[, `:=`(idx = seq_len(.N), dataset = site, sex = fifelse(sex == "Women", "Female", "Male"),
            period = interval, total_change = delta, conf_low = delta.lo, conf_high = delta.hi)]
  writeData(wb, sheet_name, b2[, .(idx)], startCol = 30, startRow = 8, colNames = FALSE)
  write_block(b2[, .(dataset, sex, period, total_change, conf_low, conf_high)], 31,
              c("dataset", "sex", "period", "total_change", "conf_low", "conf_high"))
  # Block 3 (AM:AR): idx AL, case = country, male, year, mean, lo, hi
  b3 <- copy(blocks$lev_country)
  b3[, `:=`(idx = seq_len(.N), case = unname(country_of[site]),
            male = fifelse(sex == "Men", 1L, 0L),
            year = period, mean = value * sc, lo = value.lo * sc, hi = value.hi * sc)]
  writeData(wb, sheet_name, b3[, .(idx)], startCol = 38, startRow = 8, colNames = FALSE)
  write_block(b3[, .(case, male, year, mean, lo, hi)], 39, c("case", "male", "year", "mean", "lo", "hi"))
  # Block 4 (AT:AZ): idx AT, dataset = country, sex, period, total_change, ...
  b4 <- copy(blocks$chg_country)
  b4[, `:=`(idx = seq_len(.N), dataset = unname(country_of[site]),
            sex = fifelse(sex == "Women", "Female", "Male"),
            period = interval, total_change = delta, conf_low = delta.lo, conf_high = delta.hi)]
  writeData(wb, sheet_name, b4[, .(idx)], startCol = 46, startRow = 8, colNames = FALSE)
  write_block(b4[, .(dataset, sex, period, total_change, conf_low, conf_high)], 47,
              c("dataset", "sex", "period", "total_change", "conf_low", "conf_high"))
  # Block 5 (BC:BH): idx BB, case = "Combined", male, year, mean, lo, hi
  b5 <- copy(blocks$lev_comp)
  b5[, `:=`(idx = seq_len(.N), case = "Combined", male = fifelse(sex == "Men", 1L, 0L),
            year = period, mean = value * sc, lo = value.lo * sc, hi = value.hi * sc)]
  writeData(wb, sheet_name, b5[, .(idx)], startCol = 54, startRow = 8, colNames = FALSE)
  write_block(b5[, .(case, male, year, mean, lo, hi)], 55, c("case", "male", "year", "mean", "lo", "hi"))
  # Block 6 (BJ:BO): idx BJ, sex, period, total_change, conf_low, conf_high
  b6 <- copy(blocks$chg_comp)
  b6[, `:=`(idx = seq_len(.N), sex = fifelse(sex == "Women", "Female", "Male"),
            period = interval, total_change = delta, conf_low = delta.lo, conf_high = delta.hi)]
  writeData(wb, sheet_name, b6[, .(idx)], startCol = 62, startRow = 8, colNames = FALSE)
  write_block(b6[, .(sex, period, total_change, conf_low, conf_high)], 63,
              c("sex", "period", "total_change", "conf_low", "conf_high"))
  # Block headers, row 7
  hdr_b1 <- c("case", "male", "year", h$mean_hdr, h$lo_hdr, h$hi_hdr)
  hdr_b2 <- c("dataset", "sex", "period", "total_change", "conf_low", "conf_high")
  hdr_b6 <- c("sex", "period", "total_change", "conf_low", "conf_high")
  writeData(wb, sheet_name, as.list(hdr_b1), startCol = 24, startRow = 7, colNames = FALSE)
  writeData(wb, sheet_name, as.list(hdr_b2), startCol = 31, startRow = 7, colNames = FALSE)
  writeData(wb, sheet_name, as.list(hdr_b1), startCol = 39, startRow = 7, colNames = FALSE)
  writeData(wb, sheet_name, as.list(hdr_b2), startCol = 47, startRow = 7, colNames = FALSE)
  writeData(wb, sheet_name, as.list(hdr_b1), startCol = 55, startRow = 7, colNames = FALSE)
  writeData(wb, sheet_name, as.list(hdr_b6), startCol = 63, startRow = 7, colNames = FALSE)
  addStyle(wb, sheet_name, st_block, rows = 7:31, cols = 23:67, gridExpand = TRUE)
  # Single-year periods are numbers in the attached files, not text: rewrite
  # the Okinawa year cells in each level block from that block's own periods.
  fix_years <- function(blk, col) {
    for (rr in which(blk$period %in% c("1991", "2001", "2010", "2019"))) {
      writeData(wb, sheet_name, as.integer(blk$period[rr]), startCol = col,
                startRow = 7L + rr, colNames = FALSE)
    }
  }
  fix_years(b1, 26L)
  fix_years(b3, 41L)
  fix_years(b5, 57L)
  # Column widths and row heights, as in the attached file.
  # NOTE: this openxlsx version stores width + 0.71, so 0.71 is subtracted
  # from each attached width to land on the attached value.
  w <- widths[[ind]]
  setColWidths(wb, sheet_name, cols = w$cols, widths = w$w - 0.71)
  setRowHeights(wb, sheet_name, rows = c(3, 4, 6, 7, 13, 19, 23, 24, 25, 31, 37),
                heights = c(23.5, 48, 18.5, 18.5, 18.5, 18.5, 14.15, 18.5, 18.5, 18.5, 18.5))
  invisible(NULL)
}

## ---- Sheet1: blue-zone levels ----------------------------------------------
# Pasted intermediate in the attached files: male / year / sex / lowCI /
# mean / upCI / case, 24 rows in the order Nicoya F, Okinawa F, Sardinia F,
# Nicoya M, Okinawa M, Sardinia M, plus I = lowCI x 100, J = upCI x 100,
# L = mean x 100 (Table 1) or the values as-is (Table 2).
write_sheet1 <- function(wb, ind) {
  h <- headers(ind)
  sc <- if (ind == "S70_100") 0.01 else 1
  key <- rbindlist(lapply(c("Nicoya", "Okinawa", "Sardinia"), function(s)
    rbindlist(lapply(c("Women", "Men"), function(x)
      data.table(site = s, sex = x, period = periods_of[[s]])))))
  # order is Nicoya F, Okinawa F, Sardinia F, Nicoya M, Okinawa M, Sardinia M
  key <- key[order(match(sex, c("Women", "Men")),
                   match(site, c("Nicoya", "Okinawa", "Sardinia")))]
  x <- merge(key, levels_tab[indicator == ind & role == "bz",
                             .(site, sex, period, value, value.lo, value.hi)],
             by = c("site", "sex", "period"), sort = FALSE)
  x[, `:=`(male = fifelse(sex == "Men", 1L, 0L),
           sex_lab = fifelse(sex == "Women", "Female", "Male"),
           lo = value.lo * sc, mean = value * sc, hi = value.hi * sc)]
  addWorksheet(wb, "Sheet1")
  # Sheet1's mean header is "prob.70.100" in the attached Table 1 (not the
  # block header "prob.70.100.mean"); Table 2 keeps "ex.mean".
  s1_mean <- if (ind == "S70_100") "prob.70.100" else h$mean_hdr
  writeData(wb, "Sheet1", as.list(c("male", "year", "sex", h$lo_hdr, s1_mean, h$hi_hdr, "case")),
            startCol = 1, startRow = 1, colNames = FALSE)
  writeData(wb, "Sheet1", as.list(c("<num>", "<char>", "<char>", "<num>", "<num>", "<num>", "<char>")),
            startCol = 1, startRow = 2, colNames = FALSE)
  writeData(wb, "Sheet1", x[, .(male)], startCol = 1, startRow = 3, colNames = FALSE)
  writeData(wb, "Sheet1", x[, .(sex_lab)], startCol = 3, startRow = 3, colNames = FALSE)
  writeData(wb, "Sheet1", x[, .(lo, mean, hi)], startCol = 4, startRow = 3, colNames = FALSE)
  writeData(wb, "Sheet1", x[, .(site)], startCol = 7, startRow = 3, colNames = FALSE)
  addStyle(wb, "Sheet1", st_block, rows = 1:26, cols = 1:12, gridExpand = TRUE)
  for (i in seq_len(nrow(x))) {
    r <- 2L + i
    if (grepl("^[0-9]{4}$", x$period[i])) {
      writeData(wb, "Sheet1", as.integer(x$period[i]), startCol = 2, startRow = r, colNames = FALSE)
    } else {
      writeData(wb, "Sheet1", x$period[i], startCol = 2, startRow = r, colNames = FALSE)
    }
    if (ind == "S70_100") {
      writeFormula(wb, "Sheet1", paste0("100*D", r), startCol = 9, startRow = r)
      writeFormula(wb, "Sheet1", paste0("100*F", r), startCol = 10, startRow = r)
      writeFormula(wb, "Sheet1", paste0("E", r, "*100"), startCol = 12, startRow = r)
    } else {
      writeFormula(wb, "Sheet1", paste0("D", r), startCol = 9, startRow = r)
      writeFormula(wb, "Sheet1", paste0("F", r), startCol = 10, startRow = r)
      writeFormula(wb, "Sheet1", paste0("E", r), startCol = 12, startRow = r)
    }
    addStyle(wb, "Sheet1", st_num2, rows = r, cols = c(9, 10, 12))
  }
  setColWidths(wb, "Sheet1", cols = 2, widths = 9.33 - 0.71)   # openxlsx stores + 0.71
  invisible(NULL)
}

## ---- Build both files --------------------------------------------------------
## NOTE: this openxlsx version writes dangling drawing/vmlDrawing
## relationships (and Content_Types overrides) for every worksheet, pointing
## at drawing parts it never creates. Excel tolerates them, but strict
## readers (openpyxl) fail on the missing parts, so clean_xlsx() strips the
## dangling entries after each save. Nothing in the sheets references them
## (no <drawing> or <legacyDrawing> elements), so removing them changes
## nothing visible.
clean_xlsx <- function(path) {
  path <- normalizePath(path)
  tmp <- tempfile("xlsx_clean_")
  dir.create(tmp)
  utils::unzip(path, exdir = tmp)
  rels <- list.files(file.path(tmp, "xl", "worksheets", "_rels"),
                     full.names = TRUE)
  for (f in rels) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    txt2 <- gsub('<Relationship[^>]*Type="[^"]*/drawing"[^>]*/>', "", txt)
    txt2 <- gsub('<Relationship[^>]*Type="[^"]*/vmlDrawing"[^>]*/>', "", txt2)
    if (txt2 != txt) writeLines(txt2, f)
  }
  ct <- file.path(tmp, "[Content_Types].xml")
  txt <- paste(readLines(ct, warn = FALSE), collapse = "\n")
  txt2 <- gsub('<Override[^>]*PartName="/xl/drawings/drawing[0-9]+\\.xml"[^>]*/>', "", txt)
  txt2 <- gsub('<Override[^>]*PartName="/xl/drawings/vmlDrawing[0-9]+\\.vml"[^>]*/>', "", txt2)
  if (txt2 != txt) writeLines(txt2, ct)
  old <- setwd(tmp)
  on.exit(setwd(old), add = TRUE)
  utils::zip(zipfile = path, files = list.files(".", recursive = TRUE))
  unlink(tmp, recursive = TRUE)
  invisible(path)
}

wb1 <- createWorkbook()
write_summary_sheet(wb1, "S70_100", "Summary Table survival 70-100", bottom_rule = TRUE)
write_sheet1(wb1, "S70_100")
saveWorkbook(wb1, file.path(OUT_DIR, "Table_1.xlsx"), overwrite = TRUE)
clean_xlsx(file.path(OUT_DIR, "Table_1.xlsx"))

wb2 <- createWorkbook()
write_summary_sheet(wb2, "e70", "Summary Table for e70", bottom_rule = FALSE)
write_sheet1(wb2, "e70")
saveWorkbook(wb2, file.path(OUT_DIR, "Table_2.xlsx"), overwrite = TRUE)
clean_xlsx(file.path(OUT_DIR, "Table_2.xlsx"))

message("wrote ", file.path(OUT_DIR, "Table_1.xlsx"), " and ",
        file.path(OUT_DIR, "Table_2.xlsx"))
