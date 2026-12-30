# Helpers for the S1-S3 model checks (review/ISSUES.md). Sourced by
# review/32-s2-s3-fits.R and later scripts; not run on its own.
#
# - `new_fit_data()`: rebuilds the model data from the corrected but
#   untruncated data/myv_arth.csv (commit 29034cd) with the code in
#   scripts/02-clean-data.R, without
#   writing rds_files/data-fit.rds.
# - `ext_stan_data()`: Stan data for review/stan/armm_ss_lnp_ext.stan, built
#   with the same TransTrendsPkg internals that `armm()` uses.

source("scripts/00-preamble.R")

fit_formula <- count ~ midges_z + time_z + dist_z +
    (1 | taxon + taxon_plot + taxon_trans) +
    (midges_z + time_z + dist_z | taxon) +
    offset(log(season_days))
fit_time_form <- ~ time | trans + distf + taxon
fit_ar_form <- ~ taxon

ext_dir <- "rds_files/review"
if (!dir.exists(ext_dir)) dir.create(ext_dir)
new_data_rds <- file.path(ext_dir, "data-fit-new.rds")
# Seasons truncated at a common end date (S4; written by review/37):
trunc_data_rds <- file.path(ext_dir, "data-fit-trunc.rds")

new_fit_data <- function() {
    if (file.exists(new_data_rds)) return(read_rds(new_data_rds))
    # Untruncated data (commit 29034cd); data/myv_arth.csv has been truncated
    # at a common season end since 2026/12/23 (review/37):
    ex <- parse("scripts/02-clean-data.R")
    is_rw <- vapply(ex, \(e) grepl("write_rds|read_csv", paste(deparse(e), collapse = "")),
                    logical(1))
    stopifnot(sum(is_rw) == 2)
    env <- new.env(parent = globalenv())
    env$myv_arth <- read_csv(pipe("git show 29034cd:data/myv_arth.csv"), col_types = cols())
    for (e in ex[!is_rw]) eval(e, env)
    d <- env$data_fit
    write_rds(d, new_data_rds)
    d
}

fit_data <- function(which = "all") {
    switch(which, all = new_fit_data(), trunc = read_rds(trunc_data_rds))
}

# Stan data as built by armm() (TransTrendsPkg 1.0.6), plus the new fields.
#   init_stat: 0 = package start, 1 = stationary start, 2 = free start,
#              3 = stationary start with the series' mean midges_z in year 1
#              (time and distance at their first-year values), 4 = as 3 with
#              a free first-year SD
#   yr: NULL (no shared effect) or a factor (e.g. taxon x year)
#   sb1_hn: 1 = half-normal(0, 1) prior on sig_beta[1] (among-taxa intercept
#           SD) instead of the package's gamma(1.5, 3)
ext_stan_data <- function(d, change = TRUE, init_stat = 0L, yr = NULL,
                          yr_proc = 0L, sb1_hn = 0L) {
    env <- list2env(as.list(d))
    obs_per <- TransTrendsPkg:::check_len_sort_data(fit_formula, fit_time_form,
                                                    fit_ar_form, env)
    # armm() reorders data by series and time if needed; the scripts already
    # sort it, so confirm no reordering happened (yr below relies on it):
    stopifnot(identical(get("count", env), d$count),
              identical(get("time", env), d$time))
    sdat <- TransTrendsPkg:::make_coef_objects(fit_formula, fit_time_form,
                                               fit_ar_form, env, obs_per,
                                               ar_bound = FALSE, x_scale = FALSE)
    sdat$change <- as.integer(change)
    attr_names <- sdat[c("ar_names", "rnd_names", "rnd_lvl_names")]
    sdat$ar_names <- sdat$rnd_names <- sdat$rnd_lvl_names <- NULL
    sdat$x_means_sds <- NULL
    sdat$y_offset <- TransTrendsPkg:::extract_offset(fit_formula, env)
    sdat$init_stat <- as.integer(init_stat)
    # First-year predictor rows for init_stat 3 and 4:
    ts_id <- rep(seq_len(sdat$n_ts), sdat$obs_per)
    stopifnot(is.matrix(sdat$x))
    x1 <- sdat$x[!duplicated(ts_id), , drop = FALSE]
    mid_col <- which(colnames(sdat$x) == "midges_z")
    stopifnot(length(mid_col) == 1)
    x1[, mid_col] <- tapply(sdat$x[, mid_col], ts_id, mean)
    sdat$x1 <- x1
    if (is.null(yr)) {
        sdat$n_yr <- 0L
        sdat$yr_idx <- rep(0L, sdat$n_obs)
    } else {
        stopifnot(is.factor(yr), length(yr) == sdat$n_obs)
        yr <- droplevels(yr)
        sdat$n_yr <- nlevels(yr)
        sdat$yr_idx <- as.integer(yr)
    }
    sdat$yr_proc <- as.integer(yr_proc)
    sdat$sb1_hn <- as.integer(sb1_hn)
    attr(sdat, "names_info") <- attr_names
    sdat
}

ext_model <- function() {
    rstan::stan_model("review/stan/armm_ss_lnp_ext.stan",
                      model_name = "armm_ss_lnp_ext", auto_write = TRUE)
}

# Model variants. A_pkg is the package's armm() itself.
fit_specs <- tribble(
    ~id,      ~change, ~init_stat, ~yr,          ~yr_proc, ~desc,
    "A_pkg",  TRUE,    0L,         "none",       0L,       "Package model (current paper model), new data",
    "A_ext",  TRUE,    0L,         "none",       0L,       "Same model via the prototype Stan file (code check)",
    "B",      TRUE,    1L,         "none",       0L,       "change = TRUE, stationary start",
    "C",      TRUE,    1L,         "taxon_year", 0L,       "change = TRUE, stationary start, taxon x year in observation",
    "D",      TRUE,    1L,         "taxon_year", 1L,       "change = TRUE, stationary start, taxon x year in process",
    "E",      FALSE,   1L,         "none",       0L,       "change = FALSE, stationary start",
    "F",      FALSE,   1L,         "taxon_year", 0L,       "change = FALSE, stationary start, taxon x year in observation",
    "G",      FALSE,   1L,         "taxon_year", 1L,       "change = FALSE, stationary start, taxon x year in process"
)

# C, D, and G hit the maximum tree depth or had low E-BFMI or high R-hat
# (review/35-compare-fits-output.txt), so they are refitted with more
# iterations and a larger maximum tree depth:
long_ids <- c("C", "D", "G")
fit_specs <- bind_rows(
    mutate(fit_specs, long = FALSE),
    fit_specs |>
        filter(id %in% long_ids) |>
        mutate(id = paste0(id, "_long"), desc = paste0(desc, " (long run)"),
               long = TRUE))
# Added after the collaborator's reply (2026/12/22): the year x taxon effect is
# dropped; free start (prior on each series' first-year latent state), prior
# sensitivity for the among-taxa intercept SD, and seasons truncated at a
# common end date (review/37).
fit_specs <- fit_specs |>
    mutate(sb1_hn = 0L, data = "all") |>
    bind_rows(tribble(
        ~id,       ~change, ~init_stat, ~yr,    ~yr_proc, ~sb1_hn, ~data,   ~desc,
        "H",       TRUE,    2L,         "none", 0L,       0L,      "all",   "change = TRUE, free start",
        "I",       TRUE,    0L,         "none", 0L,       1L,      "all",   "Package model, half-normal(0, 1) on among-taxa intercept SD",
        "A_trunc", TRUE,    0L,         "none", 0L,       0L,      "trunc", "Package model, seasons truncated at 07/23",
        "H_trunc", TRUE,    2L,         "none", 0L,       0L,      "trunc", "change = TRUE, free start, seasons truncated at 07/23") |>
        mutate(long = FALSE))
# Stationary-style starts on the truncated data (2026/12/23):
fit_specs <- bind_rows(fit_specs, tribble(
    ~id,       ~change, ~init_stat, ~yr,    ~yr_proc, ~sb1_hn, ~data,   ~desc,
    "B_trunc", TRUE,    1L,         "none", 0L,       0L,      "trunc", "change = TRUE, stationary start, seasons truncated at 07/23",
    "M_trunc", TRUE,    3L,         "none", 0L,       0L,      "trunc", "change = TRUE, stationary start with mean midges, seasons truncated",
    "N_trunc", TRUE,    4L,         "none", 0L,       0L,      "trunc", "As M_trunc with a free first-year SD") |>
    mutate(long = FALSE))
# H hit the maximum tree depth with R-hat up to 1.08 (review/38), so it is
# refitted with the long settings, as C, D, and G were:
fit_specs <- bind_rows(fit_specs,
                       fit_specs |> filter(id %in% c("H", "H_trunc")) |>
                           mutate(id = paste0(id, "_long"),
                                  desc = paste0(desc, " (long run)"), long = TRUE))
long_iter <- 5000L
long_control <- list(adapt_delta = 0.99, max_treedepth = 13)

fit_rds <- function(id) file.path(ext_dir, sprintf("fit-%s.rds", id))

# Shared sampler settings (fewer iterations than 04-fit_models.R's 6000):
fit_iter <- 3000L
fit_chains <- 4L
fit_seed <- 130748637L
fit_control <- list(adapt_delta = 0.99)
