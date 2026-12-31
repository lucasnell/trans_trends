# Lagged midges (S7 in review/ISSUES.md; Oikos reviewer 2 asks whether
# predators respond to midges a year later, e.g. through fecundity).
# Fits the main model (scripts/04) with other midge predictors, on the same data:
#   L1    this year's and last year's midges (primary)
#   L2    last year's midges only
#   Lead  this year's and NEXT year's midges. A placebo: next year's midges
#         can't affect this year's catch, so this shows how large an "effect"
#         arises by chance when midges vary mostly among 12 years.
# The set of models was fixed before any of them was fitted.
#
# Last year's midges are `midges_z` one year earlier (same scaling, so the
# coefficients are comparable). There are none for 2008, but the stationary
# start with `start_mean` uses the series' mean in the first year, so all 12
# years are kept: 2008 is filled with the mean of the series' other lagged
# values, which leaves that mean unchanged. For Lead, 2019 is filled the same
# way, but there the filled value does enter the likelihood.
#
# Run from project root, one fit per process (~15 min, 4 cores):
#   Rscript review/43-lagged-midge-fits.R <id> > review/logs/43-<id>.log 2>&1

source("scripts/00-preamble.R")
id <- commandArgs(TRUE)[1]
stopifnot(id %in% c("L1", "L2", "Lead"))

fill <- \(x) replace(x, is.na(x), mean(x, na.rm = TRUE))
d <- read_rds(data_rds) |>
    group_by(taxon, trans, distance) |>
    arrange(year, .by_group = TRUE) |>
    mutate(midges_lag_z = fill(lag(midges_z)), midges_lead_z = fill(lead(midges_z))) |>
    ungroup() |>
    arrange(trans, distance, taxon, year)
stopifnot(nrow(d) == 1152, all(count(d, taxon, trans, distance)$n == 12), !anyNA(d$midges_lag_z))

rhs <- c(L1 = "midges_z + midges_lag_z", L2 = "midges_lag_z", Lead = "midges_z + midges_lead_z")[[id]]
form <- as.formula(sprintf(
    "count ~ %s + time_z + dist_z + (1 | taxon + taxon_plot + taxon_trans) +
     (%s + time_z + dist_z | taxon) + offset(log(season_days))", rhs, rhs))
t0 <- Sys.time()
# do.call() stores the formulas themselves in the fit's options:
fit <- do.call(armm, list(
    formula = form, time_form = ~ time | trans + distf + taxon, ar_form = ~ taxon,
    y_scale = NULL, data = d, obs_error = TRUE, distr = "lnorm_poisson",
    x_scale = FALSE, change = TRUE, start = "stationary",
    start_mean = as.formula(paste("~", rhs)),
    rstan_control = list(iter = 4000, chains = 4, cores = 4, seed = 130748637,
                         control = list(adapt_delta = 0.99, max_treedepth = 12))))
write_rds(fit, sprintf("rds_files/review/fit-%s.rds", id))
cat("Fit", id, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
