# Checks the main refit (rds_files/model-fit.rds; truncated data, stationary
# start with mean midges, TransTrendsPkg 1.0.7) and compares it with the
# prototype version of the same model (M_trunc; review/39) and with the
# package's old start on the same data (A_trunc; review/38). Run from project root:
#   Rscript review/41-check-main-refit.R > review/41-check-main-refit-output.txt 2>&1

source("review/32-ext-helpers.R")
options(width = 160)

m <- read_rds(model_rds)
o <- m$options
cat("Rows:", m$stan_data$n_obs, " change:", o$change, " start:", o$start,
    " start_mean:", deparse(o$start_mean), "\n")
d <- read_rds(data_rds)
stopifnot(o$change, o$start == "stationary", all(m$stan_data$y == d$count),
          isTRUE(all.equal(unname(m$stan_data$y_offset), log(d$season_days))))

# ---- Sampler health ----
sp <- rstan::get_sampler_params(m$stan, inc_warmup = FALSE)
s <- rstan::summary(m$stan, pars = c("alpha", "sig_beta", "phi", "sig_proc", "sig_obs"))$summary
s_lat <- rstan::summary(m$stan, pars = c("beta", "ly_pred", "y_pred"))$summary
cat("\n== Sampler health ==\n")
cat("Draws after warmup:", sum(sapply(sp, nrow)),
    "\nDivergences:", sum(sapply(sp, \(x) sum(x[, "divergent__"]))),
    "\nMaximum tree depth reached:", sum(sapply(sp, \(x) sum(x[, "treedepth__"] >= 10))),
    "\nE-BFMI by chain:", round(sapply(sp, \(x) { e <- x[, "energy__"]
        sum(diff(e)^2) / sum((e - mean(e))^2) }), 2),
    "\nMain parameters: max R-hat", round(max(s[, "Rhat"]), 3), ", min n_eff", round(min(s[, "n_eff"])),
    "\nLatent quantities: max R-hat", round(max(s_lat[, "Rhat"]), 3), ", min n_eff",
    round(min(s_lat[, "n_eff"])), "\n")

# ---- Parameters and effects against M_trunc and A_trunc ----
q3 <- \(x, k = 2) sprintf("%.*f [%.*f, %.*f]", k, median(x), k, quantile(x, 0.025), k, quantile(x, 0.975))
summ <- function(fit, sdat) {
    B <- rstan::extract(fit, "beta")[[1]]
    phi <- rstan::extract(fit, "phi")[[1]]
    sb <- rstan::extract(fit, "sig_beta")[[1]]
    f1 <- match(seq_along(taxa_lvls), sdat$p_groups)
    tz <- max(d$time_z)
    m10 <- log(10) / sd(log(d$midges / d$midge_days))
    each <- \(g, k) map_chr(seq_along(taxa_lvls), \(i) q3(g(i), k))
    c(set_names(each(\(i) phi[, i], 2), paste("phi", taxa_lvls)),
      set_names(each(\(i) 100 * (exp(B[, f1[i], 3] * tz / (1 - phi[, i])) - 1), 0),
                paste("time % total, long-run", taxa_lvls)),
      set_names(each(\(i) exp(B[, f1[i], 2] * m10), 2), paste("midges 10x, one year", taxa_lvls)),
      set_names(each(\(i) exp(B[, f1[i], 2] * m10 / (1 - phi[, i])), 2),
                paste("midges 10x, sustained", taxa_lvls)),
      sig_proc = q3(rstan::extract(fit, "sig_proc")[[1]]),
      sig_obs = q3(rstan::extract(fit, "sig_obs")[[1]]),
      set_names(map_chr(1:6, \(i) q3(sb[, i])),
                paste("SD", c("taxa intercept", "plot intercept", "site intercept",
                              "taxa midges", "taxa time", "taxa distance"))))
}
stopifnot(identical(gsub("^taxon", "", m$ar_names), taxa_lvls))
main <- summ(m$stan, m$stan_data)
M <- read_rds(fit_rds("M_trunc")); M <- summ(M$stan, M$stan_data)
A <- read_rds(fit_rds("A_trunc")); A <- summ(A$stan, A$stan_data)
cat("\n== Median [95% interval] ==\n")
print(data.frame(quantity = names(main), main = main, M_trunc = M, A_trunc = A,
                 row.names = NULL), right = FALSE)
if (file.exists("tables/effect-sizes.csv")) {
    cat("\n== tables/effect-sizes.csv, long-run total % change in time ==\n")
    read_csv("tables/effect-sizes.csv", col_types = cols()) |>
        filter(effect == "time_total_pct_change_longrun") |>
        mutate(across(where(is.numeric), \(x) round(x, 2))) |> as.data.frame() |> print()
}
