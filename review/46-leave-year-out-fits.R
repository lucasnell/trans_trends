# Leave-one-year-out cross-validation of the main, L1, L2, and Lead models (S7).
# (L2 was added after the results of the other three were known.)
# Each fit drops one year's counts from the likelihood but keeps that year's
# latent states and midges (review/stan/armm_ss_lnp_holdout.stan); simply
# deleting the rows would also delete the effect of that year's midges on
# later years. Saves, for each held-out count, the log probability averaged
# over draws, with the observation error integrated out as in review/45.
#
# Run from project root (existing results are skipped, so it can be resumed):
#   Rscript review/46-leave-year-out-fits.R setup      # data, compile, checks
#   Rscript review/46-leave-year-out-fits.R 1 2        # lane 1 of 2 (4 cores each)
#   Rscript review/46-leave-year-out-fits.R 2 2

source("scripts/00-preamble.R")
out_dir <- "rds_files/review/loyo"
dir.create(out_dir, showWarnings = FALSE)
args <- commandArgs(TRUE)
stan_file <- "review/stan/armm_ss_lnp_holdout.stan"
models <- c("main", "L1", "Lead", "L2")
d <- read_rds(data_rds)

# lpln(): log probability of a Poisson-lognormal count, from review/45
ex <- parse("review/45-lag-model-fit.R")
lhs <- vapply(ex, \(e) if (is.call(e) && identical(e[[1]], as.name("<-"))) paste(deparse(e[[2]]), collapse = "") else "", "")
i_l <- which(lhs == "lpln")
i_1 <- which(startsWith(vapply(ex, \(e) deparse(e)[1], ""), "J <- matrix"))[1]
quad <- new.env()                    # its own environment: review/45 also uses `e`
for (e in ex[i_1:i_l]) eval(e, quad)
lpln <- quad$lpln
stopifnot(length(quad$nodes) == 15,
          abs(sum(exp(sapply(0:200, lpln, m = 1, s = 0.8))) - 1) < 1e-5)   # sums to 1

if (args[1] == "setup") {
    mod <- rstan::stan_model(stan_file, auto_write = TRUE)
    for (m in models) {
        f <- read_rds(if (m == "main") model_rds else sprintf("rds_files/review/fit-%s.rds", m))
        stopifnot(all(f$stan_data$y == d$count))
        write_rds(f$stan_data, file.path(out_dir, sprintf("data-%s.rds", m)))
        if (m == "main") {
            # With nothing held out, the log posterior must equal the package's
            # up to a constant:
            s0 <- c(f$stan_data, list(n_in = nrow(d), idx_in = seq_len(nrow(d))))
            h <- suppressWarnings(rstan::sampling(mod, data = s0, chains = 1, iter = 2, refresh = 0,
                                                  control = list(max_treedepth = 1)))
            sm <- armm(count ~ midges_z + time_z + dist_z + (1 | taxon + taxon_plot + taxon_trans) +
                           (midges_z + time_z + dist_z | taxon) + offset(log(season_days)),
                       ~ time | trans + distf + taxon, ~ taxon, NULL, d, obs_error = TRUE,
                       distr = "lnorm_poisson", x_scale = FALSE, start = "stationary",
                       start_mean = ~ midges_z,
                       rstan_control = list(chains = 1, iter = 2, refresh = 0,
                                            control = list(max_treedepth = 1))) |> suppressWarnings()
            set.seed(1); n <- rstan::get_num_upars(h)
            stopifnot(n == rstan::get_num_upars(sm$stan))
            dif <- replicate(5, { u <- rnorm(n, 0, 0.3); rstan::log_prob(h, u) - rstan::log_prob(sm$stan, u) })
            cat("Log posterior minus package's, range over 5 points:", signif(diff(range(dif)), 2), "\n")
            stopifnot(diff(range(dif)) < 1e-5)
        }
        rm(f); invisible(gc())
    }
    quit(save = "no")
}

jobs <- expand.grid(year = sort(unique(d$year)), model = models, stringsAsFactors = FALSE)
jobs <- jobs[seq(as.integer(args[1]), nrow(jobs), as.integer(args[2])), ]
mod <- rstan::stan_model(stan_file, auto_write = TRUE)
for (j in seq_len(nrow(jobs))) {
    m <- jobs$model[j]; yr <- jobs$year[j]
    fn <- file.path(out_dir, sprintf("%s-%d.rds", m, yr))
    if (file.exists(fn)) next
    t0 <- Sys.time()
    out <- which(d$year == yr); s <- read_rds(file.path(out_dir, sprintf("data-%s.rds", m)))
    s$idx_in <- which(d$year != yr); s$n_in <- length(s$idx_in)
    fit <- rstan::sampling(mod, data = s, chains = 4, cores = 4, iter = 2000, seed = 130748637,
                           refresh = 0, pars = c("alpha", "sig_beta", "phi", "sig_proc", "sig_obs", "ly_pred"),
                           control = list(adapt_delta = 0.95, max_treedepth = 12))
    ly <- rstan::extract(fit, "ly_pred")[[1]][, out]; so <- rstan::extract(fit, "sig_obs")[[1]]
    ll <- sapply(seq_along(out), \(i) lpln(s$y[out[i]], ly[, i] + s$y_offset[out[i]], so))
    lme <- \(x) { a <- max(x); a + log(mean(exp(x - a))) }
    sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
    sm <- rstan::summary(fit, pars = c("alpha", "sig_beta", "phi", "sig_proc", "sig_obs"))$summary
    half <- seq_len(nrow(ll) / 2)
    write_rds(list(model = m, year = yr, row = out, elpd = apply(ll, 2, lme),
                   # Monte Carlo check: total from each half of the (permuted) draws
                   halves = c(sum(apply(ll[half, ], 2, lme)), sum(apply(ll[-half, ], 2, lme))),
                   ly_mean = colMeans(ly),
                   health = c(divergent = sum(sapply(sp, \(x) sum(x[, "divergent__"]))),
                              treedepth = sum(sapply(sp, \(x) sum(x[, "treedepth__"] >= 12))),
                              max_rhat = max(sm[, "Rhat"]), min_neff = min(sm[, "n_eff"]))), fn)
    cat(m, yr, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
