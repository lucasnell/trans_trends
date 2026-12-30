# S2: checks the `start` and `start_mean` arguments of armm() added in
# TransTrendsPkg 1.0.7. Run from project root, with the new version in LIB and
# reference draws from 1.0.6 (made by review/29b-old-version-reference.R) in REF:
#   Rscript review/40-check-package-start.R LIB REF > review/40-check-package-start-output.txt 2>&1

args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
suppressPackageStartupMessages(library(TransTrendsPkg))
source("review/32-ext-helpers.R")
cat("TransTrendsPkg", as.character(packageVersion("TransTrendsPkg")), "\n")
quiet <- \(x) suppressWarnings(x)     # short runs: sampler warnings expected
max_diff <- \(a, b) signif(max(abs(a - b)), 3)

# Example data, as in review/29b:
set.seed(1)
b0 <- -4; x1_coef <- 1.5; x2_coefs <- runif(10, 1, 5)
d <- data.frame(g1 = factor(rep(1:5, each = 20)), g2 = factor(rep(2:1, each = 50)),
                x1 = runif(100), x2 = rnorm(100), x3 = factor(rep(1:4, 25)),
                t = rep(1:10, 10), tg = factor(rep(1:10, each = 10)),
                effort = exp(rnorm(100, 4)))
d$y <- b0 + d$x1 * x1_coef +
    d$x2 * sapply(as.integer(interaction(d$g1, d$g2)), function(i) x2_coefs[i])
d$y_poiss <- rpois(100, exp(d$y) * d$effort)
d$y_norm <- as.numeric(scale(d$y)) + rnorm(100, sd = 0.3)

# ---- 1. Default (start = "fixed") is unchanged from 1.0.6 ----
form <- y_poiss ~ x1 * x2 + x3 + (x1 * x2 | g1 + g2) + (x3 | g1) + (1 | g2) +
    offset(log(effort))
m <- quiet(armm(form, ~ t | tg + g1, ~ g1, NULL, d, distr = "lnorm_poisson",
                obs_error = TRUE, rstan_control = list(chains = 2, iter = 600, seed = 3,
                                                       refresh = 0, cores = 2)))
old_dr <- readRDS(file.path(args[2], "old_draws.rds"))
new_dr <- rstan::extract(m$stan, c("alpha", "phi", "sig_obs", "sig_proc"), permuted = FALSE)
cat("\n1. Default start, same seed: max abs difference from 1.0.6 draws:",
    max_diff(old_dr, new_dr), "\n")
stopifnot(isTRUE(all.equal(unname(old_dr), unname(new_dr))))

# ---- 2. First latent states follow the stated formula ----
# Recomputed in R from each draw, for both state-space models, both `change`
# settings, and time steps of 1 and 2:
cat("\n2. First latent states, Stan vs. R (max abs difference):\n")
for (distr in c("lnorm_poisson", "normal")) for (change in c(TRUE, FALSE)) for (gap in 1:2) {
    d2 <- d; d2$t <- d2$t * gap
    f <- if (distr == "normal") y_norm ~ x1 + x2 + (1 | g1) else
        y_poiss ~ x1 + x2 + (1 | g1) + offset(log(effort))
    m <- quiet(armm(f, ~ t | tg + g1, ~ g1, NULL, d2, distr = distr, obs_error = TRUE,
                    x_scale = FALSE, change = change, start = "stationary",
                    start_mean = ~ x1,
                    rstan_control = list(chains = 1, iter = 100, seed = 3, refresh = 0)))
    dr <- rstan::extract(m$stan)
    s <- m$stan_data
    first <- cumsum(c(1, head(s$obs_per, -1)))
    # Series are sorted by tg within g1, i.e. the original row order here:
    x_exp <- cbind(1, as.numeric(tapply(d2$x1, d2$tg, mean)), d2$x2[first])
    stopifnot(isTRUE(all.equal(unname(s$x_start), x_exp)))
    lat <- if (distr == "normal") dr$y_pred else dr$ly_pred
    dif <- sapply(seq_len(s$n_ts), \(i) {
        ph <- dr$phi[, s$p_groups[i]]^gap
        mu <- as.numeric(dr$beta[, i, ] %*% x_exp[i, ])
        if (change) mu <- mu / (1 - ph)
        max(abs(mu + dr$sig_proc / sqrt(1 - ph^2) * dr$ze_start[, i] - lat[, first[i]]))
    })
    cat(sprintf("   %-13s change = %-5s time step %d: %s\n", distr, change, gap,
                signif(max(dif), 3)))
    stopifnot(max(dif) < 1e-6)
}

# ---- 3. Same posterior as the prototype (init_stat = 3) on the paper's data ----
# The log posteriors should differ only by a constant across parameter values.
d_fit <- fit_data("trunc")
m <- quiet(armm(fit_formula, fit_time_form, fit_ar_form, NULL, d_fit, obs_error = TRUE,
                distr = "lnorm_poisson", x_scale = FALSE, change = TRUE,
                start = "stationary", start_mean = ~ midges_z,
                rstan_control = list(chains = 1, iter = 60, seed = 3, refresh = 0,
                                     control = list(max_treedepth = 6))))
sdat <- ext_stan_data(d_fit, change = TRUE, init_stat = 3L)
stopifnot(isTRUE(all.equal(unname(m$stan_data$x_start), unname(sdat$x1))))
proto <- quiet(rstan::sampling(ext_model(), data = sdat, chains = 1, iter = 2, seed = 1,
                               refresh = 0, control = list(max_treedepth = 1)))
dr <- rstan::extract(m$stan)
ts_id <- rep(seq_len(sdat$n_ts), sdat$obs_per)
is_first <- !duplicated(ts_id)
lp <- sapply(seq(1, 30, 3), \(i) {
    p <- list(alpha = dr$alpha[i, ], z = dr$z[i, ], phi = dr$phi[i, ],
              sig_beta = dr$sig_beta[i, ], sig_proc = dr$sig_proc[i],
              sig_obs = dr$sig_obs[i], y_pred = dr$y_pred[i, ])
    ze <- numeric(sdat$n_obs)
    ze[is_first] <- dr$ze_start[i, ]
    ze[!is_first] <- dr$ze[i, ]
    p_pkg <- c(p, list(ze = dr$ze[i, ], ze_start = dr$ze_start[i, ]))
    p_ext <- c(p, list(ze = ze, ze0 = numeric(0), z_yr = numeric(0), sig_yr = numeric(0),
                       m_init = numeric(0), sig_init = numeric(0)))
    c(pkg = rstan::log_prob(m$stan, rstan::unconstrain_pars(m$stan, p_pkg)),
      ext = rstan::log_prob(proto, rstan::unconstrain_pars(proto, p_ext)))
})
dif <- lp["pkg", ] - lp["ext", ]
cat("\n3. Log posterior, package minus prototype, at", ncol(lp), "draws: range of values",
    signif(diff(range(lp["pkg", ])), 4), "; range of differences", signif(diff(range(dif)), 3), "\n")
stopifnot(diff(range(dif)) < 1e-6 * diff(range(lp["pkg", ])))

# ---- 4. Invalid input gives an error ----
cat("\n4. Error messages:\n")
try_armm <- \(f = y_poiss ~ x1 + x2 + (1 | g1), obs_error = TRUE, ...) {
    r <- tryCatch(armm(f, ~ t | tg + g1, ~ g1, NULL, d, distr = "lnorm_poisson",
                       obs_error = obs_error, ..., rstan_control = list(chains = 1, iter = 10)),
                  error = conditionMessage)
    stopifnot(is.character(r))
    cat("   -", gsub("\n", " ", trimws(r)), "\n")
}
try_armm(start = "other")
try_armm(start_mean = ~ x1)
try_armm(obs_error = FALSE, start = "stationary")
try_armm(start = "stationary", start_mean = "x1")
try_armm(start = "stationary", start_mean = ~ x3)
try_armm(y_poiss ~ x1 * x2 + (1 | g1), start = "stationary", start_mean = ~ x1)
cat("\nAll checks passed.\n")
