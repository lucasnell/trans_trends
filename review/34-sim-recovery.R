# S2, S3: parameter-recovery check of review/stan/armm_ss_lnp_ext.stan.
# Simulates one dataset from the model, in R code written separately from the
# Stan file, using posterior medians of a real fit (review/32) for the
# fixed effects, SDs, and phis, and fresh draws for every random effect and
# error. Refits the same variant and reports whether the 95% intervals cover
# the true values. Run from project root, one variant per process:
#   Rscript review/34-sim-recovery.R <id> > review/logs/34-sim-<id>.log 2>&1
# then, with no argument, summarize all simulated fits:
#   Rscript review/34-sim-recovery.R > review/34-sim-recovery-output.txt 2>&1

source("review/32-ext-helpers.R")
args <- commandArgs(trailingOnly = TRUE)
sim_rds <- \(id) file.path(ext_dir, sprintf("sim-%s.rds", id))

# Simulate y from the model (mirrors the Stan file's transformed parameters):
sim_model <- function(sdat, par, seed) {
    set.seed(seed)
    n_g <- sum(sdat$g_per_ff)
    z <- rnorm(sum(sdat$lev_per_g))
    use_yr <- sdat$n_yr > 0
    yr_eff <- if (use_yr) par$sig_yr * rnorm(sdat$n_yr)[sdat$yr_idx] else rep(0, sdat$n_obs)
    yr_in_proc <- use_yr && sdat$yr_proc == 1
    ly <- numeric(sdat$n_obs)
    beta <- matrix(NA, sdat$n_ts, sdat$n_coef)
    pos <- 1
    for (ts in 1:sdat$n_ts) {
        gpos <- 1
        for (c in 1:sdat$n_coef) {
            beta[ts, c] <- par$alpha[c]
            if (sdat$g_per_ff[c] > 0) {
                idx <- gpos:(gpos + sdat$g_per_ff[c] - 1)
                beta[ts, c] <- beta[ts, c] + sum(par$sig_beta[idx] * z[sdat$b_groups[ts, idx]])
                gpos <- gpos + sdat$g_per_ff[c]
            }
        }
        ph <- par$phi[sdat$p_groups[ts]]
        rows <- pos:(pos + sdat$obs_per[ts] - 1)
        xb <- as.vector(sdat$x[rows, , drop = FALSE] %*% beta[ts, ])
        s_innov <- sqrt(par$sig_proc^2 + if (yr_in_proc) par$sig_yr^2 else 0)
        # Stationary start; the shared effect is part of the first year's innovation:
        m1 <- if (sdat$change == 1) xb[1] / (1 - ph) else xb[1]
        dev1 <- if (yr_in_proc) {
            ph * s_innov / sqrt(1 - ph^2) * rnorm(1) + par$sig_proc * rnorm(1) + yr_eff[rows[1]]
        } else par$sig_proc / sqrt(1 - ph^2) * rnorm(1)
        ly[rows[1]] <- m1 + dev1
        if (sdat$init_stat == 2) {         # free start
            ly[rows[1]] <- par$m_init[sdat$p_groups[ts]] + par$sig_init * rnorm(1)
        }
        for (k in 2:length(rows)) {
            t <- rows[k]
            innov <- par$sig_proc * rnorm(1) + if (yr_in_proc) yr_eff[t] else 0
            ly[t] <- if (sdat$change == 1) {
                xb[k] + ph * ly[t - 1] + innov
            } else {
                xb[k] + ph * (ly[t - 1] - xb[k - 1]) + innov
            }
        }
        pos <- pos + sdat$obs_per[ts]
    }
    obs_mean <- ly + sdat$y_offset + if (use_yr && !yr_in_proc) yr_eff else 0
    y_pred <- exp(rnorm(sdat$n_obs, obs_mean, par$sig_obs))
    list(y = rpois(sdat$n_obs, y_pred), beta = beta)
}

if (length(args) == 1) {
    id <- args[1]
    real <- read_rds(fit_rds(id))
    sdat <- real$stan_data
    med <- \(p) { x <- rstan::extract(real$stan, p)[[1]]
        if (is.null(dim(x)) || length(dim(x)) == 1) median(x) else apply(x, 2, median) }
    par <- list(alpha = med("alpha"), sig_beta = med("sig_beta"), phi = med("phi"),
                sig_proc = med("sig_proc"), sig_obs = med("sig_obs"),
                sig_yr = if (sdat$n_yr > 0) med("sig_yr") else NULL,
                m_init = if (sdat$init_stat == 2) med("m_init") else NULL,
                sig_init = if (sdat$init_stat == 2) med("sig_init") else NULL)
    rm(real); invisible(gc())
    sim <- sim_model(sdat, par, seed = 20261221)
    sdat_sim <- sdat
    sdat_sim$y <- sim$y
    if (is.null(sdat_sim$sb1_hn)) sdat_sim$sb1_hn <- 0L   # fits made before this field
    if (is.null(sdat_sim$x1)) {                            # (unused when init_stat < 3)
        sdat_sim$x1 <- sdat$x[!duplicated(rep(seq_len(sdat$n_ts), sdat$obs_per)), , drop = FALSE]
    }
    t0 <- Sys.time()
    fit <- rstan::sampling(ext_model(), data = sdat_sim, iter = fit_iter,
                           chains = fit_chains, cores = fit_chains,
                           seed = fit_seed, control = fit_control,
                           pars = c("alpha", "sig_beta", "phi", "sig_proc",
                                    "sig_obs", "sig_yr", "m_init", "sig_init",
                                    "beta"))
    write_rds(list(id = id, par = par, true_beta = sim$beta, y = sim$y,
                   stan = fit, stan_data = sdat_sim,
                   time_min = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
              sim_rds(id))
    cat("Simulation fit", id, "done\n")
    quit(save = "no")
}

# Summary of all simulated fits:
options(width = 120)
for (id in fit_specs$id) {
    if (!file.exists(sim_rds(id))) next
    s <- read_rds(sim_rds(id))
    fit <- s$stan
    sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
    summ <- rstan::summary(fit)$summary
    cat(sprintf("\n== %s: %s ==\n", id, fit_specs$desc[fit_specs$id == id]))
    cat("Divergences:", sum(sapply(sp, \(x) sum(x[, "divergent__"]))),
        " max Rhat:", round(max(summ[, "Rhat"], na.rm = TRUE), 3),
        " min n_eff:", round(min(summ[, "n_eff"], na.rm = TRUE)), "\n")
    q <- \(p) { x <- rstan::extract(fit, p)[[1]]
        if (is.null(dim(x)) || length(dim(x)) == 1) x <- matrix(x)
        t(apply(x, 2, quantile, c(0.025, 0.5, 0.975))) }
    tab <- list()
    for (p in c("alpha", "sig_beta", "phi", "sig_proc", "sig_obs", "sig_yr",
                "m_init", "sig_init")) {
        if (is.null(s$par[[p]])) next
        qq <- q(p)
        tab[[p]] <- tibble(par = if (nrow(qq) > 1) sprintf("%s[%d]", p, 1:nrow(qq)) else p,
                           true = s$par[[p]], lo95 = qq[, 1], median = qq[, 2],
                           hi95 = qq[, 3])
    }
    # Taxon-level slopes (time series 1 of each taxon; slopes vary by taxon only):
    B <- rstan::extract(fit, "beta")[[1]]
    ts_first <- match(unique(s$stan_data$p_groups), s$stan_data$p_groups)
    for (ts in ts_first) for (cf in 2:3) {
        qq <- quantile(B[, ts, cf], c(0.025, 0.5, 0.975))
        tab[[length(tab) + 1]] <- tibble(
            par = sprintf("beta[taxon %d, %s]", s$stan_data$p_groups[ts],
                          c("midges", "time")[cf - 1]),
            true = s$true_beta[ts, cf], lo95 = qq[1], median = qq[2], hi95 = qq[3])
    }
    tab <- bind_rows(tab) |> mutate(covered = true >= lo95 & true <= hi95)
    print(tab |> mutate(across(where(is.numeric), \(x) round(x, 3))) |> as.data.frame())
    cat("Covered:", sum(tab$covered), "of", nrow(tab), "\n")
}
