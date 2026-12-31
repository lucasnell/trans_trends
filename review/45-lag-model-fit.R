# Which midge model predicts better (S7)? Approximate leave-one-out
# cross-validation (PSIS-LOO) for the main refit and the fits in review/43.
#
# The package's own log_lik can't be used: it conditions on each observation's
# own Poisson rate (y_pred), so nearly every Pareto k is too high. Here that
# rate is integrated out, leaving the Poisson-lognormal probability of each
# count given its latent state (ly_pred) and sig_obs. The integral uses
# 15-point adaptive Gauss-Hermite quadrature, checked below with integrate().
#
# Observations from one year share that year's midges, so the usual SE of a
# difference in elpd (expected log predictive density; higher is better), which
# treats all 1152 as independent, is too small. The SE is also given with the
# 12 years as the units.
# Run from project root (~1 min):
#   Rscript review/45-lag-model-fit.R > review/45-lag-model-fit-output.txt 2>&1

source("scripts/00-preamble.R")
options(width = 150)
d <- read_rds(data_rds)
n_draw <- 4000

J <- matrix(0, 15, 15); k <- 1:14                     # Gauss-Hermite nodes, weights
J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- sqrt(k / 2)
e <- eigen(J, symmetric = TRUE); nodes <- e$values; lw <- log(sqrt(pi) * e$vectors[1, ]^2)

# log P(y | m, s), y ~ Poisson(exp(th)), th ~ Normal(m, s); vectorized over draws
lpln <- function(y, m, s) {
    th <- (log(y + 0.5) * y + m / s^2) / (y + 1 / s^2)                 # start for Newton
    for (i in 1:50) {
        st <- (y - exp(th) - (th - m) / s^2) / (exp(th) + 1 / s^2)
        th <- th + pmax(-1, pmin(1, st))
        if (max(abs(st)) < 1e-9) break
    }
    h <- 1 / sqrt(exp(th) + 1 / s^2)
    L <- sapply(seq_along(nodes), \(j) {
        x <- th + sqrt(2) * h * nodes[j]
        dpois(y, exp(x), log = TRUE) + dnorm(x, m, s, log = TRUE) + nodes[j]^2 + lw[j]
    })
    L <- matrix(L, ncol = length(nodes))
    mx <- do.call(pmax, as.data.frame(L))
    mx + log(rowSums(exp(L - mx))) + log(sqrt(2) * h)
}
chk <- expand.grid(y = c(0, 3, 50, 800), m = c(-2, 2, 6), s = c(0.5, 0.9))
ref <- mapply(\(y, m, s) { md <- optimize(\(x) dpois(y, exp(x), TRUE) + dnorm(x, m, s, TRUE), c(-15, 15), maximum = TRUE)
    integrate(\(x) exp(dpois(y, exp(x), TRUE) + dnorm(x, m, s, TRUE) - md$objective),
              md$maximum - 6 * s, md$maximum + 6 * s, rel.tol = 1e-10, subdivisions = 2000)$value |> log() + md$objective },
    chk$y, chk$m, chk$s)
err <- max(abs(ref - mapply(lpln, chk$y, chk$m, chk$s)))
cat("Quadrature vs integrate(), max error in log probability:", signif(err, 2), "\n"); stopifnot(err < 1e-3)

files <- c(main = model_rds, set_names(sprintf("rds_files/review/fit-%s.rds", c("L1", "L2", "Lead")), c("L1", "L2", "Lead")))
res <- parallel::mclapply(files, \(fl) {
    f <- read_rds(fl); sd_ <- f$stan_data
    stopifnot(all(sd_$y == d$count))
    ly <- rstan::extract(f$stan, "ly_pred", permuted = FALSE)          # iterations x chains x obs
    so <- rstan::extract(f$stan, "sig_obs", permuted = FALSE)
    it <- round(seq(1, dim(ly)[1], length.out = n_draw / dim(ly)[2]))
    ly <- ly[it, , ]; so <- as.vector(so[it, , 1]); ch <- rep(seq_len(dim(ly)[2]), each = length(it))
    ll <- sapply(seq_len(sd_$n_obs), \(i) lpln(sd_$y[i], as.vector(ly[, , i]) + sd_$y_offset[i], so))
    lo <- loo::loo(ll, r_eff = loo::relative_eff(exp(ll), chain_id = ch))
    # whole years left out, also by importance sampling (check its Pareto k):
    ly_yr <- sapply(split(seq_len(ncol(ll)), d$year), \(j) rowSums(ll[, j]))
    lyo <- suppressWarnings(loo::loo(ly_yr, r_eff = loo::relative_eff(exp(ly_yr - max(ly_yr)), chain_id = ch)))
    list(loo = lo, k_year = lyo$diagnostics$pareto_k)
}, mc.cores = 2)
stopifnot(!any(sapply(res, inherits, "try-error")))

cat("\n== PSIS-LOO by model ==\n")
print(data.frame(model = names(res),
    elpd = sapply(res, \(r) round(r$loo$estimates["elpd_loo", 1], 1)),
    p_loo = sapply(res, \(r) round(r$loo$estimates["p_loo", 1], 1)),
    k_above_0.7 = sapply(res, \(r) sum(r$loo$diagnostics$pareto_k > 0.7)),
    max_k = sapply(res, \(r) round(max(r$loo$diagnostics$pareto_k), 2)),
    years_k_above_0.7 = sapply(res, \(r) sum(r$k_year > 0.7))), row.names = FALSE)

pw <- sapply(res, \(r) r$loo$pointwise[, "elpd_loo"])
se <- \(x) sqrt(length(x)) * sd(x)
cat("\n== Difference in elpd from the main model (positive = better than main) ==\n")
print(map_dfr(c("L1", "L2", "Lead"), \(v) { x <- pw[, v] - pw[, "main"]; y <- tapply(x, d$year, sum)
    tibble(model = v, diff = sum(x), se_obs = se(x), se_year = se(y), years_better = sum(y > 0)) }) |>
    mutate(across(where(is.double), \(x) round(x, 1))) |> as.data.frame(), row.names = FALSE)
cat("\n== Same differences by year ==\n")
print(round(sapply(c("L1", "L2", "Lead"), \(v) tapply(pw[, v] - pw[, "main"], d$year, sum)), 1))
cat("\n== Same differences by taxon ==\n")
print(round(sapply(c("L1", "L2", "Lead"), \(v) tapply(pw[, v] - pw[, "main"], d$taxon, sum)), 1))
cat("\nL1 minus Lead:", round(sum(z <- pw[, "L1"] - pw[, "Lead"]), 1), ", SE with years as units",
    round(se(tapply(z, d$year, sum)), 1), "\n")
