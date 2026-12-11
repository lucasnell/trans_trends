# Check the P1-P3 changes in trans_trends_pkg (TransTrendsPkg 1.0.6).
# Usage (from project root), with the updated package installed in LIB:
#   Rscript review/29-check-package-p1-p3.R LIB OLD_B_RDS > review/29-check-package-p1-p3-output.txt 2>&1
# Uses the package's own example data. Also compares random-effect indices
# (b_groups) and posterior draws with the version in renv (1.0.5), saved by
# review/29b-old-version-reference.R into the folder holding OLD_B_RDS.

args <- commandArgs(TRUE)
lib <- args[1]
suppressPackageStartupMessages({
    library(TransTrendsPkg, lib.loc = lib)
    library(rstan)
})
cat("TransTrendsPkg", as.character(packageVersion("TransTrendsPkg", lib.loc = lib)),
    "from", lib, "\n\n")

make_data <- function() {
    set.seed(1)
    b0 <- -4; x1_coef <- 1.5; x2_coefs <- runif(10, 1, 5)
    d <- data.frame(g1 = factor(rep(1:5, each = 20)), g2 = factor(rep(2:1, each = 50)),
                    x1 = runif(100), x2 = rnorm(100), x3 = factor(rep(1:4, 25)),
                    t = rep(1:10, 10), tg = factor(rep(1:10, each = 10)),
                    effort = exp(rnorm(100, 4)))
    d$y <- b0 + d$x1 * x1_coef +
        d$x2 * sapply(as.integer(interaction(d$g1, d$g2)), function(i) x2_coefs[i])
    d$y_poiss <- rpois(100, exp(d$y) * d$effort)
    d
}
d <- make_data()
form <- y_poiss ~ x1 * x2 + x3 + (x1 * x2 | g1 + g2) + (x3 | g1) + (1 | g2) +
    offset(log(effort))

# ---- P1: log_lik includes the offset ----
cat("==== P1 ====\n")
m <- armm(form, ~ t | tg + g1, ~ g1, NULL, d, distr = "lnorm_poisson",
          obs_error = TRUE, rstan_control = list(chains = 2, iter = 600, seed = 3,
                                                 refresh = 0))
s <- m$stan
dr <- rstan::extract(s, c("y_pred", "ly_pred", "sig_obs", "log_lik"))
y <- m$stan_data$y; off <- m$stan_data$y_offset
stopifnot(!is.null(off), length(off) == length(y))
manual <- sapply(seq_along(y), function(i)
    dpois(y[i], dr$y_pred[, i], log = TRUE) +
        dlnorm(dr$y_pred[, i], dr$ly_pred[, i] + off[i], dr$sig_obs, log = TRUE))
manual_no_off <- sapply(seq_along(y), function(i)
    dpois(y[i], dr$y_pred[, i], log = TRUE) +
        dlnorm(dr$y_pred[, i], dr$ly_pred[, i], dr$sig_obs, log = TRUE))
cat("max |Stan log_lik - manual with offset|:", signif(max(abs(dr$log_lik - manual)), 3), "\n")
cat("max |Stan log_lik - manual without offset|:",
    signif(max(abs(dr$log_lik - manual_no_off)), 3), "\n")
cat("Divergences:", sum(get_divergent_iterations(s)), "| max R-hat:",
    round(max(summary(s)$summary[, "Rhat"], na.rm = TRUE), 3), "\n")
print(suppressWarnings(loo(m)))

# ---- P2: priors argument ----
cat("\n==== P2 ====\n")
r <- tryCatch(armm(form, ~ t | tg + g1, ~ g1, NULL, d, distr = "lnorm_poisson",
                   obs_error = TRUE, priors = list(alpha = matrix(0, 1, 2)),
                   rstan_control = list(chains = 1, iter = 10)),
              error = function(e) conditionMessage(e))
cat("priors = list(...) ->", if (is.character(r)) r else "no error", "\n")

# ---- P3: unused factor levels are rejected ----
cat("\n==== P3 ====\n")
d2 <- d; d2$g1 <- factor(d2$g1, levels = c(levels(d2$g1), "unused"))
r <- tryCatch(armm(form, ~ t | tg + g1, ~ g1, NULL, d2, distr = "lnorm_poisson",
                   obs_error = TRUE, rstan_control = list(chains = 1, iter = 10)),
              error = function(e) conditionMessage(e))
cat("factor with an unused level ->", if (is.character(r)) r else "no error", "\n")

# b_groups unchanged when all levels are present
old_b <- readRDS(args[2])
cat("b_groups identical to version 1.0.5:", identical(unname(old_b),
                                                     unname(m$stan_data$b_groups)), "\n")

# Same seed and data as review/29b-old-version-reference.R: are the posterior
# draws unchanged apart from log_lik?
old_dr <- readRDS(file.path(dirname(args[2]), "old_draws.rds"))
new_dr <- rstan::extract(s, c("alpha", "phi", "sig_obs", "sig_proc"), permuted = FALSE)
cat("Posterior draws (alpha, phi, sig_obs, sig_proc) identical to 1.0.5:",
    isTRUE(all.equal(unname(old_dr), unname(new_dr))),
    "| max abs difference:", signif(max(abs(old_dr - new_dr)), 3), "\n")
