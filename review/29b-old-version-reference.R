# Reference values from the installed TransTrendsPkg (1.0.5, in renv) for
# review/29-check-package-p1-p3.R. Run from project root:
#   Rscript review/29b-old-version-reference.R OUT_DIR
# Writes b_groups and the posterior draws of a short fit to OUT_DIR.
suppressPackageStartupMessages(library(TransTrendsPkg))
out <- commandArgs(TRUE)[1]
cat("TransTrendsPkg", as.character(packageVersion("TransTrendsPkg")), "\n")
set.seed(1)
b0 <- -4; x1_coef <- 1.5; x2_coefs <- runif(10, 1, 5)
d <- data.frame(g1 = factor(rep(1:5, each = 20)), g2 = factor(rep(2:1, each = 50)),
                x1 = runif(100), x2 = rnorm(100), x3 = factor(rep(1:4, 25)),
                t = rep(1:10, 10), tg = factor(rep(1:10, each = 10)),
                effort = exp(rnorm(100, 4)))
d$y <- b0 + d$x1 * x1_coef +
    d$x2 * sapply(as.integer(interaction(d$g1, d$g2)), function(i) x2_coefs[i])
d$y_poiss <- rpois(100, exp(d$y) * d$effort)
form <- y_poiss ~ x1 * x2 + x3 + (x1 * x2 | g1 + g2) + (x3 | g1) + (1 | g2) +
    offset(log(effort))
m <- armm(form, ~ t | tg + g1, ~ g1, NULL, d, distr = "lnorm_poisson",
          obs_error = TRUE, rstan_control = list(chains = 2, iter = 600, seed = 3,
                                                 refresh = 0))
saveRDS(m$stan_data$b_groups, file.path(out, "old_b.rds"))
saveRDS(rstan::extract(m$stan, c("alpha", "phi", "sig_obs", "sig_proc"), permuted = FALSE),
        file.path(out, "old_draws.rds"))
