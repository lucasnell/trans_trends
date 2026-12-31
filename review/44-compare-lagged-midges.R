# Compares the lagged-midge fits (review/43) with the main refit (S7).
# With carryover phi, a one-year pulse of midges (10-fold) changes the log catch by
#   this year:  b0            one year later:  b1 + phi * b0
# where b0 and b1 are the coefficients of this year's and last year's midges.
# b1 is the EXTRA lagged effect, beyond carryover. If midges stay 10-fold
# higher, the long-run change is (b0 + b1) / (1 - phi).
# Run from project root:
#   Rscript review/44-compare-lagged-midges.R > review/44-compare-lagged-midges-output.txt 2>&1

source("scripts/00-preamble.R")
options(width = 170)
d <- read_rds(data_rds)
m10 <- log(10) / sd(log(d$midges / d$midge_days))     # 10-fold change, in SDs of log midges
q3 <- \(x) sprintf("%.2f [%.2f, %.2f]", median(x), quantile(x, .025), quantile(x, .975))
q3p <- \(x) sprintf("%s P=%.2f", q3(x), mean(x > 1))
files <- c(main = model_rds, set_names(sprintf("rds_files/review/fit-%s.rds", c("L1", "L2", "Lead")),
                                       c("L1", "L2", "Lead")))

m <- distinct(d, trans, distance, year, midges_z) |> group_by(trans, distance) |>
    arrange(year, .by_group = TRUE) |> mutate(lag = lag(midges_z)) |> ungroup() |> filter(!is.na(lag))
cat("Midges, this year vs last year: correlation", round(cor(m$midges_z, m$lag), 2),
    "; share of last year's midges that varies among years",
    round(summary(lm(lag ~ factor(year), m))$r.squared, 2), "\n")

health <- list(); eff <- list(); other <- list()
for (id in names(files)) {
    f <- read_rds(files[[id]]); s <- f$stan
    x <- colnames(f$stan_data$x)
    stopifnot(identical(gsub("^taxon", "", f$ar_names), taxa_lvls))
    sp <- rstan::get_sampler_params(s, inc_warmup = FALSE)
    sm <- rstan::summary(s, pars = c("alpha", "sig_beta", "phi", "sig_proc", "sig_obs"))$summary
    td <- f$options$rstan_control$control$max_treedepth; if (is.null(td)) td <- 10
    health[[id]] <- tibble(id, divergent = sum(sapply(sp, \(z) sum(z[, "divergent__"]))),
        max_treedepth_hits = sum(sapply(sp, \(z) sum(z[, "treedepth__"] >= td))),
        min_ebfmi = round(min(sapply(sp, \(z) { e <- z[, "energy__"]; sum(diff(e)^2) / sum((e - mean(e))^2) })), 2),
        max_rhat = round(max(sm[, "Rhat"]), 3), min_neff = round(min(sm[, "n_eff"])))
    B <- rstan::extract(s, "beta")[[1]]; phi <- rstan::extract(s, "phi")[[1]]
    a <- rstan::extract(s, "alpha")[[1]]; sb <- rstan::extract(s, "sig_beta")[[1]]
    f1 <- match(seq_along(taxa_lvls), f$stan_data$p_groups)
    col <- \(v, i) if (v %in% x) B[, f1[i], match(v, x)] else 0
    # random slopes follow the three intercept SDs, in the order of x:
    mid <- grep("^midges", x, value = TRUE)
    for (v in mid) other[[paste(id, v)]] <- tibble(id, predictor = v,
        mean_across_taxa = q3(a[, match(v, x)]), sd_among_taxa = q3(sb[, 3 + match(v, x) - 1]))
    eff[[id]] <- map_dfr(seq_along(taxa_lvls), \(i) {
        b0 <- col("midges_z", i); b1 <- col("midges_lag_z", i); bl <- col("midges_lead_z", i)
        p <- phi[, i]; has <- \(v, z) if (v %in% x) q3p(exp(m10 * z)) else NA
        tibble(id, taxon = taxa_lvls[i], phi = q3(p),
               this_year = has("midges_z", b0), extra_lag = has("midges_lag_z", b1),
               lead_placebo = has("midges_lead_z", bl),
               one_year_later = q3p(exp(m10 * (b1 + p * b0))),
               sustained = q3p(exp(m10 * (b0 + b1) / (1 - p))),
               time_longrun_pct = sprintf("%.0f [%.0f, %.0f]", median(z <- 100 * (exp(col("time_z", i) * max(d$time_z) / (1 - p)) - 1)),
                                          quantile(z, .025), quantile(z, .975)))
    })
    rm(f, s, B); invisible(gc())
}
cat("\n== Sampler health ==\n"); print(as.data.frame(bind_rows(health)))
cat("\n== Midge coefficients across taxa (per SD of log midges) ==\n")
print(as.data.frame(bind_rows(other)), right = FALSE)
cat("\nMultipliers of catch for 10-fold more midges: median [95%] P(above 1)\n")
for (v in c("this_year", "extra_lag", "lead_placebo", "one_year_later", "sustained", "phi", "time_longrun_pct")) {
    cat("\n== ", v, " ==\n", sep = "")
    bind_rows(eff) |> select(taxon, id, all_of(v)) |> filter(!is.na(.data[[v]])) |>
        pivot_wider(names_from = id, values_from = all_of(v)) |> as.data.frame() |> print(right = FALSE)
}

# ---- Could the placebo pick up a real lagged effect? ----
# Only if next year's midges are related to last year's, given this year's:
m3 <- distinct(d, trans, distance, year, midges_z) |> group_by(trans, distance) |>
    arrange(year, .by_group = TRUE) |>
    mutate(lag = lag(midges_z), lead = lead(midges_z)) |> ungroup() |>
    filter(!is.na(lag), !is.na(lead))
pc <- cor(resid(lm(lead ~ midges_z + year + factor(distance), m3)),
          resid(lm(lag ~ midges_z + year + factor(distance), m3)))
cat("\nLast year's vs next year's midges: correlation", round(cor(m3$lag, m3$lead), 2),
    "; given this year's midges, year, and distance", round(pc, 2), "\n")
yr <- m3 |> group_by(year) |> summarize(across(c(midges_z, lag, lead), mean))
cat("Same, for the", nrow(yr), "yearly means:", round(cor(resid(lm(lead ~ midges_z + year, yr)),
    resid(lm(lag ~ midges_z + year, yr))), 2), "\n")
