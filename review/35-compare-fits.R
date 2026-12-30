# S1-S3, S5: compares the model variants fitted in review/32-s2-s3-fits.R
# (all on the corrected data). For each fit: sampler health, main
# parameters, effect sizes (effect_size_draws() in scripts/00-preamble.R),
# and whether residuals are still shared within taxon x year (as in
# review/04). Run from project root:
#   Rscript review/35-compare-fits.R > review/35-compare-fits-output.txt 2>&1

source("review/32-ext-helpers.R")
options(width = 160, pillar.width = 160)

d <- new_fit_data()
midges_sd <- sd(log(d$midges / d$midge_days))
time_sd <- sd(d$time)
time_z_seq <- d |> distinct(time, time_z) |> arrange(time) |> getElement("time_z")
q3 <- \(x) sprintf("%.2f [%.2f, %.2f]", median(x), quantile(x, 0.025), quantile(x, 0.975))

# Fits from review/32 only (later fits, some on other data, are in review/38):
ids <- c("A_pkg", "A_ext", "B", "C", "D", "E", "F", "G", "C_long", "D_long", "G_long")
ids <- ids[file.exists(fit_rds(ids))]
cat("Fits found:", paste(ids, collapse = ", "), "\n")
print(fit_specs |> filter(id %in% ids) |> select(id, desc) |> as.data.frame(), right = FALSE)

health <- list(); pars <- list(); effects <- list(); resid <- list()

for (id in ids) {
    f <- read_rds(fit_rds(id))
    fit <- f$stan
    sdat <- f$stan_data
    spec <- f$spec
    ex <- \(p) rstan::extract(fit, p)[[1]]

    # ---- health ----
    sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
    main <- intersect(c("alpha", "sig_beta", "phi", "sig_proc", "sig_obs", "sig_yr"),
                      fit@model_pars)
    if ("sig_yr" %in% main && !isTRUE(sdat$n_yr > 0)) main <- setdiff(main, "sig_yr")
    s_main <- rstan::summary(fit, pars = main)$summary
    s_lat <- rstan::summary(fit, pars = c("beta", "ly_pred"))$summary
    health[[id]] <- tibble(
        id, minutes = round(f$time_min, 1),
        divergent = sum(sapply(sp, \(x) sum(x[, "divergent__"]))),
        max_treedepth = sum(sapply(sp, \(x) sum(x[, "treedepth__"] >= 10))),
        min_ebfmi = round(min(sapply(sp, \(x) { e <- x[, "energy__"]
            sum(diff(e)^2) / sum((e - mean(e))^2) })), 2),
        max_rhat_main = round(max(s_main[, "Rhat"], na.rm = TRUE), 3),
        min_neff_main = round(min(s_main[, "n_eff"], na.rm = TRUE)),
        max_rhat_latent = round(max(s_lat[, "Rhat"], na.rm = TRUE), 3),
        min_neff_latent = round(min(s_lat[, "n_eff"], na.rm = TRUE)))

    # ---- taxon slopes and phis ----
    phi <- ex("phi")
    B <- ex("beta")                       # draws x n_ts x n_coef
    ts_first <- match(seq_len(ncol(phi)), sdat$p_groups)
    taxa <- gsub("^taxon", "", f$names_info$ar_names)
    stopifnot(identical(taxa, taxa_lvls))
    sb <- ex("sig_beta")
    pars[[id]] <- tibble(
        id,
        par = c(paste0("phi_", taxa), "sig_proc", "sig_obs", "sig_yr",
                "sd_taxa_midges", "sd_taxa_time"),
        value = c(map_chr(seq_along(taxa), \(i) q3(phi[, i])),
                  q3(ex("sig_proc")), q3(ex("sig_obs")),
                  if (isTRUE(sdat$n_yr > 0)) q3(ex("sig_yr")) else NA_character_,
                  q3(sb[, 4]), q3(sb[, 5])))

    # ---- effect sizes ----
    effects[[id]] <- map_dfr(seq_along(taxa), \(i) {
        effect_size_draws(B[, ts_first[i], 2], B[, ts_first[i], 3], phi[, i],
                          spec$change, midges_sd, time_sd, time_z_seq) |>
            mutate(taxon = taxa[i])
    }) |>
        mutate(summ = map2(draws, null, summ_effect_draws)) |>
        select(-draws) |>
        unnest(summ) |>
        mutate(id = id)

    # ---- residuals shared within taxon x year (cf. review/04) ----
    ts_id <- rep(seq_along(sdat$obs_per), sdat$obs_per)
    first <- !duplicated(ts_id)
    yr <- sdat$time
    tx <- factor(taxa[sdat$p_groups[ts_id]], levels = taxa)
    ze <- colMeans(ex("ze"))
    if (length(ze) == sdat$n_obs) ze <- ze[!first]   # prototype: one per obs
    lyp <- colMeans(ex("ly_pred"))
    ypr <- colMeans(log(ex("y_pred")))
    obs_mean <- lyp + sdat$y_offset
    if (isTRUE(sdat$n_yr > 0) && sdat$yr_proc == 0) obs_mean <- obs_mean + colMeans(ex("yr_eff"))
    eo <- ypr - obs_mean
    r2 <- \(r, yy, tt) { m <- lm(r ~ factor(yy) * tt)
        c(r2 = summary(m)$r.squared, p = anova(lm(r ~ 1), m)[2, "Pr(>F)"],
          expected = (length(coef(m)) - 1) / (length(r) - 1)) }
    rp <- r2(ze, yr[!first], tx[!first])
    ro <- r2(eo, yr, tx)
    resid[[id]] <- tibble(id,
                          proc_r2 = round(rp[["r2"]], 3), proc_p = signif(rp[["p"]], 2),
                          obs_r2 = round(ro[["r2"]], 3), obs_p = signif(ro[["p"]], 2),
                          expected_r2 = round(ro[["expected"]], 3))
    rm(f, fit, B, ex); invisible(gc())
}

cat("\n== Sampler health ==\n")
print(bind_rows(health) |> as.data.frame())

cat("\n== Main parameters: median [95% interval] ==\n")
bind_rows(pars) |>
    pivot_wider(names_from = id, values_from = value) |>
    as.data.frame() |>
    print(right = FALSE)

cat("\n== Residuals: R^2 of year x taxon (posterior-mean residuals) ==\n")
cat("Process deviates exclude the shared effect; observation residuals exclude\n",
    "it when it is in the observation equation.\n", sep = "")
print(bind_rows(resid) |> as.data.frame())

# Effects aligned across parameterizations: with change = FALSE there is no
# pulse/sustained distinction, so its single value fills both rows.
eff <- bind_rows(effects) |>
    left_join(select(fit_specs, id, change), by = "id") |>
    mutate(row = case_when(
        effect %in% c("midges_10x_multiplier_sustained", "midges_10x_multiplier") ~ "midges 10x, sustained",
        effect == "midges_10x_multiplier_pulse" ~ "midges 10x, one year",
        effect %in% c("time_total_pct_change_longrun", "time_total_pct_change") ~ "time % total, long-run",
        effect == "time_total_pct_change_trend_from_start" ~ "time % total, trend from 2008",
        TRUE ~ NA_character_)) |>
    filter(!is.na(row))

fmt <- \(m, l, h, p) sprintf("%.2f [%.2f, %.2f] P=%.2f", m, l, h, p)
for (r in c("midges 10x, sustained", "midges 10x, one year",
            "time % total, long-run", "time % total, trend from 2008")) {
    cat("\n== ", r, ": median [95%] P(above no effect) ==\n", sep = "")
    eff |>
        filter(row == r) |>
        mutate(cell = fmt(median, lo95, hi95, p_above_null),
               taxon = factor(taxon, levels = taxa_lvls)) |>
        select(taxon, id, cell) |>
        pivot_wider(names_from = id, values_from = cell) |>
        arrange(taxon) |>
        as.data.frame() |>
        print(right = FALSE)
}
write_csv(eff |> select(id, taxon, effect, median, lo95, hi95, p_above_null),
          "review/35-compare-fits-effects.csv")
