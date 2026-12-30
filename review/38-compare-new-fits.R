# S2, S4, S6: compares the fits added after the collaborator's reply
# (review/32-ext-helpers.R, run with review/38-run-fits.sh) with the current
# model (A_pkg) and the stationary start (B):
#   H        change = TRUE, free start (prior on each series' first-year state)
#   I        current model, half-normal(0, 1) prior on the among-taxa
#            intercept SD (S6)
#   A_trunc  current model, seasons truncated at 07/23 (S4; review/37)
#   H_trunc  free start, seasons truncated at 07/23
# H and H_trunc hit the maximum tree depth, so the tables use their long
# runs (H_long, H_trunc_long: 5,000 iterations, maximum tree depth 13); the
# short runs appear in the sampler-health table only.
# Run from project root:
#   Rscript review/38-compare-new-fits.R > review/38-compare-new-fits-output.txt 2>&1

source("review/32-ext-helpers.R")
options(width = 200, pillar.width = 200)

ids <- c("A_pkg", "B", "H_long", "I", "A_trunc", "H_trunc_long")
health_only <- c("H", "H_trunc")
stopifnot(all(file.exists(fit_rds(c(ids, health_only)))))
print(fit_specs |> filter(id %in% ids) |> select(id, desc) |> as.data.frame(), right = FALSE)
q3 <- \(x) sprintf("%.2f [%.2f, %.2f]", median(x), quantile(x, 0.025), quantile(x, 0.975))

health <- list(); pars <- list(); effects <- list(); sb1 <- list(); first <- list()
for (id in c(health_only, ids)) {
    f <- read_rds(fit_rds(id))
    spec <- filter(fit_specs, id == !!id)
    d <- fit_data(spec$data)
    midges_sd <- sd(log(d$midges / d$midge_days))
    time_sd <- sd(d$time)
    time_z_seq <- d |> distinct(time, time_z) |> arrange(time) |> getElement("time_z")
    fit <- f$stan
    sdat <- f$stan_data
    ex <- \(p) rstan::extract(fit, p)[[1]]

    # ---- health ----
    sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
    max_td <- if (isTRUE(spec$long)) 13 else 10     # transitions hitting the limit
    main <- intersect(c("alpha", "sig_beta", "phi", "sig_proc", "sig_obs", "m_init", "sig_init"),
                      fit@model_pars)
    if (!isTRUE(sdat$init_stat == 2)) main <- setdiff(main, c("m_init", "sig_init"))
    s_main <- rstan::summary(fit, pars = main)$summary
    s_lat <- rstan::summary(fit, pars = c("beta", "ly_pred"))$summary
    health[[id]] <- tibble(
        id, minutes = round(f$time_min, 1),
        divergent = sum(sapply(sp, \(x) sum(x[, "divergent__"]))),
        max_treedepth = sum(sapply(sp, \(x) sum(x[, "treedepth__"] >= max_td))),
        min_ebfmi = round(min(sapply(sp, \(x) { e <- x[, "energy__"]
            sum(diff(e)^2) / sum((e - mean(e))^2) })), 2),
        max_rhat_main = round(max(s_main[, "Rhat"], na.rm = TRUE), 3),
        min_neff_main = round(min(s_main[, "n_eff"], na.rm = TRUE)),
        max_rhat_latent = round(max(s_lat[, "Rhat"], na.rm = TRUE), 3),
        min_neff_latent = round(min(s_lat[, "n_eff"], na.rm = TRUE)))
    if (id %in% health_only) { rm(f, fit); invisible(gc()); next }

    # ---- parameters ----
    phi <- ex("phi")
    B <- ex("beta")
    sb <- ex("sig_beta")
    ts_first <- match(seq_len(ncol(phi)), sdat$p_groups)
    taxa <- gsub("^taxon", "", f$names_info$ar_names)
    stopifnot(identical(taxa, taxa_lvls))
    sb_names <- c("sd_taxa_intercept", "sd_plot_intercept", "sd_site_intercept",
                  "sd_taxa_midges", "sd_taxa_time", "sd_taxa_dist")
    stopifnot(identical(unname(f$names_info$rnd_names[, 2]),
                        c("taxon", "taxon_plot", "taxon_trans", "taxon", "taxon", "taxon")))
    is_free <- isTRUE(sdat$init_stat == 2)
    pars[[id]] <- tibble(
        id,
        par = c(paste0("phi_", taxa), "sig_proc", "sig_obs", "mean_intercept",
                sb_names, "sig_init", paste0("m_init_", taxa)),
        value = c(map_chr(seq_along(taxa), \(i) q3(phi[, i])),
                  q3(ex("sig_proc")), q3(ex("sig_obs")), q3(ex("alpha")[, 1]),
                  map_chr(1:6, \(i) q3(sb[, i])),
                  if (is_free) q3(ex("sig_init")) else NA_character_,
                  if (is_free) map_chr(seq_along(taxa), \(i) q3(ex("m_init")[, i]))
                  else rep(NA_character_, length(taxa))))

    # ---- among-taxa intercept SD: prior contraction (S6) ----
    prior_var <- if (isTRUE(sdat$sb1_hn == 1)) 1 - 2 / pi else 1.5 / 3^2
    sb1[[id]] <- tibble(id, prior = if (isTRUE(sdat$sb1_hn == 1)) "half-normal(0, 1)" else "gamma(1.5, 3)",
                        prior_mean = round(if (isTRUE(sdat$sb1_hn == 1)) sqrt(2 / pi) else 0.5, 2),
                        posterior = q3(sb[, 1]),
                        contraction = round(1 - var(sb[, 1]) / prior_var, 3))

    # ---- first-year latent state versus the second year (S2) ----
    # Mean over series of (posterior mean year-1 state minus year-2 state)
    ly <- colMeans(ex("ly_pred"))
    ts_id <- rep(seq_along(sdat$obs_per), sdat$obs_per)
    pos1 <- match(seq_along(sdat$obs_per), ts_id)
    first[[id]] <- tibble(id, taxon = taxa[sdat$p_groups],
                          y1 = ly[pos1], y2 = ly[pos1 + 1]) |>
        group_by(id, taxon) |>
        summarize(diff_1_2 = round(mean(y1 - y2), 2), .groups = "drop")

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
    rm(f, fit, B, ex); invisible(gc())
}

cat("\n== Sampler health ==\n")
print(bind_rows(health) |> as.data.frame())

cat("\n== Main parameters: median [95% interval] ==\n")
bind_rows(pars) |>
    pivot_wider(names_from = id, values_from = value) |>
    as.data.frame() |>
    print(right = FALSE)

cat("\n== Among-taxa intercept SD: prior and contraction (1 - posterior var / prior var) ==\n")
print(bind_rows(sb1) |> as.data.frame(), right = FALSE)

cat("\n== Mean (year-1 minus year-2) latent log rate, by taxon (posterior means) ==\n")
bind_rows(first) |>
    pivot_wider(names_from = id, values_from = diff_1_2) |>
    mutate(taxon = factor(taxon, levels = taxa_lvls)) |> arrange(taxon) |>
    as.data.frame() |> print()

fmt <- \(m, l, h, p) sprintf("%.2f [%.2f, %.2f] P=%.2f", m, l, h, p)
eff <- bind_rows(effects)
for (e in unique(eff$effect)) {
    cat("\n== ", e, ": median [95%] P(above no effect) ==\n", sep = "")
    eff |>
        filter(effect == e) |>
        mutate(cell = fmt(median, lo95, hi95, p_above_null),
               taxon = factor(taxon, levels = taxa_lvls)) |>
        select(taxon, id, cell) |>
        pivot_wider(names_from = id, values_from = cell) |>
        arrange(taxon) |>
        as.data.frame() |>
        print(right = FALSE)
}
write_csv(eff |> select(id, taxon, effect, median, lo95, hi95, p_above_null),
          "review/38-compare-new-fits-effects.csv")
