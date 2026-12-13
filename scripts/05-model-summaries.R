
#'
#' This file creates plots of coefficient estimates from the model fit.
#'



# =============================================================================*
# Preliminaries ----
# =============================================================================*

source("scripts/00-preamble.R")


# Standard deviation of log-transformed midge catch rate:
midges_sd <- with(read_rds(data_rds), sd(log(midges / midge_days)))


model_fit <- read_rds(model_rds)






# =============================================================================*
# Individual estimates ----
# =============================================================================*



#'
#' Posterior draws for random effect estimates
#' (Using an inline function to avoid cluttering environment)
#'
re_draws <- model_fit |>
    (function(model) {
        stopifnot(inherits(model, "armmMod"))
        fef <- rstan::extract(model$stan, "alpha")[[1]]
        colnames(fef) <- colnames(model$stan_data$x)

        sigma_names <- names(model$stan)[grepl("^sig_beta\\[", names(model$stan))]
        z_names <- names(model$stan)[grepl("^z\\[", names(model$stan))]

        S <- lapply(1:length(sigma_names),
                    function(i) {
                        Si <- rstan::extract(model$stan, sigma_names[i])[[1]]
                        matrix(as.numeric(Si), length(Si),
                               model$stan_data$lev_per_g[i])
                    }) |>
            do.call(what = cbind)
        Z <- do.call(cbind, rstan::extract(model$stan, z_names))
        R <- S * Z

        # Combining random and fixed effects:
        E <- R
        for (i in 1:nrow(model$rnd_lvl_names)) {
            .f <- fef[,model$rnd_lvl_names$Name[i]]
            E[,i] <- E[,i] + .f
        }

        out <- model$rnd_lvl_names |>
            as_tibble() |>
            mutate(iters = map(1:n(), ~ E[,.x])) |>
            filter(Name != "(Intercept)", Groups == "taxon") |>
            select(-Groups) |>
            rename(taxon = Level, coef = Name) |>
            mutate(coef = str_remove(coef, "_z$")) |>
            mutate(coef = make_coef_fct(coef))

        return(out)
    })()


#'
#' Creates subpanels for taxon-specific values for each predictor parameter
#'
coef_indiv_plotter <- function(.coef) {

    .coef <- match.arg(tolower(.coef), levels(re_draws$coef))

    .xlab <- list(time = "Time response", dist = "Distance response",
                  midges = "Midge response")[[.coef]]

    .dd <- re_draws |>
        filter(coef == .coef) |>
        mutate(med = map_dbl(iters, ~ median(.x)),
               lo = map_dbl(iters, ~ unname(quantile(.x, 0.16))),
               hi = map_dbl(iters, ~ unname(quantile(.x, 0.84))),
               lo2 = map_dbl(iters, ~ unname(quantile(.x, 0.025))),
               hi2 = map_dbl(iters, ~ unname(quantile(.x, 0.975)))) |>
        mutate(taxon = factor(taxon, levels = taxa_lvls, labels = taxa_labs),
               taxon = fct_reorder(taxon, desc(med)),
               taxon_int = as.integer(taxon))

    .plot <- .dd |>
        ggplot(aes(med, taxon_int)) +
        geom_vline(xintercept = 0, color = "gray50")+
        geom_violin(data = .dd |> select(taxon_int, taxon, iters) |> unnest(iters),
                    aes(x = iters, fill = taxon),
                    position = "identity", alpha = 0.25, color = NA) +
        geom_segment(aes(x = lo2, xend = hi2, yend = taxon_int, color = taxon),
                     linewidth = 0.5) +
        geom_linerange(aes(xmin = lo, xmax = hi, color = taxon),
                       linewidth = 1.5) +
        geom_point(aes(fill = taxon, shape = taxon), size = 3)+
        scale_y_continuous(breaks = 1:6, labels = levels(.dd$taxon)) +
        scale_x_continuous(.xlab, breaks = c(-1, 0, 1)) +
        scale_color_manual(NULL, values = taxa_pal) +
        scale_fill_manual(NULL, values = taxa_pal) +
        scale_shape_manual(NULL, values = taxa_shapes) +
        coord_cartesian(xlim = 1.1 * c(-1, 1), ylim = c(0, 7), expand = FALSE) +
        theme(axis.text.x = element_text(size = 8,
                                         margin = margin(0,0,0,t=2)),
              axis.title.x = element_text(size = 10,
                                          margin = margin(0,0,0,t=0)),
              axis.title.y = element_blank(),
              axis.text.y = element_text(size = 8,
                                         margin = margin(0,0,0,r=3)),
              plot.margin = margin(t=12, r=0, b=0, l=0),
              legend.position = "none")

    return(.plot)
}



coef_p <- levels(re_draws$coef) |>
    map(coef_indiv_plotter) |>
    do.call(what = patchwork::wrap_plots) +
    plot_layout(ncol = 1) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag.position = c(0, 1))

# coef_p

# save_plot("coeffs-indiv", coef_p, w = 3.5, h = 6)






# =============================================================================*
# Mean and SD of estimates ----
# =============================================================================*




#' Process data and use one of extract posterior densities or uncertainty
#' intervals on either fixed effects or random effect SDs:
extract_effect_info <- function(model, effect_type, output) {

    # model = model_fit; effect_type = "error"; output = "density"
    # rm(model, effect_type, output, extract_post_ui, out_fn, out)
    # rm(par_name, all_cols)

    stopifnot(inherits(model, "armmMod"))

    effect_type <- match.arg(tolower(effect_type), c("fixed", "random", "error"))
    output <- match.arg(tolower(output), c("density", "ui"))

    #' Extract uncertainty intervals (68% and 95%) for the fixed effects
    #' and for the random effect SDs
    extract_post_ui <- function(z) {
        ui68 <- unname(quantile(z[["value"]], c(0.16, 0.84)))
        ui95 <- unname(quantile(z[["value"]], c(0.025, 0.975)))
        tibble(coef = z[["coef"]][1],
               x = c(ui68[1], ui95[1]),
               xend = c(ui68[2], ui95[2]),
               type = factor(c(68, 95)))
    }

    out_fn <- switch(output,
                     density = identity,
                     ui = extract_post_ui)

    if (effect_type == "error") {
        out <- model$stan |>
            rstan::extract(pars = c("sig_proc", "sig_obs", "sig_beta")) |>
            do.call(what = cbind) |>
            as.data.frame() |>
            set_names(c("sig_proc", "sig_obs", "int_tax", "int_plot",
                        "int_trans", "midges", "time", "dist")) |>
            as_tibble() |>
            select(sig_proc, sig_obs, int_plot, int_trans) |>
            pivot_longer(everything(), names_to = "coef") |>
            mutate(coef = case_when(coef == "sig_proc" ~ "Process",
                                    coef == "sig_obs" ~ "Observation",
                                    coef == "int_plot" ~ "Taxon × plot",
                                    coef == "int_trans" ~ "Taxon × site") |>
                       factor(levels = c("Taxon × site", "Taxon × plot",
                                         "Process", "Observation"))) |>
            split(~ coef) |>
            map(out_fn) |>
            list_rbind()

        return(out)
    }

    if (effect_type == "fixed") {
        par_name <- "alpha"
        all_cols <- c("int", "midges", "time", "dist")
    } else {
        par_name <- "sig_beta"
        all_cols <- c("int_tax", "int_plot", "int_trans", "midges", "time", "dist")
    }

    out <- model$stan |>
        rstan::extract(pars = par_name) |>
        do.call(what = cbind) |>
        as.data.frame() |>
        set_names(all_cols) |>
        as_tibble() |>
        select(midges, time, dist) |>
        pivot_longer(everything(), names_to = "coef") |>
        mutate(coef = make_coef_fct(coef)) |>
        split(~ coef) |>
        map(out_fn) |>
        list_rbind()

    return(out)

}





slope_density_df <- extract_effect_info(model_fit, "fixed", "density")
slope_sd_density_df <- extract_effect_info(model_fit, "random", "density")

slope_ui_df <- extract_effect_info(model_fit, "fixed", "ui") |>
    mutate(y = -0.2 - 0.2 * (as.integer(coef)-1))
slope_sd_ui_df <- extract_effect_info(model_fit, "random", "ui") |>
    mutate(y = -0.2 - 0.2 * (as.integer(coef)-1))


coef_mean_p <- slope_density_df |>
    ggplot(aes(value)) +
    geom_vline(xintercept = 0, color = "gray50")+
    geom_hline(yintercept = 0, color = "gray50")+
    geom_segment(data = slope_ui_df,
              aes(x = x, y = y, xend = xend, yend = y, color = coef, linewidth = type)) +
    stat_density(aes(fill = coef, color = coef),
                 alpha = 0.5, linewidth = 0.5, position = "identity") +
    geom_text(data = tibble(coef = factor(c("time", "dist", "midges")),
                            value = rep(-1.3, 3),
                            y = 5 - (0:2 * 0.4),
                            lab = c("Time", "Distance", "Midges")),
              aes(y = y, label = lab, color = coef), hjust = 0, vjust = 1,
              fontface = "bold", size = 10 / 2.8) +
    scale_fill_manual(values = coef_pal, aesthetics = c("color", "fill"),
                      guide = "none") +
    scale_linewidth_manual(values = c(1.5, 0.5), guide = "none") +
    scale_y_continuous("Density", breaks = c(0, 2, 4)) +
    scale_x_continuous("Mean for among-taxa response", breaks = -1:1) +
    coord_cartesian(xlim = c(-1.3, 1.3), ylim = c(-0.6, 5))


coef_sd_p <- slope_sd_density_df |>
    ggplot(aes(value)) +
    geom_vline(xintercept = 0, color = "gray50") +
    geom_hline(yintercept = 0, color = "gray50") +
    geom_segment(data = slope_sd_ui_df, aes(x = x, y = y, xend = xend, yend = y,
                                            color = coef, linewidth = type)) +
    stat_density(aes(fill = coef, color = coef), bounds = c(0, Inf),
                 alpha = 0.5, linewidth = 0.5, position = "identity") +
    scale_fill_manual(values = coef_pal, aesthetics = c("color", "fill"),
                      guide = "none") +
    scale_linewidth_manual(values = c(1.5, 0.5), guide = "none") +
    scale_y_continuous("Density", breaks = c(0, 2, 4)) +
    scale_x_continuous("SD for among-taxa response") +
    coord_cartesian(xlim = c(0, 1.5), ylim = c(-0.6, 5))


coef_among_p <- (coef_mean_p | coef_sd_p) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag.position = c(0.06, 1))

# coef_among_p

# save_plot("coefs-mean-sd", coef_among_p, w = 5, h = 3)






# SD & Autoreg. plot ----
# =============================================================================*


autoreg_p <- tibble(taxon = factor(gsub("^taxon", "", model_fit$ar_names),
                                   levels = taxa_lvls, labels = taxa_labs),
                    iters = map(1:length(taxa_lvls),
                                \(i) rstan::extract(model_fit$stan, "phi")[[1]][,i])) |>
    mutate(med = map_dbl(iters, ~ median(.x)),
           lo = map_dbl(iters, ~ unname(quantile(.x, 0.16))),
           hi = map_dbl(iters, ~ unname(quantile(.x, 0.84))),
           lo2 = map_dbl(iters, ~ unname(quantile(.x, 0.025))),
           hi2 = map_dbl(iters, ~ unname(quantile(.x, 0.975)))) |>
    mutate(taxon = fct_reorder(taxon, desc(med)),
           taxon_int = as.integer(taxon)) |>
    (\(.dd) {
        .dd |>
            ggplot(aes(med, taxon_int)) +
            geom_vline(xintercept = 0, color = "gray50")+
            geom_violin(data = .dd |>
                            select(taxon_int, taxon, iters) |>
                            unnest(iters),
                        aes(x = iters, fill = taxon), bounds = c(0, Inf),
                        position = "identity", alpha = 0.25, color = NA) +
            geom_segment(aes(x = lo2, xend = hi2, yend = taxon_int, color = taxon),
                         linewidth = 0.5) +
            geom_linerange(aes(xmin = lo, xmax = hi, color = taxon),
                           linewidth = 1.5) +
            geom_point(aes(fill = taxon, shape = taxon), size = 3)+
            scale_y_continuous(breaks = 1:6, labels = levels(.dd$taxon)) +
            scale_x_continuous("Autoregressive parameter",
                               breaks = c(0, 0.3, 0.6)) +
            scale_color_manual(NULL, values = taxa_pal) +
            scale_fill_manual(NULL, values = taxa_pal) +
            scale_shape_manual(NULL, values = taxa_shapes) +
            coord_cartesian(xlim = c(-0.01, 0.7), ylim = c(0, 7), expand = FALSE) +
            theme(axis.text.x = element_text(size = 8,
                                             margin = margin(0,0,0,t=2)),
                  axis.title.x = element_text(size = 10, margin = margin(0,0,0,t=0)),
                  axis.title.y = element_blank(),
                  axis.text.y = element_text(size = 8,
                                             margin = margin(0,0,0,r=3)),
                  plot.margin = margin(t=12, r=0, b=0, l=0),
                  legend.position = "none")
    })()




int_error_sd_density_df <- extract_effect_info(model_fit, "error", "density")

int_error_sd_ui_df <- extract_effect_info(model_fit, "error", "ui") |>
    mutate(y = -0.2 - 0.2 * (as.integer(coef)-1))

int_error_p <- int_error_sd_density_df |>
    ggplot(aes(value)) +
    geom_vline(xintercept = 0, color = "gray50") +
    geom_hline(yintercept = 0, color = "gray50") +
    geom_segment(data = int_error_sd_ui_df,
                 aes(x = x, y = y, xend = xend, yend = y,
                     color = coef, linewidth = type)) +
    stat_density(aes(fill = coef, color = coef), bounds = c(0, Inf),
                 alpha = 0.5, linewidth = 0.5, position = "identity") +
    scale_fill_manual(values = error_pal, aesthetics = c("color", "fill"),
                      guide = "none") +
    geom_text(data = int_error_sd_density_df |> distinct(coef) |>
                  mutate(value = 0.04,
                         y = 7.2 - (0:(n()-1) * 0.5821429)),
              aes(y = y, label = paste(coef) |> str_remove_all("\\s+"),
                  color = coef), hjust = 0, vjust = 1,
              fontface = "bold", size = 10 / 2.8) +
    scale_linewidth_manual(values = c(1.5, 0.5), guide = "none") +
    scale_y_continuous("Density", breaks = c(0, 3, 6)) +
    scale_x_continuous("Standard deviation") +
    coord_cartesian(xlim = c(-0.03, 1.01), ylim = c(-1, 7.55), expand = FALSE)




autoreg_int_error_p <- autoreg_p + int_error_p +
    plot_layout(nrow = 1, widths = c(0.8, 1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag.position = c(0.06, 1))

# autoreg_int_error_p

# save_plot("autoreg-int-error", autoreg_int_error_p, w = 6, h = 3)





# =============================================================================*
# Effects of 10-fold midge increase ----
# =============================================================================*

#'
#' Effect sizes below are computed draw by draw, then summarized by the
#' median and 95% interval, and all are written to `tables/effect-sizes.csv`
#' at the end of this file. They interpret coefficients as in a
#' `change = FALSE` model; see `review/ISSUES.md` (S1) before reporting them.
#'
summ_draws <- function(x) {
    tibble(median = median(x), lo95 = unname(quantile(x, 0.025)),
           hi95 = unname(quantile(x, 0.975)))
}

# Multiplicative effect of a 10-fold increase in midges:
midge_effects <- re_draws |>
    filter(coef == "midges") |>
    mutate(taxon = factor(paste(taxon), levels = taxa_lvls,
                          labels = tolower(taxa_labs)),
           summ = map(iters, \(b) summ_draws(10^(b / midges_sd)))) |>
    select(taxon, summ) |>
    unnest(summ) |>
    mutate(effect = "midges_10x_multiplier", .before = 1)

midge_effects |> mutate(across(where(is.numeric), \(x) num(x, digits = 3)))


# =============================================================================*
# Percent change through time ----
# =============================================================================*

#'
#' ~~~~ Over the entire time series ~~~~
#'
#' LaTeX code showing math for relative change through time.
#' Below, T is time, T hat is transformed time (used in model fitting),
#' sigma_T is the standard deviation of time,
#' y_t is counts at time t, beta_0 is intercept, and
#' beta_1 is coefficient for time.
#'
#' ```latex
#' \begin{align}
#' \textrm{Let } \hat{T} &=: \frac{T - \min(T)}{\sigma_T} \\
#' \log(y) &= \beta_0 + \beta_1 \, \hat{T} \\
#' y &= \textrm{e}^{\beta_0 + \beta_1 \, \hat{T}} \\
#' \end{align}
#'
#' At initial time, $\hat{T} = 0$:
#' \begin{align}
#' y_0 &= \textrm{e}^{\beta_0} \\
#' \end{align}
#'
#' At last time, $m$:
#' \begin{align}
#' y_m &= \textrm{e}^{\beta_0 + \beta_1 \, \hat{T}_m} \\
#' \end{align}
#'
#' Relative change between these times:
#' \begin{align}
#' \frac{y_m - y_0}{y_0} &= \frac{\textrm{e}^{\beta_0 + \beta_1 \, \hat{T}_m} - \textrm{e}^{\beta_0}}{
#'     \textrm{e}^{\beta_0}}\\
#'     &= \textrm{e}^{\beta_1 \, \hat{T}_m} - 1
#' \end{align}
#' ```
#'

# Max transformed time (`\hat{T}_m` above)
max_time_z <- read_rds(data_rds) |>
    group_by(trans, distance, taxon) |>
    filter(time_z == max(time_z)) |>
    ungroup() |>
    getElement("time_z") |>
    unique()

stopifnot(length(max_time_z) == 1L)

time_total_effects <- re_draws |>
    filter(coef == "time") |>
    mutate(taxon = factor(paste(taxon), levels = taxa_lvls,
                          labels = tolower(taxa_labs)),
           summ = map(iters, \(b) summ_draws(100 * (exp(b * max_time_z) - 1)))) |>
    select(taxon, summ) |>
    unnest(summ) |>
    mutate(effect = "time_total_pct_change", .before = 1)

time_total_effects |> mutate(across(where(is.numeric), \(x) num(x, digits = 3)))




#'
#' ~~~~ Over one year ~~~~
#'
#' LaTeX code showing same as above but for just one year.
#' All parameters are the same except that T tilde is partially transformed
#' time, where the minimum is subtracted but the standard deviation is not
#' included.
#'
#' ```latex
#' \begin{align}
#' \textrm{Let } \tilde{T} &=: T - \min(T) \\
#' \log(y) &= \beta_0 + \beta_1 \, \tilde{T} / \sigma_T \\
#' y &= \textrm{e}^{\beta_0 + \beta_1 \, \tilde{T} / \sigma_T} \\
#' \end{align}
#'
#' At initial time, $\tilde{T} = 0$:
#' \begin{align}
#' y_0 &= \textrm{e}^{\beta_0} \\
#' \end{align}
#'
#' At the next time point, $\tilde{T} = 1$:
#' \begin{align}
#' y_1 &= \textrm{e}^{\beta_0 + \beta_1 / \sigma_T} \\
#' \end{align}
#'
#' Relative change between these times:
#' \begin{align}
#' \frac{y_1 - y_0}{y_0} &= \frac{\textrm{e}^{\beta_0 + \beta_1  / \sigma_T} - \textrm{e}^{\beta_0}}{
#'     \textrm{e}^{\beta_0}}\\
#'     &= \textrm{e}^{\beta_1 / \sigma_T} - 1
#' \end{align}
#' ```
#'


time_sd <- with(read_rds(data_rds), sd(time))


time_year_effects <- re_draws |>
    filter(coef == "time") |>
    mutate(taxon = factor(paste(taxon), levels = taxa_lvls,
                          labels = tolower(taxa_labs)),
           summ = map(iters, \(b) summ_draws(100 * (exp(b / time_sd) - 1)))) |>
    select(taxon, summ) |>
    unnest(summ) |>
    mutate(effect = "time_one_year_pct_change", .before = 1)

time_year_effects |> mutate(across(where(is.numeric), \(x) num(x, digits = 3)))




# =============================================================================*
# Write effect sizes ----
# =============================================================================*

if (!dir.exists("tables")) dir.create("tables")
bind_rows(midge_effects, time_total_effects, time_year_effects) |>
    write_csv("tables/effect-sizes.csv")
