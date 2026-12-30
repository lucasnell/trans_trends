
suppressPackageStartupMessages({
    library(pillar) # num() for setting sig figs in tibble printing
    library(rlang) # load before tidyverse to prevent masking some purrr functions
    library(TransTrendsPkg)
    library(tidyverse)
    library(patchwork)
    library(viridisLite)
    library(RColorBrewer)
})


# set ggplot2 theme
theme_set(theme_bw() %+replace%
              theme(panel.grid = element_blank(),
                    strip.background = element_blank(),
                    legend.margin = margin(0, 0, 0, 0),
                    legend.text = element_text(size = 10),
                    legend.title = element_text(size = 12),
                    legend.background = element_blank(),
                    axis.text = element_text(size = 8, color = "black"),
                    axis.title.y = element_text(size = 10, angle = 90,
                                                margin = margin(0,0,0,r=6)),
                    axis.title.x = element_text(size = 10,
                                                margin = margin(0,0,0,t=6)),
                    strip.text = element_text(size = 9),
                    strip.text.x = element_text(margin = margin(b = 2, t = 6),
                                                vjust = 0),
                    strip.text.y = element_text(margin = margin(0,0,0,10),
                                                angle = 270)))


# Set up parallel processing
options(mc.cores = max(1, parallel::detectCores()-2))

# for reporting more sigfigs in tibbles:
options(pillar.sigfig = 5)


# Standardize taxa order and pretty names for plotting:
taxa_map <- list(cara = "Ground beetles", stap = "Rove beetles",
                 opil = "Harvestmen", gnap = "Ground spiders",
                 sheet = "Sheet weavers", lyco = "Wolf spiders")
taxa_lvls <- names(taxa_map)
taxa_labs <- paste(taxa_map)


# Palette for coefficients:
coef_pal <- brewer.pal(4, "YlGnBu")[c(2,3,3,4)] |>
    set_names(c("time", "dist", "distance", "midges"))

# ... and for error types:
error_pal <- brewer.pal(4, "PiYG") |>
    set_names(c("Taxon × site", "Taxon × plot",
                "Process", "Observation"))

# Palette for taxa:
taxa_pal <- plasma(6, begin = 0.2, end = 0.9) |>
    rep(2) |>
    set_names(c(taxa_lvls, taxa_labs))
# Same but for shapes:
taxa_shapes <- rep(c(21, 22, 23), 2) |>
    rep(2) |>
    set_names(c(taxa_lvls, taxa_labs))

# Order levels of coefficient factor:
make_coef_fct <- function(.coef) {
    factor(paste(.coef),
           levels = c("time", "dist", "midges"))
}



# Names of RDS file created in `scripts/02-clean-data.R` that contains cleaned data:
data_rds <- "rds_files/data-fit.rds"

# Names of RDS file created in `scripts/analysis.R` that contains the model fit:
model_rds <- "rds_files/model-fit.rds"

# Save figure file into `./figures/` using cairo_pdf (that embeds fonts by default)
# Can save as PNG file in addition to or in lieu of a PDF
save_plot <- function(n, p, w, h, .pdf = TRUE, .png = FALSE,
                      pdf_args = list(), png_args = list()) {
    stopifnot(is.character(n) && length(n) == 1)
    stopifnot(is_ggplot(p) || is.function(p))
    stopifnot(is.numeric(w) && length(w) == 1)
    stopifnot(is.numeric(h) && length(h) == 1)
    stopifnot(is.logical(.pdf) && length(.pdf) == 1)
    stopifnot(is.logical(.png) && length(.png) == 1)
    stopifnot(inherits(pdf_args, "list"))
    stopifnot(inherits(png_args, "list"))
    old_warn <- getOption("warn")
    options(warn = -1)
    if (.pdf) {
        args <- list(filename = sprintf("figures/%s.pdf", n),
                     width = w, height = h, bg = NA)
        if (length(pdf_args) > 0) {
            stopifnot(!is.null(names(pdf_args)) && all(names(pdf_args) != ""))
            for (n in names(pdf_args)) args[[n]] <- pdf_args[[n]]
        }
        do.call(cairo_pdf, args)
        if (is.function(p)) {
            p()
        } else {
            plot(p)
        }
        tmp <- dev.off()
    }
    if (.png) {
        args <- list(filename = sprintf("figures/%s.png", n),
                     width = w, height = h, units = "in",
                     bg = NA, res = 300)
        if (length(png_args) > 0) {
            stopifnot(!is.null(names(png_args)) && all(names(png_args) != ""))
            for (n in names(png_args)) args[[n]] <- png_args[[n]]
        }
        do.call(png, args)
        if (is.function(p)) {
            p()
        } else {
            plot(p)
        }
        tmp <- dev.off()
    }
    options(warn = old_warn)
    invisible(NULL)
}




# Effect sizes for one taxon from posterior draws (see review/ISSUES.md, S1).
#   b_midges, b_time: draws of the taxon's midges_z and time_z coefficients
#   phi: draws of the taxon's autoregressive parameter
#   change: the `change` argument used in `armm()`
#   midges_sd, time_sd: SDs used to standardize log midges and time
#   time_z_seq: standardized time for each year, first to last
#
# With change = FALSE, mu[t] - x[t] beta is an AR(1) process, so a
# coefficient is the effect on mean log catch rate.
# With change = TRUE, mu[t] = x[t] beta + phi mu[t-1] + error, so:
#   - a predictor change lasting one year shifts mu by beta that year
#     ("pulse"), then by beta phi^k k years later;
#   - a sustained change shifts the long-run mean by beta / (1 - phi);
#   - a linear trend in time raises mu by beta_time / (sd_T (1 - phi)) per
#     year in the long run. If the trend started in the first year (time
#     held at its first-year value before then), the expected change from
#     the first year to year t is beta_time * g[t], with g[1] = 0 and
#     g[t] = time_z[t] + phi g[t-1].
# Returns a tibble with one row per effect and the draws in list column
# `draws`; `null` is the no-effect value.
effect_size_draws <- function(b_midges, b_time, phi, change, midges_sd,
                              time_sd, time_z_seq) {
    stopifnot(time_z_seq[1] == 0)
    n_t <- length(time_z_seq)
    pct <- \(x) 100 * (exp(x) - 1)
    if (!change) {
        return(tibble(
            effect = c("midges_10x_multiplier", "time_one_year_pct_change",
                       "time_total_pct_change"),
            null = c(1, 0, 0),
            draws = list(10^(b_midges / midges_sd), pct(b_time / time_sd),
                         pct(b_time * time_z_seq[n_t]))))
    }
    g <- matrix(0, length(phi), n_t)
    for (t in 2:n_t) g[, t] <- time_z_seq[t] + phi * g[, t - 1]
    tibble(
        effect = c("midges_10x_multiplier_pulse",
                   "midges_10x_multiplier_sustained",
                   "time_one_year_pct_change_longrun",
                   "time_total_pct_change_longrun",
                   "time_total_pct_change_trend_from_start"),
        null = c(1, 1, 0, 0, 0),
        draws = list(10^(b_midges / midges_sd),
                     10^(b_midges / (midges_sd * (1 - phi))),
                     pct(b_time / (time_sd * (1 - phi))),
                     pct(b_time * time_z_seq[n_t] / (1 - phi)),
                     pct(b_time * g[, n_t])))
}

# Median, 95% interval, and posterior probability that the effect exceeds
# its no-effect value:
summ_effect_draws <- function(x, null) {
    tibble(median = median(x), lo95 = unname(quantile(x, 0.025)),
           hi95 = unname(quantile(x, 0.975)), p_above_null = mean(x > null))
}
