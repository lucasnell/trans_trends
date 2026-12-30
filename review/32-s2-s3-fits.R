# Fits the model variants in `fit_specs` (review/32-ext-helpers.R) to the
# corrected data, for review issues S1-S3. Run from project root, one variant
# per process:
#   Rscript review/32-s2-s3-fits.R <id> > review/logs/32-fit-<id>.log 2>&1
# With no argument it checks that ext_stan_data() reproduces the Stan data
# armm() built for the old fit, then compiles the prototype model:
#   Rscript review/32-s2-s3-fits.R > review/32-s2-s3-fits-output.txt 2>&1
# Fits are saved to rds_files/review/fit-<id>.rds (untracked).

source("review/32-ext-helpers.R")
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
    cat("== Stan data from ext_stan_data() vs. the old fit's armm() data ==\n")
    old_d <- read_rds(file.path(ext_dir, "data-fit-old.rds"))
    old_m <- read_rds(file.path(ext_dir, "model-fit-old.rds"))
    sd_old <- ext_stan_data(old_d, change = TRUE)
    common <- names(old_m$stan_data)
    cat("Fields compared:", paste(common, collapse = ", "), "\n")
    # The old fit (package 1.0.5) called the offset `offset`; 1.0.6 uses `y_offset`:
    new_name <- \(n) if (n == "offset") "y_offset" else n
    same <- vapply(common, \(n) isTRUE(all.equal(unname(sd_old[[new_name(n)]]),
                                                 unname(old_m$stan_data[[n]]),
                                                 check.attributes = FALSE)),
                   logical(1))
    print(same)
    stopifnot(all(same))
    rm(old_m); invisible(gc())

    cat("\n== New data (current data/myv_arth.csv) ==\n")
    d <- new_fit_data()
    cat("Rows:", nrow(d), " series:", nrow(distinct(d, taxon, trans, distance)),
        " years:", paste(range(d$year), collapse = "-"), "\n")
    cat("Rows per series:", paste(unique(count(d, taxon, trans, distance)$n),
                                  collapse = ", "), "\n")
    cat("Taxon x year levels:", nlevels(interaction(d$taxon, d$year)), "\n")
    invisible(ext_model())
    cat("Prototype Stan model compiled.\n")
    quit(save = "no")
}

id <- args[1]
spec <- filter(fit_specs, id == !!id)
stopifnot(nrow(spec) == 1)
d <- fit_data(spec$data)
t0 <- Sys.time()

if (id == "A_pkg") {
    fit <- armm(formula = fit_formula, time_form = fit_time_form,
                ar_form = fit_ar_form, obs_error = TRUE,
                distr = "lnorm_poisson", data = d, x_scale = FALSE,
                y_scale = NULL, hmc = TRUE, change = TRUE,
                rstan_control = list(iter = fit_iter, chains = fit_chains,
                                     cores = fit_chains, seed = fit_seed,
                                     control = fit_control))
    out <- list(id = id, spec = spec, stan = fit$stan, armm = fit,
                stan_data = fit$stan_data,
                names_info = fit[c("ar_names", "rnd_names", "rnd_lvl_names")])
} else {
    yr <- switch(spec$yr, none = NULL,
                 taxon_year = interaction(d$taxon, d$year, drop = TRUE))
    sdat <- ext_stan_data(d, change = spec$change, init_stat = spec$init_stat,
                          yr = yr, yr_proc = spec$yr_proc, sb1_hn = spec$sb1_hn)
    mod <- ext_model()
    fit <- rstan::sampling(mod, data = sdat,
                           iter = if (spec$long) long_iter else fit_iter,
                           chains = fit_chains, cores = fit_chains,
                           seed = fit_seed,
                           control = if (spec$long) long_control else fit_control)
    out <- list(id = id, spec = spec, stan = fit, stan_data = sdat,
                names_info = attr(sdat, "names_info"))
}

out$time_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
write_rds(out, fit_rds(id))
cat("Fit", id, "done in", round(out$time_min, 1), "min\n")
