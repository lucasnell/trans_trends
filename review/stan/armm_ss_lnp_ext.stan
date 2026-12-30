// Prototype extension of TransTrendsPkg 1.0.6 `armm_ss_lnp.stan` for review
// issues S2 and S3 (review/ISSUES.md). Not part of the package.
//
// Changes from the package model:
//   1. `init_stat = 1` draws the first year of each series from the AR(1)
//      process's long-run (stationary) distribution, holding predictors at
//      their first-year values (S2). `init_stat = 0` reproduces the package:
//      first-year mean x[1] . beta, no process error.
//   2. An optional shared random effect (`n_yr` levels, e.g. taxon x year)
//      that varies within time series (S3). `yr_proc = 1` adds it to the
//      process innovation (it carries over to later years through phi);
//      `yr_proc = 0` adds it to the observation mean (it does not carry over).
//   3. Process deviates `ze` have one element per observation (the first-year
//      element is unused when `init_stat = 0`). No generated quantities.
//   4. `init_stat = 2` (free start) gives each series' first-year latent
//      state its own prior, not tied to the predictors:
//      ly_pred[first] ~ normal(m_init[taxon], sig_init), with
//      m_init ~ normal(0, 5) and sig_init ~ gamma(1.5, 3). Not combined with
//      a shared effect in the process.
//   6. `init_stat = 3` and `4` (stationary-style start without first-year
//      predictors, for models with lagged predictors): the first-year mean is
//      x1[ts] . beta / (1 - phi) (change = TRUE) or x1[ts] . beta
//      (change = FALSE), where x1 is a predictor row supplied as data (e.g.
//      the series' mean midges, time at its first value). SD is
//      sig_proc / sqrt(1 - phi^2) for 3, a free sig_init for 4.
//   5. `sb1_hn = 1` puts a half-normal(0, 1) prior on sig_beta[1] (the
//      among-taxa intercept SD in this paper's formula) instead of
//      gamma(1.5, 3).
data {
    int n_obs;
    int n_ts;
    array[n_ts] int obs_per;
    int n_coef;
    array[n_coef] int g_per_ff;
    array[sum(g_per_ff)] int lev_per_g;
    array[n_ts, sum(g_per_ff)] int b_groups;
    array[n_ts] int p_groups;
    int<lower=0, upper=1> change;
    array[n_obs] int y;
    array[n_obs, n_coef] real x;
    array[n_obs] real<lower=0> time;
    real<lower=0> p_bound;               // unused (as in the package)
    vector[n_obs] y_offset;
    // new:
    int<lower=0, upper=4> init_stat;
    array[n_ts, n_coef] real x1;         // used when init_stat >= 3
    int<lower=0> n_yr;
    array[n_obs] int<lower=0> yr_idx;    // 1..n_yr, or 0 when n_yr == 0
    int<lower=0, upper=1> yr_proc;
    int<lower=0, upper=1> sb1_hn;
}
transformed data {
    int use_yr = n_yr > 0;
    int yr_in_proc = use_yr && yr_proc == 1;
    int yr_in_obs = use_yr && yr_proc == 0;
    if (init_stat >= 2 && yr_in_proc) reject("init_stat >= 2 not set up with yr_proc = 1");
}
parameters {
    array[n_coef] real alpha;
    array[sum(lev_per_g)] real z;
    array[max(p_groups)] real<lower=0, upper=1> phi;
    array[sum(g_per_ff)] real<lower=0> sig_beta;
    array[n_obs] real ze;
    array[(init_stat == 1 && yr_in_proc) ? n_ts : 0] real ze0;
    vector[n_yr] z_yr;
    array[use_yr] real<lower=0> sig_yr;
    array[init_stat == 2 ? max(p_groups) : 0] real m_init;
    array[(init_stat == 2 || init_stat == 4) ? 1 : 0] real<lower=0> sig_init;
    real<lower=0> sig_proc;
    real<lower=0> sig_obs;
    array[n_obs] real<lower=0> y_pred;
}
transformed parameters {
    array[n_ts, n_coef] real beta;
    vector[n_obs] ly_pred;
    vector[n_obs] yr_eff = rep_vector(0, n_obs);
    if (use_yr) {
        for (i in 1:n_obs) yr_eff[i] = sig_yr[1] * z_yr[yr_idx[i]];
    }
    {
        int xy_pos = 1;
        for (ts in 1:n_ts) {
            int beta_pos = 1;
            real ph = phi[p_groups[ts]];
            for (c in 1:n_coef) {
                if (g_per_ff[c] == 0) {
                    beta[ts, c] = alpha[c];
                } else {
                    array[g_per_ff[c]] real sigs;
                    array[g_per_ff[c]] real zs;
                    for (i in beta_pos:(beta_pos + g_per_ff[c] - 1)) {
                        sigs[i - beta_pos + 1] = sig_beta[i];
                        zs[i - beta_pos + 1] = z[b_groups[ts, i]];
                    }
                    beta[ts, c] = alpha[c] + dot_product(sigs, zs);
                    beta_pos += g_per_ff[c];
                }
            }
            // first year:
            {
                real xb1 = dot_product(beta[ts, ], x[xy_pos, ]);
                if (init_stat >= 3) {
                    real xbm = dot_product(beta[ts, ], x1[ts, ]);
                    real m1 = (change == 1) ? xbm / (1 - ph) : xbm;
                    real s1 = (init_stat == 3) ? sig_proc / sqrt(1 - square(ph)) : sig_init[1];
                    ly_pred[xy_pos] = m1 + s1 * ze[xy_pos];
                } else if (init_stat == 2) {
                    ly_pred[xy_pos] = m_init[p_groups[ts]] + sig_init[1] * ze[xy_pos];
                } else if (init_stat == 0) {
                    ly_pred[xy_pos] = xb1;
                    if (yr_in_proc) ly_pred[xy_pos] += yr_eff[xy_pos];
                } else {
                    real m1 = (change == 1) ? xb1 / (1 - ph) : xb1;
                    if (yr_in_proc) {
                        // past deviation (stationary, total innovation SD) +
                        // this year's innovation (own + shared):
                        real s_tot = sqrt(square(sig_proc) + square(sig_yr[1]));
                        ly_pred[xy_pos] = m1 +
                            ph * s_tot / sqrt(1 - square(ph)) * ze0[ts] +
                            sig_proc * ze[xy_pos] + yr_eff[xy_pos];
                    } else {
                        ly_pred[xy_pos] = m1 +
                            sig_proc / sqrt(1 - square(ph)) * ze[xy_pos];
                    }
                }
            }
            // later years:
            for (t in (xy_pos + 1):(xy_pos + obs_per[ts] - 1)) {
                real innov = sig_proc * ze[t];
                real phd = ph^(time[t] - time[t-1]);
                if (yr_in_proc) innov += yr_eff[t];
                if (change == 1) {
                    ly_pred[t] = dot_product(beta[ts, ], x[t, ]) +
                        phd * ly_pred[t-1] + innov;
                } else {
                    ly_pred[t] = dot_product(beta[ts, ], x[t, ]) +
                        phd * (ly_pred[t-1] - dot_product(beta[ts, ], x[t-1, ])) +
                        innov;
                }
            }
            xy_pos += obs_per[ts];
        }
    }
}
model {
    alpha ~ normal(0, 5);
    z ~ normal(0, 1);
    if (sb1_hn == 1) {
        sig_beta[1] ~ normal(0, 1);
        sig_beta[2:] ~ gamma(1.5, 3);
    } else {
        sig_beta ~ gamma(1.5, 3);
    }
    m_init ~ normal(0, 5);
    sig_init ~ gamma(1.5, 3);
    phi ~ beta(2, 2);
    ze ~ normal(0, 1);
    ze0 ~ normal(0, 1);
    z_yr ~ normal(0, 1);
    sig_yr ~ gamma(1.5, 3);
    sig_obs ~ gamma(1.5, 3);
    sig_proc ~ gamma(1.5, 3);
    if (yr_in_obs) {
        y_pred ~ lognormal(ly_pred + y_offset + yr_eff, sig_obs);
    } else {
        y_pred ~ lognormal(ly_pred + y_offset, sig_obs);
    }
    y ~ poisson(y_pred);
}
