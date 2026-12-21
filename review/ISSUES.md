# Code and statistical review: issues

Review of `scripts/` and of the package `trans_trends_pkg` (Stan model and
`armm()`). Data issues (E1–E9) are fixed in `00-clean-data-round1.R` and
`data/myv_arth.csv` is regenerated, but `rds_files/data-fit.rds` and
`rds_files/model-fit.rds` predate those fixes, so every model result below
(S1–S6) comes from the old data until the refit.

Every number below comes from a script in this folder, run from the project
root. Each script's output is saved next to it:

| Script | Output | Covers |
|---|---|---|
| `01-check-data.R` | `01-check-data-output.txt` | E1–E3, S4 (window by year) |
| `02-check-corrected-cleaning.R` | `02-check-corrected-cleaning-output.txt` | E2–E4, S4 (sensitivity) |
| `03-check-model.R` | `03-check-model-output.txt` | Sampler health, S1, S2, S5, S6 |
| `04-check-year-shocks.R` | `04-check-year-shocks-output.txt` | S3 |
| `05-overlap-checks.R` | `05-overlap-checks-output.txt` | E2 status, E5, replacement overlap checks |
| `06-overlaps-2012.R` | `06-overlaps-2012-output.txt` | E4 overlap groups and their counts |
| `07-e5-infall-duplicates.R` | `07-e5-infall-duplicates-output.txt` | E5 duplicate rows, curation notes, missing 2012 samples |
| `08-e4-sum-check.R` | `08-e4-sum-check-output.txt` | E4: is any sample a sum or average of others |
| `09-test-overlap-checks.R` | `09-test-overlap-checks-output.txt` | Tests of the new checks in `00-clean-data-round1.R` |
| `10-date-overlaps-all.R` | `10-date-overlaps-all-output.txt` | E6, E7: overlapping date ranges, all years, both trap types |
| `11-check-e6-fix.R` | `11-check-e6-fix-output.txt` | E6: verifies the btl 5 m 2013 row removal |
| `12-e5-assign-pairs.R` | `12-e5-assign-pairs-output.txt` | E5 pairs 1–2: assignment from other distances, calibration, sensitivity |
| `13-e5-random-forest.R` | `13-e5-random-forest-output.txt` | E5 pairs 1–2: random-forest assignment and calibration |
| `14-e5-method-comparison.R` | `14-e5-method-comparison-output.txt` | E5 pairs 1–2: random forest vs. quantile forest vs. GAM on 20,000 test pairs |
| `15-e5-drop-cost.R` | `15-e5-drop-cost-output.txt` | E5: cost of dropping both rows of pairs 1–2 |
| `16-e5-method-comparison-2.R` | `16-e5-method-comparison-2-output.txt` | E5 pairs 1–2: variance-modelling GAM, joint scoring, stacked classifier |
| `17-check-e3-fix.R` | `17-check-e3-fix-output.txt` | E3: checks the NA-sample filters in `00-clean-data-round1.R` |
| `18-check-e5-fix.R` | `18-check-e5-fix-output.txt` | E5: checks the pair 1–2 reassignment in `00-clean-data-round1.R` |
| `19-check-e7-fix.R` | `19-check-e7-fix-output.txt` | E7: checks the Kálfaströnd set-date corrections; remaining overlaps |
| `20-e4-infall-dates.R` | `20-e4-infall-dates-output.txt` | E4: pitfall versus infall service dates (all years and 2012) |
| `21-check-e4-july-fix.R` | `21-check-e4-july-fix-output.txt` | E4 date corrections, 07/03 split, and E5 hag 5 m merge; remaining 2012 overlaps and trap-days |
| `22-date-agreement-corrected.R` | `22-date-agreement-corrected-output.txt` | E4: pitfall versus infall service-date agreement after all corrections |
| `23-compare-myv-arth.R` | `23-compare-myv-arth-output.txt` | Regenerated `myv_arth.csv` versus the previous version |
| `23-compare-myv-arth.R` | `23-compare-myv-arth-output-2.txt` | Second run: `myv_arth.csv` after the collaborator-based E4 and E5 fixes versus commit `af5baac` |
| `23-compare-myv-arth.R` | `23-compare-myv-arth-output-3.txt` | Third run: after splitting the 2012 07/03 pitfall counts, versus commit `70fda39` |
| `23-compare-myv-arth.R` | `23-compare-myv-arth-output-4.txt` | Fourth run: after the E8 fix, versus commit `7be82ed` |
| `24-jamie-2012-files.R` | `24-jamie-2012-files-output.txt` | E4, E5: our 2012 rows versus the collaborator's 2012 entry files (`data/raw/curated-2012/`) |
| `25-midge-2014-gap.R` | `25-midge-2014-gap-output.txt` | S4: 2014 samples without midge counts; effect of the same gap in other years |
| `26-compare-window-traps.R` | `26-compare-window-traps-output.txt` (not tracked) | S4: our midge rates versus the window-trap series; needs `data/external/` file from figshare |
| `27-data-flags.R` | `27-data-flags-output.txt` | E8 and remaining data flags: comments, compromised samples, missing counts, sampling effort |
| `28-pitfall-comment-alignment.R` | `28-pitfall-comment-alignment-output.txt` | E9: comment alignment between the two pitfall files |
| `29-check-package-p1-p3.R`, `29b-old-version-reference.R` | `29-check-package-p1-p3-output.txt` | P1–P3: checks of TransTrendsPkg 1.0.6 against 1.0.5 |
| `30-check-m1-m2.R` | `30-check-m1-m2-output.txt` | M1, M2: `time` construction and the effect-size table |
| `31-collab-response-checks.R` | `31-collab-response-checks-output.txt` (not tracked) | Collaborator answers: 2008 subsampling, 2014 midges versus site-matched window traps; reads his files from Box, which aren't in the repo |

Status key: **Open**, **Resolved**, **Partly resolved**, **Won't fix**.
Open items come first: statistical issues, then questions for collaborators.

## Open: statistical issues

### S1. `05` reads coefficients as `change = FALSE` effects, but the model uses `change = TRUE` — Open

With `change = TRUE`, the Stan model is

1. μ₁ = x₁ · β (first year of each series)
2. μₜ = xₜ · β + φ μₜ₋₁ + σ_proc εₜ (later years)

Here μ is the latent log catch rate, x the predictors, β the coefficients, φ
the taxon's autoregressive parameter, σ_proc the process-error standard
deviation, and ε a standard-normal deviate. A sustained one-unit change in a
predictor shifts the long-run level of μ by β / (1 − φ), not β. The
derivation commented in `05` (log y = β₀ + β₁ T̂) describes the
`change = FALSE` model.

Posterior medians (03):

| Taxon | φ | `05` total % change | Long-run total % change | `05` 10× midges | Long-run 10× midges |
|---|---|---|---|---|---|
| Ground beetles | 0.35 | 58.5 | 103.5 | 1.071 | 1.111 |
| Rove beetles | 0.35 | 27.7 | 46.0 | 1.044 | 1.069 |
| Harvestmen | 0.39 | −12.4 | −19.5 | 1.058 | 1.096 |
| Ground spiders | 0.04 | −23.3 | −24.2 | 1.590 | 1.625 |
| Sheet weavers | 0.16 | −58.9 | −65.9 | 0.850 | 0.821 |
| Wolf spiders | 0.48 | −74.2 | −92.7 | 0.985 | 0.972 |

For midges, both values are legitimate but answer different questions: β is
the effect of a one-year pulse in midges, and β / (1 − φ) is the effect of a
sustained change. The paper needs to state which one it reports. For a trend,
the long-run value is the relevant one. The one-year percent changes in `05`
have the same issue.

### S2. The first year of each series is inconsistent with the model's dynamics — Open

The first year is set to μ₁ = x₁ · β, with no autoregressive term and no
process error (`armm_ss_lnp.stan` lines 60 and 68). Under `change = TRUE` the
series then drifts toward x · β / (1 − φ), so a series with no trend still
changes over its first few years by about x · β · φ / (1 − φ) log units.

Running the model's own recursion with zero trend, taxon-level intercepts,
and midges and distance at their means gives first-to-last-year changes of
(03):

| Taxon | Change from start-up drift alone, median [95%] |
|---|---|
| Ground beetles | −62.9% [−81.7, −35.0] |
| Rove beetles | −61.1% [−79.3, −37.0] |
| Harvestmen | −46.6% [−69.1, −23.8] |
| Ground spiders | −8.9% [−25.7, −1.4] |
| Sheet weavers | −4.5% [−20.5, 2.0] |
| Wolf spiders | −10.9% [−42.6, 25.5] |

Plot and site intercepts change these magnitudes, so they show the size and
direction of the problem, not the bias in the fitted time coefficients.
Because time is 0 in the first year, the start-up drift competes with the
time trend; the large observation error (σ_obs ≈ 0.84) absorbs part of the
mismatch.

**Fix:** start each series from its long-run distribution (mean
x₁ · β / (1 − φ), standard deviation σ_proc / √(1 − φ²)), or refit with
`change = FALSE`. Only a refit shows how much the trends move. With
`change = FALSE` the first-year mean is correct, but its variance should
still be the long-run variance.

### S3. No shared year-level variation, so time and midge intervals are probably too narrow — Open

Process errors are independent across the 96 time series (taxon × site ×
distance), so the 16 plots of a taxon are treated as independent within each
year. The residuals show they are not (04):

| Residual | R² of year × taxon | Expected if independent | p |
|---|---|---|---|
| Process-error deviates (posterior means) | 0.224 | 0.062 | 5 × 10⁻²⁵ |
| Observation residuals (log scale) | 0.262 | 0.062 | 2 × 10⁻³⁶ |

Averaged over 16 plots, taxon-by-year residuals reach ±1 log unit (for
example, wolf spiders +1.02 in 2013 and −0.93 in 2017).

58% of the variance in `midges_z` is among years (04). So the midge and time
effects rest mostly on 12 years, not 192 plot-years, and their intervals are
probably too narrow.

`armm()` cannot currently fit a taxon × year random intercept: `get_ts_info()`
requires every random-effect grouping to be constant within a time series.
Adding one means changing the Stan code.

### S4. The within-season sampling window changed over the years — Open

Median end of pitfall sampling ranges from day-of-year 204 (2009) to 230
(2017). The correlation between end day-of-year and year is 0.65; for start
day-of-year it is −0.01 (01). Dividing by sampling days (or using
`offset(log(season_days))`) assumes catch per day is constant across the
season.

Rough sensitivity check: least-squares slope of log catch rate on year within
plots, using all samples versus only samples set on or after day-of-year 160
and collected on or before day 205. The restricted set keeps 179 of 192
plot-years. Standard errors ignore autocorrelation; this is not the paper's
model. (02)

| Taxon | Slope, all samples | Slope, common window |
|---|---|---|
| Ground beetles | 0.018 | −0.002 |
| Rove beetles | −0.010 | 0.002 |
| Harvestmen | −0.043 | −0.016 |
| Ground spiders | −0.033 | −0.036 |
| Sheet weavers | −0.080 | −0.046 |
| Wolf spiders | −0.178 | −0.182 |

Options: restrict to a common window, or model individual samples with
day-of-year as a covariate.

**2014 midges (missing mid-season samples).** In 2014, all 15 analysed plots
lack midge counts for 06/08–06/22, and 12 also lack them for 06/22–07/05. The
traps were out (the rows have dates) but the samples have no counts. Since
E3, these samples are dropped from both midges and days, so the 2014 midge
rate comes from late May–early June and July only (25).

- Size of the possible bias: in other years, dropping samples whose midpoint
  falls in the same window changes a plot-year's midge rate by a factor with
  median 1.13 (middle half 0.82–1.36). It is usually above 1 because
  mid-June rates are often below the season average, but in 2015 and 2018 the
  window held most of the season's midges (year medians 0.04 and 0.69) (25).
- Check against the window-trap series (Einarsson et al. 2026, *Aquatic
  Ecology* 60:58; data from https://doi.org/10.6084/m9.figshare.30471884,
  kept untracked in `data/external/`). Across 2008–2019, log small midges per
  day at our plots correlates 0.72–0.74 with log *Tanytarsus gracilentus*
  window-trap counts, and log large midges per day 0.34–0.70 with
  *Chironomus islandicus*. 2014 is the largest window-trap year and our
  highest small-midge rate. Predicted from the window traps using the other
  years, our 2014 rate is 0.70–0.73 times the prediction, well inside the
  other years' scatter (residual SD about 0.95 log units) (26). So 2014 is
  not grossly off, but this check can't detect a 20–40% bias.
- Status: waiting on collaborators (why the 2014 mid-June samples have no
  counts, and whether emergence was low then) before choosing a fix or
  running a sensitivity check.

### S5. Effect sizes are reported as posterior medians without intervals — Partly resolved

`05` prints medians only. The 95% intervals for total percent change (03)
include zero for rove beetles [−17.6, 92.5], harvestmen [−43.6, 27.1], and
ground spiders [−52.8, 24.6]. The posterior probability of a positive time
effect is 0.87 (rove beetles), 0.25 (harvestmen), and 0.14 (ground spiders).
These shouldn't be presented as findings without their intervals. Sheet
weavers and wolf spiders (probability 0 of a positive time effect) and ground
beetles (0.985) are the clear trends. For the midge effect, the probability
of a positive coefficient is 1.00 for ground spiders, 0.075 for sheet
weavers, and 0.44–0.73 for the other four taxa.

- **Partly addressed:** `05-model-summaries.R` now writes medians with 95%
  intervals to `tables/effect-sizes.csv` (M2). The paper still needs to report
  the intervals.

### S6. Priors drive some among-taxa parameters — Open

Contraction (1 − posterior variance / prior variance; 1 means the data
determine the value, 0 means the prior does) (03):

| Parameter | Contraction |
|---|---|
| Among-taxa SD of intercepts | 0.585 |
| Among-plot SD of intercepts | 0.978 |
| Among-site SD of intercepts | 0.945 |
| Among-taxa SD of midge slopes | 0.935 |
| Among-taxa SD of time slopes | 0.916 |
| Among-taxa SD of distance slopes | 0.806 |
| φ (six taxa) | 0.763–0.981 |
| σ_proc, σ_obs | 0.916, 0.985 |

The `Gamma(1.5, 3)` prior (mean 0.5) shapes the among-taxa intercept SD. With
only six taxa, the among-taxa SDs in the `coefs-mean-sd` figure should come
with a prior-sensitivity check.

## Open: questions for collaborators

Answers received 2026/12/21 (31). Four of five are settled; the 2014 midge
gap stays open under S4.

1. **2014 mid-June infall samples (open).** He expects per-day rates to
   overestimate, not underestimate, because the remaining samples catch the
   emergence peaks. His window-trap comparison used the uncorrected
   `myv_arth.csv` (before E3, which raised 2014 midge rates). With the
   corrected data, the evidence leans the other way, weakly: against the
   published window-trap series our 2014 rate is 0.70–0.73 times the
   prediction (26); against the window traps at our own sites (Haganes,
   Kálfaströnd, Vindbelgur) it is 1.07 log units below each site's usual
   ratio, but site-years scatter with SD 1.76 (31). In 2014, 90–98% of the
   window traps' *Tanytarsus* were caught early in the season (the highest
   share of 2008–2019 at Vindbelgur; 2011, a near-zero year, is higher at the
   other two), and 2014 was the largest year in the published series, so the missing
   mid-June weeks probably held part of a large early emergence. Next step: a
   sensitivity analysis at the refit (S4).
2. **2008 infall subsampling (resolved, no change).** The curator's comment
   is on all 210 rows of 2008 in `infalls-08-17.csv` (lines 2–211). 62 of
   them have non-integer counts, often in the thousands (e.g. 10,592.3),
   which only arise from scaling a subsample up, so the counts are already
   whole-sample estimates, as he suspected (31).
3. **2012 pitfall subsampling (resolved, no change).** Pitfalls were never
   subsampled for abundance; early crews sometimes split one sample among
   several people, so the counts are whole samples.
4. **Pitfall effort in 2008, 2010, and 2011 (resolved, no change).** Those
   years predate the LTREB and were run by another group; the few samples
   per plot reflect how they sampled, not missing data. The shorter seasons
   are part of S4.
5. **Damaged traps with counts (decided: keep all).** He recommends keeping
   all samples that have counts, with these readings: "pit lid off" (rain
   cover lost) is probably harmless; "out of ground" may underestimate catch;
   "spilled" ranges from trivial to major; "trap tipped" (infalls) may
   underestimate midges. All are kept; a sensitivity check without the
   "out of ground", "spilled", and "tipped" samples is on the to-do list.

He also notes that pitfall catches measure activity density, and that
arthropods may move less when midges are abundant. That would bias the
estimated midge effect on pitfall catch downward; it is a point for the
paper's interpretation, not a data fix.

## To do at the refit

- [ ] Rerun `02-clean-data.R` and refit the model on the corrected data.
- [ ] Sensitivity analysis for the 2014 midge gap (S4).
- [ ] Sensitivity analysis without damaged-trap samples ("out of ground",
  "spilled", "tipped"; question 5 above, list in 27).

---

## Resolved: data and code errors

### E1. Raw file names in `00-clean-data-round1.R` did not exist — Resolved

The script read `pitfalls-08-17.csv`, `pitfalls-11-19.csv`,
`infalls-08-17.csv`, and `infalls-13-19.csv`, but the files were named
`myvatn_pitfalls.csv`, `pitfalls.csv`, `myvatn_infalls.csv`, and `infalls.csv`.

- **Status:** The raw files have been renamed to match the script
  (committed in `186763b`). Three are byte-identical to the old versions;
  `infalls-08-17.csv` differs from `myvatn_infalls.csv` only by a removed
  byte-order mark and an added final newline. All four files now exist (01).
- `data/README.md` now names the metadata files as they exist
  (`metadata-infall.csv`, `metadata-pitfall.csv`); every file in its tree
  matches `data/` and `data/raw/`.

### E2. Pitfall samples from 2013–2017 are counted twice — Resolved

`full_join(p1, p2, by = ...)` (`00-clean-data-round1.R` lines 56–59) matches
on every column, including `acar_total`. In `pitfalls-11-19.csv`,
`acar_total = trom_adult + trom_juv + acar` is NA for every 2011–2017 sample
because `trom_adult` and `trom_juv` are NA, while `pitfalls-08-17.csv` has
values. Overlapping samples therefore fail to match and appear twice: 377
Mývatn samples are duplicated (01).

The overlap check (lines 37–53) missed this for two reasons: it compares only
columns 7–14 one at a time, and `x[[2]] != x[[3]]` is NA when either side is
NA, which `filter()` drops. Counting NA-versus-value as a mismatch gives 549
mismatches in `acar_total` and none elsewhere (01).

Effect on `data/myv_arth.csv` (02):

| Year | Original / corrected `season_days` | Original / corrected count |
|---|---|---|
| 2013–2016 | 2 | 2 |
| 2017 | 1.73 | 1.91 |
| Other years | 1 | 1 |

- 2013–2016 catch rates (count / days) are unchanged, but the Poisson part of
  the model sees twice the individuals actually caught.
- 2017 is only partly duplicated, so its catch rates are shifted.
- **Fix:** join on the sample key only, for example
  `bind_rows(p1, anti_join(p2, p1, by = c("lakeid", "dist", "trans", "setdate", "coldate")))`.
  Mites (`acar`) are dropped from the analysis, so the `acar_total`
  disagreement does not need resolving for the analysed taxa.
- **Status:** `00-clean-data-round1.R` now uses this join. Run
  against the current raw files, it gives 1,170 pitfall rows (933 from
  `pitfalls-08-17.csv` plus 237 only in `pitfalls-11-19.csv`) with no
  duplicated sample among rows that survive cleaning. The resulting
  `season_days` is half the committed value in 2013–2016 and 1/1.73 in 2017,
  and equal in other years. The only plot-years whose `season_days` still
  exceeds their sampling window are in 2012 (E4). Where both files have a
  sample, they agree on every analysed column (05).
- `data/myv_arth.csv` has been regenerated without the duplicates (see
  "Regenerated data"); `rds_files/` will be rebuilt at the refit.
- **Overlap checks (lines 37–53 and 130–146):** in addition to the NA problem
  above, they filter on `!is.na(x[[7]])`, which is a column from the first
  file and so never removes unmatched rows; they join on `daysout`, so a
  sample whose `daysout` differs between files is never compared; they don't
  check that each sample appears once within each file; and they only print.
  These are now replaced in `00-clean-data-round1.R` by `check_unique_key()`
  and `compare_overlap()`, which stop the script on an unexpected duplicate or
  mismatch. The known `acar_total` disagreement and the two 2008 infall
  duplicates whose second copy is all NA are explicitly allowed (committed in
  `0408d4b`; the allowed list was cut from four to two when E5 was resolved).
  Tests are in (09).

### E3. Samples with NA counts still add their days to sampling effort — Resolved

`summarize(count = sum(round(count), na.rm = TRUE), season_days = sum(daysout))`
drops an NA count but keeps that sample's days, which is the same as treating
the sample as zero individuals caught. The infall summary (lines 170–177) does
the same for midges.

**Pitfalls** (01, 02):
- 19 samples have NA counts for five taxa and 12 for wolf spiders, totalling
  321 and 219 trap-days across 15 and 9 plot-years.
- 36 of 1,152 analysed rows shift by more than 0.05 on the
  `log1p(count / season_days)` scale.
- Worst case: hag, 5 m, 2018 has 11 counted days, not 74, so its catch rates
  are understated about 7-fold (sheet weavers: 14 / 74 versus 14 / 11).

**Midges** (02):
- 78 infall samples have NA midge totals, affecting 41 of 192 analysed
  plot-years.
- In 2014 every plot's midge rate is too low by about 0.55 log units (about
  42%). Other affected plot-years shift by up to 0.49 log units.
- Midges are the key predictor, so this is error concentrated in one year,
  which can bias both the midge and time coefficients.

**Fix:** drop NA samples before summing, or sum `daysout[!is.na(count)]`.

- **Pitfalls: resolved** (committed in `0408d4b`). `filter(!is.na(count))`
  before `summarize()` drops NA samples; hag 5 m 2018 sheet weavers now give
  14 over 11 days (17).
- **Infalls: resolved** (committed in `70268b1`). `filter(!is.na(midges))` before
  `summarize()` drops NA samples. The rebuilt data have no zero or NA midge
  values; hag 150 m 2014 is 73.6 midges/day (was 40.3), and btl 5 m 2013 is
  9,117 over 70 days (17).
- `data/myv_arth.csv` has been regenerated with both fixes (see "Regenerated
  data" below).

### E4. Overlapping pitfall deployments in 2012 — Resolved

31 samples in 2012 have a `setdate` earlier than the previous sample's
`coldate` at the same plot (02). This is why 2012 has 85 sampling days inside
an 82-day window (day-of-year 140–222). It is either a date-entry error or two
traps per plot; it needs checking against the field sheets.

Details are in `E4-2012-overlaps.md`. Briefly, 54 samples fall into 23 overlap
groups, all from `pitfalls-08-17.csv`. Counts differ within every group, so
the samples are distinct catches, not duplicate entries (06). No 2012 sample equals the sum of two or more other samples from its plot, or the average of two, on any count column (08).

Infall dates at the same plots (20). In other years, 95% of pitfall service
dates match an infall service date exactly at the same plot; in 2012, 72% did
before correction. 2012 infall samples follow an unbroken two-week schedule
(05/22 or 05/23, then 06/05, 06/19, 07/03, 07/17, 07/31, and 08/09) with no
overlaps.

Original entry file (24). A collaborator supplied the 2012 entry files
(`pitRaw2012.csv` and `2012 Myvatn Transect Data.xlsx`), now copied unchanged
into `data/raw/curated-2012/`. Every 2012 pitfall
row in `pitfalls-08-17.csv` matches a row there on six taxa, or the average of
two rows. The dates there differ from ours:

- Our 05/19–06/05 samples are entered as 06/05–06/19; the 05/19 set date was
  inferred during earlier curation (its own `comments 2` says so).
- Our 06/05–06/22 or 06/23 samples are entered as "set 06/22 or 06/23,
  collected 06/05". The 06/22 (Fellshóll, Haganes, Kálfaströnd) versus 06/23
  (Nóntangi, Vindbelgur) split matches the 2012 infall set dates, 05/22 and
  05/23, at the same sites, so these are May set dates entered as June.
- All 13 samples collected 08/09 are entered as set 06/26; earlier curation
  changed nine of them to 07/17.
- Samples collected 07/31 have no set date there; 07/17 was filled in.
- Our 06/19–07/03 values are averages of two counts collected 07/03 (three
  btl plots have one count). See "The two 07/03 counts" below.

The collaborator confirmed the May reading (set 05/22 or 05/23, collected
06/05) and agreed that all samples collected 08/09, including Nóntangi 150 m
and Vindbelgur, should be set 07/31. A July set date by month correction
(07/26) would overlap the 07/17–07/31 samples at those plots.

Status: corrections applied in `00-clean-data-round1.R` (21). These replace
the earlier June fix (moving the 06/19 set dates to 06/22 or 06/23), which was
wrong.

- 15 samples entered "06/22 or 06/23 to 06/05" become 05/22 (btl, hag, kal)
  or 05/23 (non, vin) to 06/05. Btl 5 m's sample from this batch, which had no
  set date and was dropped, becomes 05/22–06/05.
- 16 samples recorded 05/19–06/05 become 06/05–06/19.
- All 13 samples collected 08/09 start 07/31.

The two 07/03 counts. Each plot has one count in the main block of
`pitRaw2012.csv` (rows 56–107) and a second full set at the end (rows
112–130); `pitfalls-08-17.csv` has their average. Average catch per plot falls
through the season: 54 (06/05–06/19), 33 (first 07/03 count), 20 (second), 20
(07/31), and 11 (08/09). Within plot and taxon, the second count resembles the
07/31 samples (Spearman ρ 0.68) more than the first 07/03 count (0.53) (24).
So the second set is taken to be the missing 07/03–07/17 samples with a wrong
collection date; the collaborator considers this plausible, since the traps
had to be emptied for counting. `00-clean-data-round1.R` replaces each average
with its two counts, read from `data/raw/curated-2012/pitRaw2012.csv`, and
stops unless the counts average back exactly to `pitfalls-08-17.csv` (they
do, at all 16 plots). Btl 150 m has only the first count and btl 50 m only the
second, so each is missing one of the two samples. Columns map by name, except
`aran_other` = "baby Spiders" and `acar_total` = Mites + the second
"Thomisidae" column; with this mapping, the averages match on all eight
pitfall columns the script keeps.

2012 pitfall samples now run 05/22 or 05/23 to 06/05, then 06/05, 06/19,
07/03, 07/17, 07/31, and 08/09, with no overlaps and every service date on an
infall service date (21, 22). Most analysed plots now have 78–79 pitfall
trap-days in 2012 (70 at Kálfaströnd; 64–65 where a sample is missing or
blank). `E4-2012-overlaps.md` is kept as a record but won't be sent.

### E5. Conflicting duplicate samples within `infalls-08-17.csv` — Resolved (pair 2 by prediction; final)

Four Mývatn infall samples appear twice within `infalls-08-17.csv` with
different values (05, 07). The current cleaning keeps both copies, so their
midges are summed and their days counted twice.

Details, analyses, limitations, and references are in
`E5-pair-assignment.md`. In brief:

- **Pairs 3–4** (non 150 m and vin 5 m, 2008): one copy of each is all NA (a
  "missing data" placeholder and a possibly fallen trap). Drop those rows.
- **Pair 1** (hag 5 m 2012/06/05–06/19, lines 863–864): the collaborator's
  entry and processing sheets label these "SUBSAMPLE 1" and "SUBSAMPLE 2",
  both with "Total in sample" 770, which equals their summed midges (24); the
  collaborator agrees. `00-clean-data-round1.R` sums them into one sample
  (11 large and 759 small midges). This replaces the earlier assignment of
  line 863 to btl 50 m 2012/06/19–07/03, which stays missing. The entry
  sheet's 06/19–07/03 "BTL-1 50 m" sample belongs to a second Fellshóll
  transect (BTL-2) that isn't in this dataset: that day's "BTL-1" block
  includes an 80 m trap, which only BTL-2 has.
- **Pair 2** (non 50 m 2012/07/17–07/31, lines 942/944): both copies are
  labelled non 50 m in every collaborator sheet, and no kal 5 m sample exists
  for that period. No other record exists, so the prediction is final. Line 944 stays assigned to kal 5 m, as predicted from other
  distances, neighbouring samples, and season (92–95% accuracy on known test
  pairs at that evidence strength; the choice matters by 0.5–0.7 log units).
  Analyses are in `E5-pair-assignment.md`.
- 2012 midge totals change only at hag 5 m and btl 50 m (21, 23 second run).

The infall `full_join` on all columns in `00-clean-data-round1.R` has the same weakness
as the old pitfall join. It currently creates no cross-file duplicates,
because the two files agree on every overlapping sample (05), but a key-based
join would protect against future edits.

### E6. Overlapping infall deployment periods, including a mis-dated copy at btl 5 m in 2013 — Resolved

The duplicate and mismatch checks compare samples by exact set and collection
dates, so they can't see samples whose date ranges overlap. A within-plot
check (10) finds 16 infall samples that start before an earlier sample at the
same plot ended: 5 at btl 5 m in 2013 (all caused by one mis-dated row), 4
from the E5 pairs, 6 at Kálfaströnd (now E7), and 1 at flg 500 m.

- **btl 5 m, 2013 (the important one):** `infalls-13-19.csv` line 43 has a
  sample dated 2013/06/05 to 2013/08/14 with `daysout` 14 and counts
  identical to the 2013/07/31 to 08/14 sample (big 0, small 1,073, simuliids
  1). It's almost certainly a copy of that sample with the wrong set date.
  `infalls-08-17.csv` doesn't have it; its curation note mentions "two
  entries with the 2013-06-05 set date". Because the dates differ, it isn't
  matched and is kept. Days are recomputed from the dates, so it adds 1,073
  midges and 70 days. `data/myv_arth.csv` has 10,190 midges over 140 days
  (72.8/day) for this plot-year; without the copy it is 9,117 over 70 days
  (130.2/day), 0.58 log units higher.
- **E5 pairs:** 4 of the 16 are the E5 duplicates (same dates).
- **Kálfaströnd:** see E7.
- **flg 500 m, 2008:** a 1-day overlap. This plot isn't analysed, so no action
  is needed.

Pitfalls have no overlaps outside 2012 (E4).

**Fix:** drop line 43 of `infalls-13-19.csv` (or exclude it in
`00-clean-data-round1.R` with a comment), and add a within-plot date-overlap
check to `00-clean-data-round1.R` with the known E4, E5, and E7 cases
listed as allowed.

- **Status:** `00-clean-data-round1.R` drops the mis-dated
  btl 5 m row from `inf2` (committed in `0408d4b`). Exactly one row is
  removed, and the rebuilt btl 5 m 2013 values are 9,117 midges over 70 days,
  as expected (11, 17). `data/myv_arth.csv` has been regenerated.
- **Remaining overlaps:** E5 and E7 are now handled in the script, and
  flg 500 m needs no action. At the analysed sites, the only overlaps left
  are the two 2008 E5 duplicates, whose all-NA copies are removed by the
  NA-count filter (19).
- **Optional:** a within-plot date-overlap check in `00-clean-data-round1.R`
  would catch new overlaps if the raw data change. It isn't needed for the
  current data.

### E7. Overlapping Kálfaströnd infall dates in 2008 and 2011 — Resolved

At kal 5, 50, and 150 m, one infall sample starts before the previous one
ends, in both 2008 and 2011. All rows are in `infalls-08-17.csv` (10):

| Year | Earlier sample (lines) | Later sample (lines) | Overlap |
|---|---|---|---|
| 2008 | 06/17–06/26 (79–81) | 06/23–07/08 (110–112) | 3 days |
| 2011 | 07/05–07/20 (779–781) | 07/19–08/02 (803–805) | 1 day |

- **Recorded `daysout`:** in 2008, the `daysout` values (9 and 15) match the
  dates as written, so the overlap is internally consistent. In 2011, kal 5 m
  has `daysout` 7 and 12, where the dates give 15 and 14. kal 50 m and 150 m
  match their dates.
- **Pitfall visit dates at the same plots:** pitfalls were collected and
  reset on 2008/06/26 (next set 07/08) and collected on 2011/07/20. That
  suggests the infall set dates should be 06/26 and 07/20, not 06/23 and
  07/19. It's suggestive only, since infall and pitfall traps weren't
  necessarily serviced on the same day.
- **Comment:** kal 50 m 2011/07/05–07/20 (line 780) has "sample missing??"
  and "Refers to archived sample?", but it has counts.
- **Effect:** days are recomputed from the dates, so these plot-years each
  have 3 (2008) or 1 (2011) extra midge-trap-days, out of 75 and 78. That's a
  small bias in midge catch rate.

**Fix:** confirm the set dates against field sheets. If 06/26 and 07/20 are
right, correct them in the raw file or in `00-clean-data-round1.R` with a
comment.

- **Status:** field sheets aren't available, so the pitfall service dates
  were used. `00-clean-data-round1.R` sets the later samples' set dates to
  2008/06/26 and 2011/07/20 at all three distances, identifying rows by
  plot and dates; it stops unless exactly three rows match in each year. The
  samples are now consecutive, and midge-trap-days are 72 (2008, was 75) and
  77 (2011, was 78) (19).

### E8. Lost pitfall samples counted as zero wolf spiders — Resolved

Seven pitfall samples at analysed plots have `lyco_total` = 0 while every
other analysed taxon is NA, and their comments say the sample was missing or
the trap was lost, pulled out, or dropped (27). The E3 filter drops them for
the other taxa but keeps them for wolf spiders, adding 102 trap-days with no
catch:

| Plot | Dates | Days | Comment |
|---|---|---|---|
| vin 150 m | 2013/07/03–07/17 | 14 | Sample missing, not counted |
| kal 150 m | 2015/06/06–06/11 | 5 | cup dropped |
| hag 5 m | 2015/06/27–07/13 | 16 | Missing (both infall and pitfall out of place) |
| hag 150 m | 2015/06/27–07/13 | 16 | cup pulled out of ground? |
| hag 50 m | 2015/07/13–07/30 | 17 | pitfall out of ground |
| hag 150 m | 2016/06/30–07/19 | 19 | Pitfall lost to sheep, wind, or unknown force |
| hag 150 m | 2016/07/19–08/03 | 15 | Pitfall lost to sheep, wind, or unknown force |

- **Status:** `00-clean-data-round1.R` sets `lyco_total` to NA for pitfall
  rows with a wolf-spider count and every other analysed taxon NA, and stops
  unless there are exactly seven, all zero. No such rows remain (27). Wolf
  spider counts are unchanged; trap-days fall at the six affected plot-years,
  e.g. hag 150 m 2016 from 72 to 38 (23, fourth run).

### E9. Comments in `pitfalls-08-17.csv` are misaligned for 2013–2017 — Won't fix (no effect on counts)

For samples in both pitfall files, the `comments` text in
`pitfalls-08-17.csv` usually sits 72 rows away from where the same text sits
in `pitfalls-11-19.csv` (109 of 109 mismatched comments found elsewhere; 2013–2017)
(28). The 11-19 file is the aligned one: its "lost" and "missing" comments sit
on rows without counts, while 08-17's sit on rows with counts. Counts agree
between the files on every shared sample (05), so only the comments are
shifted. The cleaning script doesn't use comments; anyone reading comments for
2013–2017 should use `pitfalls-11-19.csv`.

- **Status:** recorded in a comment in `00-clean-data-round1.R`; not fixed,
  since the cleaning doesn't use comments.

### Recounted pitfall samples (2013–2014) — Accepted as is

For three analysed samples (hag 50 m and vin 150 m 2013/06/05–06/18, kal 50 m
2014/07/09–07/19), `pitfalls-11-19.csv` notes a large discrepancy (22–34
animals) between old and new counts, with the new counts used (27). The new
counts are assumed accurate.

### Regenerated data

`00-clean-data-round1.R` now writes `data/myv_arth.csv`, which was
regenerated on 2026/11/24 with fixes E2–E7. Compared with the previous
version (23):

- Same 1,344 rows (site × distance × year × taxon) and columns, with no
  duplicated keys.
- Pitfalls, 2013–2016: counts and trap-days are both halved at the analysed
  sites (E2), so catch per trap-day is unchanged. In 2017 both fall to
  0.51–0.64 of their old values, because 59 of the 74 samples were in both
  files and were counted twice, while the other 15 were not.
- Pitfall trap-days fall in 2010 (0.96), 2012 (0.75, mainly E4), 2018 (0.88),
  and 2019 (0.97) with counts unchanged, so catch per trap-day rises in those
  years (E3 and E4).
- Midges: totals change only in 2013 (0.992, E6). Trap-days fall in every year
  except 2009, most in 2014 (0.60). In 2014, all 24 infall samples from
  06/08–06/22 and 18 of 24 from 06/22–07/05 have no midge count, so the 2014
  rate now comes from the remaining samples only. That gives correct trap-days
  but leaves 2014 with little early-season coverage, which matters for S4.
- Second regeneration, after the collaborator-based E4 and E5 fixes (23,
  second run): only 2012 changes. Pitfall counts at analysed plots rise
  1–8% (btl 5 m's 05/22–06/05 sample is restored), and pitfall trap-days
  change at 15 plots. Midge totals change only at hag 5 m and btl 50 m.
- Third regeneration, after splitting the 2012 07/03 pitfall counts (23,
  third run): only 2012 pitfalls change. At analysed plots, counts rise
  7–26% by taxon and trap-days 20%, so 2012 catch per trap-day changes by
  −11% to +5%.
- Fourth regeneration, after E8 (23, fourth run): only wolf-spider trap-days
  change, at six plot-years in 2013, 2015, and 2016.
- `02-clean-data.R` and the model fit (`rds_files/`) have not been rerun
  against the new file, so every model result in this document still uses the
  old data.

---

## Resolved: package (`trans_trends_pkg`)

### P1. `log_lik` leaves out the offset — Fixed in package 1.0.6 (package commit `4a4c114`; installed in renv)

In `inst/stan/armm_ss_lnp.stan`, the model uses
`lognormal(ly_pred + offset, sig_obs)` but `log_lik` uses
`lognormal_lpdf(y_pred[i] | ly_pred[i], sig_obs)`. The LOO and WAIC printed by
`summary()` (called in `04-fit_models.R`) are therefore wrong. They are also
computed given the per-observation latent rates `y_pred`, which makes
leave-one-out unreliable even after the offset is fixed.

- **Status:** `log_lik` now uses `ly_pred + y_offset`. Stan's `log_lik`
  matches a by-hand calculation with the offset to within 6e-10 (29). The
  conditional-on-latent-states caveat remains and is now stated in `?loo` and
  `?waic`; in the package's example fit, 89 of 100 Pareto k values are above
  0.64, so LOO shouldn't be used to compare these models.

### P2. Documentation doesn't match the Stan code — Fixed in package 1.0.6 (package commit `4a4c114`; installed in renv)

- The `priors` argument is accepted but never passed to Stan.
- The docs describe Normal priors on φ (μ = 0, σ = 0.5) and say
  `ar_bound = FALSE` allows φ > 1. Stan fixes φ to [0, 1] with a `Beta(2, 2)`
  prior, and `p_bound` is unused. Negative autocorrelation is impossible
  (ground spiders' φ sits near the bound: median 0.04).
- The intercept and fixed-effect prior is `Normal(0, 5)` in `armm_ss_lnp.stan`
  and `Normal(0, 1)` in `armm_ss.stan`, also undocumented.
- **Status:** `?armm` now has a "Priors" section listing the priors actually
  used by each model, `ar_bound` is documented as ignored (φ is always in
  [0, 1]), and a non-NULL `priors` argument now stops with an error instead of
  being silently ignored (29).

### P3. The missing-levels check is backwards — Fixed in package 1.0.6 (package commit `4a4c114`; installed in renv; did not affect this fit)

In `check_len_sort_data()`, `length(levels(x)) < length(unique(x))` can never
be true; it should be `>`. Combined with `form_info_w_rand()` offsetting
`g_mat` columns by `max()` of the previous column rather than its number of
levels, an unused factor level would misalign random-effect indices. All
levels are present in this dataset.

- **Status:** the check now uses `>`, so a factor with an unused level stops
  with the `droplevels` message, and `g_mat` columns are offset by the
  cumulative number of levels. With all levels present, `b_groups` is
  identical to 1.0.5 (29).

Package-wide changes needed to rebuild with the current toolchain (rstan
2.32): the Stan files use the new array syntax (`array[N] real x;`), and the
data variable `offset` (now a reserved word in Stan) is renamed `y_offset` in
the Stan file and in `armm()`. `DESCRIPTION` now requires rstan and
StanHeaders >= 2.26 and the version is 1.0.6. With the same data and seed,
1.0.6 gives posterior draws identical to 1.0.5 (29).

---

## Resolved: minor

### M1. Convoluted `time` construction in `02-clean-data.R` — Resolved

`factor(year, levels = c(1:max(year))) |> as.numeric()` creates a factor with
2,019 levels and returns `year`. `time = year - min(year)` is equivalent.

- **Status:** `02-clean-data.R` now uses `time = year - min(year)`, which
  gives identical values (30).

### M2. Results recorded only as comments in `05` — Resolved

The effect-size tables in `05-model-summaries.R` exist only as pasted
comments. Writing them to a file would tie each number in the paper to a
saved output.

- **Status:** `05-model-summaries.R` now computes each effect size draw by
  draw and writes the median and 95% interval for every taxon to
  `tables/effect-sizes.csv` (the 10-fold midge multiplier, total percent
  change, and one-year percent change). The pasted comments are removed. Run
  on the existing (old-data) fit, the medians match the old comments to within
  5e-4 (30). The table isn't committed yet, because the current fit uses the
  old data; it will be written when the model is refitted. The effects still
  use the `change = FALSE` interpretation (S1).

---

## Sampler health (no issue)

No divergences, no transitions at maximum tree depth, energy diagnostic
(E-BFMI) 0.34–0.43 per chain, maximum R-hat 1.009, and minimum effective
sample size 391 (`sig_proc`). The per-taxon slopes rebuilt in
`05-model-summaries.R` (`re_draws`) match Stan's own `beta` exactly, and
`rstan::extract(pars = c("sig_proc", "sig_obs", "sig_beta"))` returns them in
the requested order, so the `set_names()` labels in `extract_effect_info()`
are correct. (03)

