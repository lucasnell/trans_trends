# trans_trends: working notes for Claude

Code and data for the Mývatn arthropod trends paper. The model package is
`TransTrendsPkg` (repo `../trans_trends_pkg`, GitHub `lucasnell/trans_trends_pkg`).

## Pipeline

Run scripts from the project root, in order:

1. `scripts/00-clean-data-round1.R`: raw files → `data/myv_arth.csv`
   (running it rewrites that file). Every season is cut at 07/23
   (`truncate_season()`; S4 in `review/ISSUES.md`).
2. `scripts/02-clean-data.R`: → `rds_files/data-fit.rds`.
3. `scripts/04-fit_models.R`: → `rds_files/model-fit.rds`. Needs
   TransTrendsPkg >= 1.0.7 (`start` and `start_mean`; S2).
4. `scripts/05-model-summaries.R`: figures and `tables/effect-sizes.csv`.

`00-preamble.R` is sourced by the others; `01` and `03` make figures.

## Data rules

- Never edit `data/raw/*.csv` (also blocked in `.claude/settings.json`).
  Fix raw-data problems in `00-clean-data-round1.R`, with a comment saying
  why, rows identified by their values (not position), and a `stopifnot()`
  on the number of rows matched.
- `data/raw/curated-2012/` holds a collaborator's original 2012 entry files,
  copied unchanged; the cleaning script reads `pitRaw2012.csv`.
- `data/external/` is untracked (window-trap data from
  https://doi.org/10.6084/m9.figshare.30471884; others download it).
- Collaborator files on Box (`_trans_trends/jamie-data-email-2026-12-21/`)
  must not be added to the repo. Scripts that read them keep their output
  untracked (`.gitignore`).

## Review workflow

- `review/ISSUES.md` is the master list (open issues first; status key at the
  top). Update it whenever an issue changes.
- Every number in a note comes from `review/NN-name.R` with its output saved
  as `review/NN-name-output.txt`; add each script to the table in
  `ISSUES.md`. Next number: 45.
- In reports, write dates with slashes (2012/06/05, or 06/05 when the year is
  clear) and put a note under the title that dates are year/month/day.

## Environment

- renv is used. To update `TransTrendsPkg` in the lockfile, install it and
  then use `renv::record()`; `renv::snapshot(packages = ...)` drops every
  other package from the lockfile. Install with `dependencies = "none"`
  (`renv::install()`): otherwise it upgrades StanHeaders past the locked
  version and builds the package against it.
- Build the package against the project's renv library (install from the
  project directory), not the global library: the global `RcppParallel` is
  newer and the result won't load under renv.
- Stan files use the new array syntax; `offset` is reserved in Stan, so the
  data variable is `y_offset`.
