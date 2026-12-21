

# trans_trends

[![DOI](https://zenodo.org/badge/227422889.svg)](https://zenodo.org/badge/latestdoi/227422889)


Code and data for the paper, "Heterogeneous responses of tundra 
arthropods to spatiotemporal variation in resource subsidies."
The R package that fits the models can be found at 
<https://github.com/lucasnell/trans_trends_pkg>.

This repository was created and is maintained by
[Lucas A. Nell](https://github.com/lucasnell).



# Organization

These are the main top-level files/folders:

``` bash
.
├── .Rprofile
├── README.md
├── renv.lock
├── trans_trends.Rproj
├── data
├── figures
├── rds_files
├── renv
├── review
├── scripts
└── tables
```

The following files/folders should be present:

- `.Rprofile`: small file that contains R code that is run when R is started.
  Used for `renv` package.
- `README.md` this file
- `renv.lock`: JSON file containg info about all the packages (and their 
  versions) to install to replicate our R environment using the `renv` package
- `trans_trends.Rproj`: file saving this RStudio Project's preferences
- `data`: Folder containing all datasets associated with this paper.
- `figures`: Folder containing figures created from this paper.
  Note that this folder should be empty and is populated by running the
  R scripts.
- `rds_files`: Folder containing RDS files created for model fits and 
  cleaned data.
  Note that this folder should be empty and is populated by running the
  R scripts.
- `renv`: Largely empty folder containing the R package library if using
  the `renv` package to replicate our R environment
- `review`: Code and statistical review of this project and its R package:
  `ISSUES.md` lists every issue and its status, and each numbered R script
  there has its output saved next to it.
- `scripts`: Folder containing R scripts for data cleanup, model fitting, and 
  creating figures / tables.
- `tables`: Folder containing tables created by the R scripts
  (`effect-sizes.csv` from `scripts/05-model-summaries.R`).
  Like `figures`, it is populated by running the R scripts.

Note that `data`, `figures`, `rds_files`, and `scripts` have their own `README.md` files
that should be referenced for specific files.



# Replicating the R environment

I used R version 4.6.2 (platform: aarch64-apple-darwin23) for all my scripts.

This project uses the `renv` package, so if you want to use this, you must
first install it:

``` r
install.packages("renv")
```

Then to install all the packages I used for these analyses, you can simply run
the following while having this project's main directory as your working
directory:

``` r
renv::restore()
```

If you’d rather avoid `renv`, then you can install all the packages (in
the versions I used) this way:

``` r
if (!requireNamespace("jsonlite", quietly = TRUE)) install.package("jsonlite")
pkg_list <- jsonlite::read_json("renv.lock")[["Packages"]]
pkg_vers <- lapply(pkg_list, \(x) paste0(x[["Package"]], "@", x[["Version"]]))
pkg_vers[["TransTrendsPkg"]] <- NULL  # bc we're getting this one from github

# Most packages from CRAN:
install.packages(do.call(c, pkg_vers))

# Now TransTrendsPkg from GitHub:
remotes::install_github(paste0("lucasnell/trans_trends_pkg@",
                               pkg_list[["TransTrendsPkg"]][["RemoteSha"]]))
```

If you've downloaded the `trans_trends_pkg` repo, you can also install from source:

``` r
# If using `renv`:
renv::install("/PATH/TO/trans_trends_pkg")

# If not using `renv`:
if (!requireNamespace("devtools", quietly = TRUE)) install.package("devtools")
pkg <- devtools::build("/PATH/TO/trans_trends_pkg")
install.packages(pkg, repos = NULL, type = "source")
```

