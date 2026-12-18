# bspcov

[![CRAN version](https://img.shields.io/cran/v/bspcov?label=CRAN)](https://cran.r-project.org/package=bspcov)
[![GitHub release](https://img.shields.io/github/v/release/statjs/bspcov?label=GitHub)](https://github.com/statjs/bspcov/releases/latest)
[![Development build](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.github.com%2Frepos%2Fstatjs%2Fbspcov%2Freleases%2Ftags%2Fdev-latest&query=%24.name&label=dev&color=orange)](https://github.com/statjs/bspcov/releases/tag/dev-latest)
[![R CMD check on main](https://img.shields.io/github/actions/workflow/status/statjs/bspcov/check.yml?branch=main&label=R%20CMD%20check)](https://github.com/statjs/bspcov/actions/workflows/check.yml?query=branch%3Amain)
[![Required R version](https://img.shields.io/badge/R-%E2%89%A5%204.2-276DC3)](https://github.com/statjs/bspcov/blob/main/DESCRIPTION)
[![License](https://img.shields.io/badge/license-GPL--2-blue)](https://github.com/statjs/bspcov/blob/main/LICENSE.txt)

An R package for Bayesian Sparse Estimation of a Covariance Matrix

![S&P 500 Example](https://github.com/statjs/bspcov/blob/main/figs/thresPPPheatmap.png?raw=true "SP 500 Example")

## Building

To build the package from source, you need to have the following:

```R
# lock the renv
pkgs <- c("GIGrvg", "coda", "progress", "BayesFactor", "MASS", "mvnfast", 
          "matrixcalc", "matrixStats", "purrr", "dplyr", "RSpectra", "Matrix", 
          "plyr", "CholWishart", "magrittr", "future", "furrr", "ks", "ggplot2", 
          "ggmcmc", "caret", "FinCovRegularization", "mvtnorm", "stats", 
          "patchwork", "reshape2", "future.apply")
renv::snapshot(packages = pkgs)

# update docs
devtools::document()
```

```bash
## build package and manual
R CMD build .
R CMD Rd2pdf --force --no-preview -o bspcov-manual.pdf .
```

## Releases

- Each push to `main` that passes the Linux, macOS, and Windows checks
  updates the [development release](https://github.com/statjs/bspcov/releases/tag/dev-latest).
  Its package version appends 9000 plus the number of commits since the
  last stable tag to that tag's version (for example, `1.0.4.9007`).
- A tag such as `v1.0.5` must match the version in `DESCRIPTION`.
  The release workflow checks the source archive, including extended
  examples, before publishing the package and PDF manual.
- The rolling tag identifies the source commit. Install the attached
  `.tar.gz` to get the numbered development build.

## Installation

You can install the `bspcov` package from [CRAN](https://CRAN.R-project.org/package=bspcov):
```r
install.packages("bspcov")
```
or the development version from GitHub, by using the function `install_github()` from [`devtools`](https://CRAN.R-project.org/package=devtools) package:
```r
devtools::install_github("statjs/bspcov", ref = "main")
```

## Related publications

* Lee, K., Jo, S., & Lee, J. (2022). The beta-mixture shrinkage prior for sparse covariances with near-minimax posterior convergence rate. Journal of Multivariate Analysis, 192, 105067, DOI: 10.1016/j.jmva.2022.105067.
* Lee, K., Jo, S., Lee, K., & Lee, J. (2024). Scalable and optimal Bayesian inference for sparse covariance matrices via screened beta-mixture prior. Bayesian Analysis, 1(1), 1-28, DOI: 10.1214/24-BA1495.
* Lee, K., Lee, K., & Lee, J. (2023). Post-processed posteriors for banded covariances. Bayesian Analysis, 18(3), 1017-1040, DOI: 10.1214/22-BA1333.
* Lee, K., & Lee, J. (2023). Post-processed posteriors for sparse covariances. Journal of Econometrics, 236(1), 105475, DOI: 10.1016/j.jeconom.2023.105475.

## Acknowledgement

This work was supported by the National Research Foundation of Korea(NRF) grant funded by the Korea government(MSIT)   
(RS-2023-00211979, NRF-2022R1A5A7033499, NRF-2020R1A4A1018207, and NRF-2020R1C1C1A01013338)
