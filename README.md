
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bayesCT <img src="man/figures/logo.png" align="right" width="150" height="150" />

<!-- badges: start -->

[![Build
Status](https://travis-ci.org/thevaachandereng/bayesCT.svg?branch=master)](https://app.travis-ci.com/thevaachandereng/bayesCT)
[![CRAN\_Status\_Badge](https://www.r-pkg.org/badges/version/bayesCT)](https://cran.r-project.org/package=bayesCT)
[![Download\_Badge](https://cranlogs.r-pkg.org/badges/bayesCT)](https://cran.r-project.org/package=bayesCT)
[![License: GPL
v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![contributions
welcome](https://img.shields.io/badge/contributions-welcome-brightgreen.svg?style=flat)](https://github.com/thevaachandereng/bayesCT/issues)
[![Build
status](https://ci.appveyor.com/api/projects/status/2wfwigrrcpom0oi9/branch/master?svg=true)](https://ci.appveyor.com/project/thevaachandereng/bayesct/branch/master)
[![codecov](https://codecov.io/gh/thevaachandereng/bayesCT/branch/master/graph/badge.svg)](https://app.codecov.io/gh/thevaachandereng/bayesCT)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/thevaachandereng/bayesCT/master?urlpath=rstudio)
[![lifecycle](https://img.shields.io/badge/lifecycle-stable-green.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
<!-- badges: end -->

# Overview

`bayesCT` is a R package for simulation and analysis of adaptive
Bayesian randomized controlled trials under a range of trial designs and
outcome types. Currently, it supports Gaussian and binomial outcomes.
For time-to-event adaptive designs, see the
[goldilocks](https://CRAN.R-project.org/package=goldilocks) package. The
`bayesCT` package website is available
[here](https://thevaachandereng.github.io/bayesCT/). Please note this
package is still under development.

# Installation

Prior to analyzing your data, the R package needs to be installed. The
easiest way to install `bayesCT` is through CRAN:

``` r
install.packages("bayesCT")
```

`bayesCT` can also be downloaded and installed via GitHub. The most
useful if want to download a *specific* version of the package (which
can be found at <https://github.com/thevaachandereng/bayesCT/releases>):

``` r
devtools::install_github("thevaachandereng/bayesCT@vx.xx.x")

# or 

devtools::install_version("bayesCT", version = "x.x.x", repos = "http://cran.us.r-project.org")
```

The latest developmental version of the package can be downloaded and
installed by running:

``` r
devtools::install_github("thevaachandereng/bayesCT")
```

After successful installation, the package must be loaded into the
working space:

``` r
library(bayesCT)
```

# Usage

See the vignettes for usage instructions and example.

# Code of Conduct

Please note that this project is released with a [Contributor Code of
Conduct](https://github.com/thevaachandereng/bayesCT/blob/master/CONDUCT.md).
By participating in this project you agree to abide by its terms.

# License

`bayesCT` is available under the open source [GNU General Public
License, version 3](https://www.r-project.org/Licenses/GPL-3).
