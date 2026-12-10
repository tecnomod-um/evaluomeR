
# evaluomeR <img src="man/figures/logo.svg" align="right" height="120" alt="evaluomeR logo" />

[![Bioconductor release](https://bioconductor.org/shields/build/release/bioc/evaluomeR.svg)](https://bioconductor.org/packages/release/bioc/html/evaluomeR.html)
[![Downloads](https://bioconductor.org/shields/downloads/release/evaluomeR.svg)](https://bioconductor.org/packages/release/bioc/html/evaluomeR.html)
[![Years in Bioconductor](https://bioconductor.org/shields/years-in-bioc/evaluomeR.svg)](https://bioconductor.org/packages/release/bioc/html/evaluomeR.html)
[![R-CMD-check](https://github.com/tecnomod-um/evaluomeR/actions/workflows/test.yaml/badge.svg?branch=master)](https://github.com/tecnomod-um/evaluomeR/actions/workflows/test.yaml)
[![pkgdown](https://github.com/tecnomod-um/evaluomeR/actions/workflows/pkgdown.yaml/badge.svg?branch=master)](https://github.com/tecnomod-um/evaluomeR/actions/workflows/pkgdown.yaml)
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue)](LICENSE)
[![R >= 3.6](https://img.shields.io/badge/R-%3E%3D3.6-276DC2?logo=r&logoColor=white)](https://cran.r-project.org/)
[![GitHub release](https://img.shields.io/github/v/release/tecnomod-um/evaluomeR?sort=semver)](https://github.com/tecnomod-um/evaluomeR/releases)
[![Live demo](https://img.shields.io/badge/demo-live-4ade80?logo=react&logoColor=white)](https://tecnomod-um.github.io/evaluomeR/app/)

The **evaluomeR** package permits to evaluate the reliability of bioinformatic metrics by analysing
the stability and goodness of the classifications of such metrics. The method takes the measurements of 
the metrics for the dataset and evaluates the reliability of the metrics according to the 
following analyses: Correlations, Stability and Goodness of classifications.

- **Documentation:** [tecnomod-um.github.io/evaluomeR](https://tecnomod-um.github.io/evaluomeR/)
- **Interactive demo:** [tecnomod-um.github.io/evaluomeR/app](https://tecnomod-um.github.io/evaluomeR/app/)

# Installation

The recommended way to use **evaluomeR** is via Docker — see [tools/DOCKER.md](tools/DOCKER.md) for build instructions and example commands.

**evaluomeR** is also available on [Bioconductor (release)](https://www.bioconductor.org/packages/release/bioc/html/evaluomeR.html) and [Bioconductor (devel)](https://www.bioconductor.org/packages/devel/bioc/html/evaluomeR.html).

To install the latest development version from GitHub:

```bash
devtools::install_github("tecnomod-um/evaluomeR") # Latest commit
devtools::install_github("tecnomod-um/evaluomeR@v1.7.9") # Latest release
```

# Documentation

For further information check our [manual](https://www.bioconductor.org/packages/release/bioc/vignettes/evaluomeR/inst/doc/manual.html) or the [PDF version](https://www.bioconductor.org/packages/release/bioc/manuals/evaluomeR/man/evaluomeR.pdf).
