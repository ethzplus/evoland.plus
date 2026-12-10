# evoland.plus <img src="man/figures/evoland-plus-logo.svg" alt="plus shaped logo" height="150" width="150" align="right" />

<!-- badges: start -->
[![R CMD check (main)](https://img.shields.io/github/actions/workflow/status/ethzplus/evoland.plus/R-CMD-check.yaml?branch=main&event=push&label=R%20CMD%20check%20%28main%29)](https://github.com/ethzplus/evoland.plus/actions/workflows/R-CMD-check.yaml?query=branch%3Amain+event%3Apush)
[![R CMD check (develop)](https://img.shields.io/github/actions/workflow/status/ethzplus/evoland.plus/R-CMD-check.yaml?branch=develop&event=push&label=R%20CMD%20check%20%28develop%29)](https://github.com/ethzplus/evoland.plus/actions/workflows/R-CMD-check.yaml?query=branch%3Adevelop+event%3Apush)
<!-- badges: end -->

## Overview

The `evoland.plus` R package (`evoland` for evolving land use, `plus` for [plus.ethz.ch](https://plus.ethz.ch/)) simulates land use / land cover change (LULCC).
It implements a statistically calibrated, constrained model that predicts where land use will change: models of past transitions give each location a *transition potential*, and an *allocation* places a given quantity of change in space according to these potentials.

```mermaid
---
config:
  theme: neutral
---
flowchart LR
    setup["<b>i. Setup</b><br>LULC categorization<br>Spatial domain<br>Temporal domain"]
    data["<b>ii. Data</b><br>LULC observations<br>Predictors<br>Quantization"]
    calibration["<b>iii. Calibration</b><br>Feature selection<br>Transition potential models"]
    allocation["<b>iv. Allocation</b><br>Demand<br>Allocation parameters<br>Stochastic allocation"]
    projection@{shape: doc, label: "LULC data @ t+1"}
    evaluation["<b>v. Evaluation</b><br>Backcast<br>Forecast skill<br>Ensemble summaries"]

    setup --> data --> calibration --> allocation --> projection
    projection -->|"t+1 becomes t"| allocation
    projection --> evaluation
```

- **Setup**: define the land use classes, the grid of locations and the periods to observe and to simulate.
- **Data**: ingest observed LULC data and predictors (e.g. elevation, distance to roads, neighboring land use) into a database.
- **Calibration**: select predictors and fit one statistical model of transition potential per transition.
- **Allocation**: for each future period, predict the transition potentials and allocate the demanded change; the allocated land use of each period is the starting point for the next.
- **Evaluation**: compare allocated LULC data with observations withheld from calibration, and summarize ensembles of runs.

Every step reads its inputs from and writes its results to one database, so that each step can be rerun, inspected or replaced independently.
Scenario and sensitivity runs override only the inputs they change, such as data, models, transition rates or allocation parameters, and inherit the rest.

## Installation

With [rv](https://a2-ai.github.io/rv-docs/), add the package to your project's `rproject.toml` and run `rv sync`:

```toml
dependencies = [
    { name = "evoland.plus", git = "https://github.com/ethzplus/evoland.plus/", branch = "main" },
]
```

Without rv, install it with remotes:

```r
# install.packages("remotes")
remotes::install_github("ethzplus/evoland.plus")
```

The package compiles C++ code, so you need a working build toolchain (Rtools on Windows, Xcode command line tools on macOS), and [terra](https://rspatial.github.io/terra/) needs GDAL and PROJ.
The optional Dinamica EGO allocator needs an external program, see [Installing Dinamica EGO](https://ethzplus.github.io/evoland.plus/articles/install-dinamica.html).

## Documentation

The documentation is published for the [release](https://ethzplus.github.io/evoland.plus/) (from `main`) and the [development version](https://ethzplus.github.io/evoland.plus/dev/) (from `develop`).

- [Get started](https://ethzplus.github.io/evoland.plus/articles/evoland.plus.html): a tutorial that walks through the workflow above on synthetic data.
- [Articles](https://ethzplus.github.io/evoland.plus/articles/): how-to guides, e.g. ingesting predictors, [choosing an allocator](https://ethzplus.github.io/evoland.plus/articles/allocators.html) or running stochastic ensembles.
- [Reference](https://ethzplus.github.io/evoland.plus/reference/): every exported function and table, also available in R as `?function_name`.
- [Design rationale](https://github.com/ethzplus/evoland.plus/tree/main/devdocs/design): the modelling workflow, the database schema and the package structure.

## Contributing

PRs are very welcome!
It's probably best to first discuss the underlying issue; @mmyrte is very happy to help figure out a solution.
Conventions for R, C++, SQL and prose are collected in the [style guide](https://github.com/ethzplus/evoland.plus/blob/main/devdocs/style/README.md); [AGENTS.md](https://github.com/ethzplus/evoland.plus/blob/main/AGENTS.md) has the project layout and development commands.
Code should be formatted with [air](https://posit-dev.github.io/air/) before committing.

The repository's [`rproject.toml`](https://github.com/ethzplus/evoland.plus/blob/main/rproject.toml) sets up a development library: run `rv sync` in your checkout, then `devtools::load_all()` to load the package from source.
Tests are written as `tinytest`s that can be run after package installation, ensuring that your system is set up correctly.

## License

This project is licensed under the AGPL-3 License - see the [LICENSE.md](LICENSE.md) file for details.

## Acknowledgments

This work represents a re-implementation and enhancement of [Benjamin Black's](https://github.com/blenback) land use model published at <https://github.com/ethzplus/evoland-plus-legacy>, building on substantial prior experience while modernizing the technical implementation.
The [evoland-plus HPC](https://ethzplus.github.io/evoland-plus-HPC/) pipeline couples the land use model for Switzerland with species distribution modelling and indicators of nature's contributions to people on high performance computing clusters.
