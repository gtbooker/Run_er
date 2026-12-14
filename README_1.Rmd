---
output: github_document
---

<!-- README.md is generated from README.Rmd. Please edit that file -->

```{r, include = FALSE}
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)
```

# Run_er

<!-- badges: start -->
<!-- badges: end -->

The goal of Run_er is to ...

## Overview

**Run_er** is an R package designed to calculate the explanatory ratio and visualize related plots. Explanatory ratio is a metric that quantifies the ability of an independent variable to predict the distribution of a binary dataset on a scale from 0 (uniform distribution, i.e. no explanatory power) to 1 (a perfect distribution, i.e. complete explanatory power). To the authors' knowledge there is no existing R package that calculates this metric, thus the purpose of this package to fill in this gap. It is compatible with spatial and tabular data.

The package provides tools for:
- calculating the explanatory ratio
- creating a table to organize the independent variable and binary variables  
- calculating the relative frequency
- visualizing the cumulative distribution plots

It is intended for researchers, analysts, and other users interested in [target application].

## Installation

You can install the development version of PackageName from GitHub:

```r
Install.packages("runer") 

Remotes::install_github("gtbooker/Run_er") for Github 
```

## Usage

Load the package:

```r
library(runer)
```

## Functions

The package includes the following functions:

| Function | Description |
|---|---|
| `class_table()` | builds binary variable class loss per independent variable class table |
| `summarise_er()` | computes relative requency table, the ER, and the calibration AUC |
| `plot_gain_curve()` | Plots Cumulative distribution of dependent class loss |
| `run_er()` | one function for performing the work of all three functions above |
| `run_er_multi()` | Accommodates several explanatory variables |

## Example workflow

This section demonstrates how the package's functions can be combined into a typical workflow.

```r
#insert vignettes

```

## Dependencies

PackageName relies on the following R packages:

- terra
- ggplot

## Documentation

For detailed information about individual functions, see run_er.R

## License

[Specify your package license.]