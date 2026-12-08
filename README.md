# packagename

<!-- badges: start -->
[![CRAN status](https://r-pkg.org)](https://r-project.org)
[![R-CMD-check](https://github.com)](https://github.com)
<!-- badges: end -->

`packagename` provides tools to quantify land-cover transitions and compute explanatory loss ratios across multi-layer spatial rasters built on `terra`. It handles binary presence-absence layers, categorical distance rasters, and automated CSV summaries.

## Installation

You can install the released version of `packagename` from [CRAN](https://CRAN.R-project.org) with:

```r
install.packages("packagename")
```

Or install the development version from [GitHub](https://github.com/) with:

```r
# install.packages("pak")
pak::pak("username/packagename")
```

## Example

This example shows how to load a 3-layer `SpatRaster` stack (initial presence, final presence, and an explanatory categorical variable) and calculate the class-area loss ratio:

```r
library(packagename)
library(terra)

# Load sample 3-layer raster stack
r_stack <- rast(system.file("extdata/sample_stack.tif", package = "packagename"))

# Compute transition loss ratio across classes
results <- explanatory_ratio(
  in_stack = r_stack,
  csv = FALSE
)

# View the overall ratio and class breakdown
results\$ratio
head(results\$variable_summary)
```

## Main Functions

* `explanatory_ratio()`: Calculates expected versus actual class-area loss between two binary time steps against a third categorical raster.
* `bin_raster()`: Reclassifies continuous spatial layers into quantile-based discrete bins.

## Citation

If you use `packagename` in your research, please cite it using:

```r
citation("packagename")
```
