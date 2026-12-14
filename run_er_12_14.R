# =====================================================================
# Relative frequency / Explanatory Ratio (ER), simplified
# Usage:
# class_table <- function(indep, first, second, presence, absence,
#                         mask = NULL, mask_value = 1, use_area = FALSE, unit = "km",
#                         data = NULL, weight = NULL)
#
#indep : independent cateogrical variable, or binned/ranked continuous variable
#first: first binary map 
#second: second binary map 
#presence: the value of presence data
#absence: the vaue of absence data 
#mask: if spatial data, a map of pixels to mask from analysis
#mask_value: the value of pixels to be masked 
#use_area : FALSE if calculating pixels or table units, TRUE if calculating 
#area. Area calculations are done by calculating the area of each pixel
#and is crs dependent 
#unit : the unit of measurement you would like your relative frequencies 
#data: is_vec when using tabular data
#weight: the weight matrix used to calculate frequency in non spatial data (check with A)
#calculated in, this does not need to be the original unit
#
#Returns 
#Tab - a tabular output with relative frequencies of boolean dependent 
#variable class loss per independent variable class 
#----------------------------------------------------------------------
#plot_gain_curve(tab, auc, labels = NULL, title = "", unit = "pixels", 
#                k = 1000,
#                xlab = "Cumulative initial size",
#                ylab = "Cumulative change")
#tab is the output of class_table
#
#Returns
#Cumulative frequency distribution of dependent class loss and the independent
#variable(s)
#----------------------------------------------------------------------
#summarise_er <- function(tab)
#
#Returns
#the relative requency table, the ER, and the calibration AUC 
-----------------------------------------------------------------------
#run_er <- function(indep, first, second, presence, absence, mask = NULL, 
#                   labels = NULL, use_area = FALSE, unit = "km")
#SEE WHY THIS DOESN'T TAKE A MASK_VALUE 
#Returns
#Uses one function to perform the work of all three functions above  
# =====================================================================
library(terra)
library(ggplot2)
# Per-class table
class_table <- function(indep, first, second, presence, absence,
                        mask = NULL, use_area = FALSE, unit = "km",
                        data = NULL, weight = NULL, mask_value = 1) {
  
  # Spatial data (rasters)
  if (inherits(indep, "SpatRaster")) {
    if (!inherits(first, "SpatRaster") || !inherits(second, "SpatRaster"))
      stop("When 'indep' is a raster, 'first' and 'second' must be rasters (SpatRaster) too.")
    if (!is.null(mask) && !inherits(mask, "SpatRaster"))
      stop("With raster data, 'mask' must be a raster (SpatRaster) or NULL.")
    
    # All rasters must share the same extent,,resolution and CRS
    same_grid <- function(a, b, b_name) {
      tryCatch(
        terra::compareGeom(a, b, crs = TRUE, ext = TRUE, rowcol = TRUE,
                           res = TRUE, stopOnError = TRUE),
        error = function(e) stop(sprintf(
          "'indep' and '%s' are not on the same grid (%s).",
          b_name, conditionMessage(e), b_name), call. = FALSE))
    }
    same_grid(indep, first, "first")
    same_grid(indep, second,   "second")
    if (!is.null(mask)) same_grid(indep, mask, "mask")
    
    avail <- first %in% presence
    if (!is.null(mask)) avail <- avail & (mask == mask_value)
    gain <- avail & (second %in% absence)
    
    # Cells (or area) per class where 'cells' is TRUE
    total <- function(cells) {
      r <- terra::ifel(cells, indep, NA)
      if (use_area) {
        a <- terra::expanse(r, byValue = TRUE, unit = unit)
        data.frame(class = a$value, n = a$area)
      } else {
        f <- terra::freq(r)
        data.frame(class = f$value, n = f$count)
      }
    }
    
    tab <- merge(setNames(total(avail), c("class", "size")),
                 setNames(total(gain),  c("class", "gain")),
                 by = "class", all.x = TRUE)
    tab$gain[is.na(tab$gain)] <- 0
    
    # Tabular data (data frame columns/vectors)
  } else {
    if (!is.null(mask))
      stop("'mask' can only be used with raster data.")
    
    if (!is.null(data)) {
      if (!is.data.frame(data)) stop("'data' must be a data frame.")
      pick <- function(x) if (is.character(x) && length(x) == 1) data[[x]] else x
      indep  <- pick(indep)
      first <- pick(first)
      second   <- pick(second)
      if (!is.null(weight)) weight <- pick(weight)
    }
    
    is_vec <- function(x) !is.null(x) && is.atomic(x)
    if (!is_vec(indep) || !is_vec(first) || !is_vec(second))
      stop("'indep', 'first' and 'second' must be either rasters (SpatRaster) or table columns / vectors. ",
           "If you pass column names, also give 'data'.")
    if (!is.null(weight) && !is_vec(weight))
      stop("'weight' must be a column name or a numeric vector.")
    
    n <- length(indep)
    if (length(first) != n || length(second) != n)
      stop("indep, first and second must have the same length.")
    if (!is.null(weight) && length(weight) != n)
      stop("weight must have the same length as the data.")
    
    w <- if (is.null(weight)) rep(1, n) else weight
    
    avail <- first %in% presence
    gain  <- avail & (second %in% absence)
    ok    <- avail & !is.na(indep) & !is.na(w)
    cls   <- sort(unique(indep[ok]))
    
    tab <- data.frame(
      class = cls,
      size  = vapply(cls, function(k) sum(w[ok & indep == k]), numeric(1)),
      gain  = vapply(cls, function(k) sum(w[ok & gain & indep == k]), numeric(1))
    )
  }
  
  # Steepest class first (same order for rasters and tables)
  tab <- tab[order(-(tab$gain / tab$size)), ]
  rownames(tab) <- NULL
  tab
}



# Relative frequency table, ER and calibration AUC
summarise_er <- function(tab) {
  S <- sum(tab$size); G <- sum(tab$gain)
  
  tab$relfreq          <- tab$gain / tab$size
  tab$ratio_to_uniform <- tab$relfreq / (G / S)
  tab$behavior         <- ifelse(tab$ratio_to_uniform > 1, "Target", "Avoid")
  
  ER <- sum(abs(tab$gain - tab$size * G / S)) / (2 * G * (1 - G / S))
  
  x <- c(0, cumsum(tab$size)); y <- c(0, cumsum(tab$gain))
  AUC <- sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2) / (S * G)
  
  list(table = tab, ER = ER, AUC = AUC)
}

# Calibration (gain) curve
plot_gain_curve <- function(tab, auc, labels = NULL, title = "", unit = "pixels",
                            k = 1000,
                            xlab = "Cumulative initial size",
                            ylab = "Cumulative change") {
  S <- sum(tab$size); G <- sum(tab$gain)
  pt <- as.character(tab$class)
  if (!is.null(labels)) pt <- unname(labels[pt])
  
  curve <- data.frame(x = c(0, cumsum(tab$size)) / k,
                      y = c(0, cumsum(tab$gain)) / k,
                      label = c("", pt))
  ref <- data.frame(
    x = c(0, G, S, 0, S) / k,
    y = c(0, G, G, 0, G) / k,
    line = rep(c("Perfect", "Uniform"), c(3, 2))
  )
  
  ggplot() +
    geom_line(data = ref, aes(x, y, colour = line)) +
    geom_line(data = curve, aes(x, y, colour = "Calibration")) +
    geom_point(data = curve, aes(x, y, colour = "Calibration")) +
    geom_text(data = curve, aes(x, y, label = label),
              hjust = -0.1, vjust = 1.5, size = 3) +
    scale_colour_manual(values = c(Perfect = "black", Uniform = "grey50",
                                   Calibration = "red"), name = NULL) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.8, size = 4,
             label = sprintf("Area Under\nCalibration Curve\n= %.3f", auc)) +
    labs(title = title,
         x = xlab,
         y = ylab) +
    theme_minimal()
}

# Several independent variables (multi-layer SpatRaster or named list).
# `labels` can be NULL, one named vector, or a list of named vectors by variable.
run_er <- function(indep, first, second, presence, absence, mask = NULL,
                         labels = NULL, use_area = FALSE, unit = "km") {
  if (inherits(indep, "SpatRaster")) {
    indep <- setNames(as.list(indep), names(indep))
  }
  if (is.null(names(indep))) {
    names(indep) <- paste0("var", seq_along(indep))
  }
  run_one <- function(indep, first, second, presence, absence, mask = NULL,
                     labels = NULL, title = "Independent map",
                     use_area = FALSE, unit = "km") {
    tab <- class_table(indep, first, second, presence, absence, mask, use_area, unit)
    res <- summarise_er(tab)
    unit_lab <- if (use_area) paste0(unit, "\u00b2") else "pixels"
    res$plot <- plot_gain_curve(res$table, res$AUC, labels, title, unit_lab)
    res
  }
  results <- Map(function(r, nm) {
    lab <- if (is.list(labels)) labels[[nm]] else labels
    run_one(r, first, second, presence, absence, mask, lab, nm, use_area, unit)
  }, indep, names(indep))
  
  summary <- data.frame(
    variable = names(results),
    ER  = sapply(results, `[[`, "ER"),
    AUC = sapply(results, `[[`, "AUC"),
    row.names = NULL
  )
  list(summary = summary[order(-summary$ER), ], results = results)
}
